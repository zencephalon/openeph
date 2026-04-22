//! Angular aspects between two ecliptic longitudes.
//!
//! An "aspect" is a named angle between planets on the zodiac wheel:
//! conjunction (0°), opposition (180°), trine (120°), and so on.
//! Astrologers care because these configurations are symbolically
//! meaningful — the library's job is just to identify which aspect, if
//! any, two longitudes form, and by how much they're off from exact.
//!
//! **Orbs** (tolerance around exact) are traditionally chosen per-body
//! and per-aspect, and schools disagree. This module stays out of that
//! argument: callers pass their orb policy in. The primitive is
//! `separation()` (shortest-arc distance, [0, π]); `detect()` is a
//! convenience for "is there any configured aspect within configured
//! orb".

const std = @import("std");

/// Classical aspects used by most astrological traditions, with their
/// exact separation angles in radians. "Minor" aspects (quintile,
/// biquintile, decile, etc.) are kept out of the default enum — callers
/// needing them can extend this file.
pub const Aspect = enum {
    conjunction,
    semisextile,
    semisquare,
    sextile,
    square,
    trine,
    sesquiquadrate,
    quincunx,
    opposition,

    /// Exact target angle between two longitudes for this aspect,
    /// radians, [0, π].
    pub fn angle(self: Aspect) f64 {
        const pi = std.math.pi;
        return switch (self) {
            .conjunction => 0.0,
            .semisextile => pi / 6.0,
            .semisquare => pi / 4.0,
            .sextile => pi / 3.0,
            .square => pi / 2.0,
            .trine => 2.0 * pi / 3.0,
            .sesquiquadrate => 3.0 * pi / 4.0,
            .quincunx => 5.0 * pi / 6.0,
            .opposition => pi,
        };
    }
};

/// Result of aspect detection: which aspect, and how far from exact.
pub const Hit = struct {
    aspect: Aspect,
    /// Unsigned orb: |separation − aspect.angle()|, radians.
    orb: f64,
};

/// Shortest-arc separation between two ecliptic longitudes, radians,
/// in [0, π]. Direction-agnostic — passing (a, b) or (b, a) is the same.
pub fn separation(lon_a: f64, lon_b: f64) f64 {
    const tau = std.math.tau;
    var d = @mod(lon_a - lon_b, tau);
    if (d < 0) d += tau;
    if (d > std.math.pi) d = tau - d;
    return d;
}

/// If the separation of (lon_a, lon_b) is within `max_orb` of any aspect
/// in `candidates`, return the tightest match. Ties (two aspects within
/// orb — only possible if `max_orb > π/12` = 15°) resolve to whichever
/// is listed first in `candidates`, so callers can express priority by
/// ordering.
pub fn detect(
    lon_a: f64,
    lon_b: f64,
    max_orb: f64,
    candidates: []const Aspect,
) ?Hit {
    const sep = separation(lon_a, lon_b);
    var best: ?Hit = null;
    for (candidates) |a| {
        const orb = @abs(sep - a.angle());
        if (orb <= max_orb) {
            if (best == null or orb < best.?.orb) best = .{ .aspect = a, .orb = orb };
        }
    }
    return best;
}

// ============================================================================
// Tests
// ============================================================================

const testing = std.testing;
const rad_per_deg: f64 = std.math.pi / 180.0;

test "separation: identical longitudes → 0" {
    try testing.expectApproxEqAbs(@as(f64, 0), separation(1.234, 1.234), 1.0e-15);
}

test "separation: antipodal longitudes → π" {
    try testing.expectApproxEqAbs(std.math.pi, separation(0, std.math.pi), 1.0e-15);
    try testing.expectApproxEqAbs(std.math.pi, separation(45.0 * rad_per_deg, 225.0 * rad_per_deg), 1.0e-14);
}

test "separation: shortest arc — 350° and 10° are 20° apart, not 340°" {
    const a = 350.0 * rad_per_deg;
    const b = 10.0 * rad_per_deg;
    try testing.expectApproxEqAbs(20.0 * rad_per_deg, separation(a, b), 1.0e-14);
    try testing.expectApproxEqAbs(20.0 * rad_per_deg, separation(b, a), 1.0e-14);
}

test "separation: symmetric in arguments" {
    const a = 1.1;
    const b = 5.7;
    try testing.expectApproxEqAbs(separation(a, b), separation(b, a), 1.0e-15);
}

test "separation: negative or >2π inputs wrap correctly" {
    // -10° and 20° should be 30° apart.
    try testing.expectApproxEqAbs(
        30.0 * rad_per_deg,
        separation(-10.0 * rad_per_deg, 20.0 * rad_per_deg),
        1.0e-14,
    );
    // 370° (= 10°) and 370° (= 10°) should be 0° apart.
    try testing.expectApproxEqAbs(
        @as(f64, 0),
        separation(370.0 * rad_per_deg, 370.0 * rad_per_deg),
        1.0e-14,
    );
}

test "detect: exact square → square with orb 0" {
    const a: f64 = 0;
    const b = 90.0 * rad_per_deg;
    const orbs = 5.0 * rad_per_deg;
    const h = detect(a, b, orbs, &.{.square}).?;
    try testing.expect(h.aspect == .square);
    try testing.expectApproxEqAbs(@as(f64, 0), h.orb, 1.0e-14);
}

test "detect: 4° shy of exact trine with 5° orb → trine hit, orb 4°" {
    const a: f64 = 0;
    const b = (120.0 - 4.0) * rad_per_deg;
    const orbs = 5.0 * rad_per_deg;
    const h = detect(a, b, orbs, &.{ .trine, .square, .conjunction }).?;
    try testing.expect(h.aspect == .trine);
    try testing.expectApproxEqAbs(4.0 * rad_per_deg, h.orb, 1.0e-14);
}

test "detect: 10° separation with 5° orb matches no aspect → null" {
    const a: f64 = 0;
    const b = 10.0 * rad_per_deg;
    const orbs = 5.0 * rad_per_deg;
    const h = detect(a, b, orbs, &.{ .conjunction, .sextile, .square });
    try testing.expect(h == null);
}

test "detect: picks tightest when two aspects are both within orb" {
    // 58° is 2° shy of sextile (60°) and 28° past conjunction (0°).
    // With orb 30° (deliberately wide), both qualify; tightest wins.
    const a: f64 = 0;
    const b = 58.0 * rad_per_deg;
    const orbs = 30.0 * rad_per_deg;
    const h = detect(a, b, orbs, &.{ .conjunction, .sextile }).?;
    try testing.expect(h.aspect == .sextile);
    try testing.expectApproxEqAbs(2.0 * rad_per_deg, h.orb, 1.0e-14);
}

test "detect: opposition works across 0° wraparound" {
    // 10° and 190° — that's 180°, an opposition.
    const a = 10.0 * rad_per_deg;
    const b = 190.0 * rad_per_deg;
    const h = detect(a, b, 1.0 * rad_per_deg, &.{.opposition}).?;
    try testing.expect(h.aspect == .opposition);
    try testing.expectApproxEqAbs(@as(f64, 0), h.orb, 1.0e-14);
}
