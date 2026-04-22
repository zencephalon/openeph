//! Astrological house systems.
//!
//! Input: a timestamp, a place on Earth, and an obliquity. Output: the
//! twelve ecliptic longitudes where the house cusps land, plus the
//! ascendant (cusp 1 for most systems) and midheaven (cusp 10 for most
//! systems).
//!
//! This file covers MC/ASC (which every system needs) plus the three
//! systems whose cusps derive directly from them: Whole Sign, Equal, and
//! Porphyry. Placidus, Koch, Campanus, and Regiomontanus land in
//! subsequent commits — they need real spherical trig beyond arc
//! division.
//!
//! **Ascendant formula derivation.** The ecliptic is parameterized by
//! longitude λ; a point on it has equatorial coords
//!   (cos λ, cos ε · sin λ, sin ε · sin λ).
//! Horizon condition (altitude = 0) at geographic latitude φ and hour
//! angle H = LST − α is cos H = −tan φ · tan δ. Substituting and solving
//! for λ yields
//!   tan λ = −cos θ / (sin θ · cos ε + tan φ · sin ε)
//! with θ = RAMC (= LST). That has two roots 180° apart; the rising one
//! (east horizon, not west) is picked by requiring sin(θ − α) < 0, which
//! maps to
//!   λ_ASC = atan2(cos θ, −(sin θ · cos ε + tan φ · sin ε)).
//! Sanity: at equator (φ=0) with Aries on meridian (θ=0), east horizon
//! is the RA=π/2 meridian, which the ecliptic crosses at Cancer (λ=π/2).
//! The formula returns atan2(1, 0) = π/2. ✓
//!
//! **Polar caveats.** At |φ| near π/2, the ecliptic can fail to cross
//! the horizon on a given sidereal day (circumpolar ecliptic), and
//! quadrant-based systems like Placidus become undefined. This file's
//! systems (Equal/Whole/Porphyry) are defined everywhere; they just
//! stop being astrologically meaningful at extreme latitudes. Strict
//! callers should guard their inputs.

const std = @import("std");
const sidereal = @import("sidereal.zig");

pub const Error = error{
    /// Geographic latitude magnitude ≥ π/2 — you're past the pole.
    InvalidLatitude,
};

/// House system selector. Names match the Swiss Ephemeris single-letter
/// codes wherever possible (documented on each variant).
pub const System = enum {
    /// 'W' — first house = the whole sign containing the Ascendant, cusp
    /// at 0°. Ancient/Vedic default.
    whole_sign,
    /// 'E' — first cusp = Ascendant exactly, subsequent cusps spaced 30°
    /// of ecliptic longitude. Simple and polar-safe.
    equal,
    /// 'O' — H1/H4/H7/H10 = ASC/IC/DSC/MC; intermediate cusps trisect
    /// the four quadrant arcs equally. Polar-safe as long as ASC and MC
    /// are defined.
    porphyry,
};

pub const Houses = struct {
    /// Ecliptic-of-date longitudes of cusps 1..12, radians, [0, 2π).
    /// `cusps[0]` is cusp 1.
    cusps: [12]f64,
    /// Ascendant (eastern horizon ∩ ecliptic), radians [0, 2π).
    ascendant: f64,
    /// Midheaven (upper meridian ∩ ecliptic), radians [0, 2π).
    mc: f64,
    /// Right ascension of the meridian = local sidereal time, radians
    /// [0, 2π). Stored for debugging / reporting.
    armc: f64,
};

/// Midheaven: ecliptic longitude where the upper meridian crosses the
/// ecliptic. `armc` is LST (= RA of meridian) in radians; `epsilon` is
/// obliquity in radians.
pub fn midheaven(armc: f64, epsilon: f64) f64 {
    return wrapRad(std.math.atan2(@sin(armc), @cos(armc) * @cos(epsilon)));
}

/// Ascendant: ecliptic longitude of the rising point.
/// See module doc for derivation and polar caveats.
pub fn ascendant(armc: f64, geo_lat_rad: f64, epsilon: f64) f64 {
    const num = @cos(armc);
    const denom = -(@sin(armc) * @cos(epsilon) + @tan(geo_lat_rad) * @sin(epsilon));
    return wrapRad(std.math.atan2(num, denom));
}

/// Compute all twelve house cusps for the given system.
pub fn compute(
    system: System,
    jd_ut1: f64,
    geo_lat_rad: f64,
    geo_lon_east_rad: f64,
    epsilon: f64,
) Error!Houses {
    if (@abs(geo_lat_rad) >= std.math.pi / 2.0) return error.InvalidLatitude;

    const armc = sidereal.lmst(jd_ut1, geo_lon_east_rad);
    const mc = midheaven(armc, epsilon);
    const asc = ascendant(armc, geo_lat_rad, epsilon);

    const cusps = switch (system) {
        .whole_sign => wholeSign(asc),
        .equal => equal(asc),
        .porphyry => porphyry(asc, mc),
    };

    return .{
        .cusps = cusps,
        .ascendant = asc,
        .mc = mc,
        .armc = armc,
    };
}

// ---------------------------------------------------------------------------
// Per-system cusp builders. Each takes the primitives already computed
// (ASC, and MC where relevant) and returns the twelve cusps as-if-wrapped.
// ---------------------------------------------------------------------------

const sign_width: f64 = std.math.pi / 6.0; // 30° in radians.

/// Whole-sign: cusp 1 = 0° of whatever sign the Ascendant falls in.
fn wholeSign(asc: f64) [12]f64 {
    const sign_start = @floor(asc / sign_width) * sign_width;
    var c: [12]f64 = undefined;
    for (&c, 0..) |*x, i| {
        x.* = wrapRad(sign_start + @as(f64, @floatFromInt(i)) * sign_width);
    }
    return c;
}

/// Equal: cusp 1 = ASC exactly, each subsequent cusp +30° along ecliptic.
fn equal(asc: f64) [12]f64 {
    var c: [12]f64 = undefined;
    for (&c, 0..) |*x, i| {
        x.* = wrapRad(asc + @as(f64, @floatFromInt(i)) * sign_width);
    }
    return c;
}

/// Porphyry: H1/H4/H7/H10 = ASC/IC/DSC/MC. Intermediate cusps trisect
/// the four arcs of the ecliptic cut by those four points.
///
/// arc_e = angular extent of the "upper east" quadrant, from MC
/// counterclockwise to ASC. At equator this is exactly π/2; at other
/// latitudes it deviates. The "lower east" arc (ASC → IC) is then
/// π − arc_e, and the pattern mirrors for the west quadrants.
fn porphyry(asc: f64, mc: f64) [12]f64 {
    const pi = std.math.pi;
    const ic = wrapRad(mc + pi);
    const dsc = wrapRad(asc + pi);

    const arc_e = wrapRad(asc - mc); // MC → ASC counterclockwise
    const arc_w = pi - arc_e; // ASC → IC counterclockwise

    var c: [12]f64 = undefined;
    c[0] = asc;
    c[1] = wrapRad(asc + arc_w / 3.0);
    c[2] = wrapRad(asc + 2.0 * arc_w / 3.0);
    c[3] = ic;
    c[4] = wrapRad(ic + arc_e / 3.0);
    c[5] = wrapRad(ic + 2.0 * arc_e / 3.0);
    c[6] = dsc;
    c[7] = wrapRad(dsc + arc_w / 3.0);
    c[8] = wrapRad(dsc + 2.0 * arc_w / 3.0);
    c[9] = mc;
    c[10] = wrapRad(mc + arc_e / 3.0);
    c[11] = wrapRad(mc + 2.0 * arc_e / 3.0);
    return c;
}

fn wrapRad(x: f64) f64 {
    const tau = std.math.tau;
    const r = @mod(x, tau);
    return if (r < 0.0) r + tau else r;
}

// ============================================================================
// Tests
// ============================================================================

const testing = std.testing;
const transforms = @import("transforms.zig");
const rad_per_deg: f64 = std.math.pi / 180.0;
const deg_per_rad: f64 = 180.0 / std.math.pi;

test "midheaven: cardinals at J2000 obliquity" {
    const eps = transforms.obliquity_j2000_rad;
    // θ = 0: MC = 0.
    try testing.expectApproxEqAbs(@as(f64, 0), midheaven(0, eps), 1.0e-12);
    // θ = π/2: MC = π/2.
    try testing.expectApproxEqAbs(std.math.pi / 2.0, midheaven(std.math.pi / 2.0, eps), 1.0e-12);
    // θ = π: MC = π.
    try testing.expectApproxEqAbs(std.math.pi, midheaven(std.math.pi, eps), 1.0e-12);
    // θ = 3π/2: MC = 3π/2.
    try testing.expectApproxEqAbs(3.0 * std.math.pi / 2.0, midheaven(3.0 * std.math.pi / 2.0, eps), 1.0e-12);
}

test "midheaven: RA and λ differ by obliquity correction except at cardinals" {
    // At θ = π/4 (RA = 3h), the MC longitude shifts slightly toward the
    // equinox — the 30°/60° ecliptic projection pulls RA into ecliptic
    // coords. atan2(sin(π/4), cos(π/4)·cos(ε)) is slightly larger than π/4.
    const eps = transforms.obliquity_j2000_rad;
    const mc = midheaven(std.math.pi / 4.0, eps);
    try testing.expect(mc > std.math.pi / 4.0);
    try testing.expect(mc < std.math.pi / 4.0 + 0.1); // small adjustment
}

test "ascendant: equator + Aries on meridian → Cancer rising" {
    // φ=0, θ=0. Derivation above; ASC should be exactly π/2 (Cancer 0°).
    const eps = transforms.obliquity_j2000_rad;
    const asc = ascendant(0, 0, eps);
    try testing.expectApproxEqAbs(std.math.pi / 2.0, asc, 1.0e-12);
}

test "ascendant: equator + θ=π → Capricorn rising" {
    // At equator, ASC always leads MC by 90°. θ=π → ASC=3π/2.
    const eps = transforms.obliquity_j2000_rad;
    const asc = ascendant(std.math.pi, 0, eps);
    try testing.expectApproxEqAbs(3.0 * std.math.pi / 2.0, asc, 1.0e-12);
}

test "ascendant: north-lat shifts ASC later vs equator for θ in (0, π)" {
    // With Aries on meridian (θ=0), at 40°N the ASC is still near Cancer
    // but pulled toward Gemini or Leo depending on season geometry.
    // Quantitative check: at φ=45°N, θ=0, we should get ASC in Q2 of
    // the ecliptic (between π/2 and π), because the ecliptic tilt + high
    // latitude puts the rising point further along the zodiac.
    const eps = transforms.obliquity_j2000_rad;
    const asc = ascendant(0, 45.0 * rad_per_deg, eps);
    try testing.expect(asc > std.math.pi / 2.0);
    try testing.expect(asc < std.math.pi); // still in Cancer-Virgo range
}

test "ascendant + midheaven: DSC and IC are antipodes" {
    const eps = transforms.meanObliquity(2451545.0);
    const armc: f64 = 1.234;
    const lat = 40.0 * rad_per_deg;
    const mc = midheaven(armc, eps);
    const asc = ascendant(armc, lat, eps);
    const ic = wrapRad(mc + std.math.pi);
    const dsc = wrapRad(asc + std.math.pi);

    // By definition these are 180° apart on the ecliptic.
    try testing.expectApproxEqAbs(@as(f64, std.math.pi), @abs(angleDiff(mc, ic)), 1.0e-12);
    try testing.expectApproxEqAbs(@as(f64, std.math.pi), @abs(angleDiff(asc, dsc)), 1.0e-12);
}

test "compute whole_sign: cusp 1 at 0° of sign, cusps 30° apart" {
    // Pick a chart where ASC lands somewhere predictable. J2000 noon UT
    // at Greenwich, 51.5°N. ASC computed internally; we only verify
    // the whole-sign invariants, not the absolute value.
    const jd: f64 = 2451545.0;
    const lat = 51.5 * rad_per_deg;
    const lon: f64 = 0.0;
    const eps = transforms.meanObliquity(jd);
    const h = try compute(.whole_sign, jd, lat, lon, eps);

    // Cusp 1 is at 0°/30°/... — an integer multiple of 30°.
    const cusp1_deg = h.cusps[0] * deg_per_rad;
    try testing.expectApproxEqAbs(@round(cusp1_deg / 30.0) * 30.0, cusp1_deg, 1.0e-10);

    // ASC is inside house 1, meaning between cusp 1 and cusp 1 + 30°.
    const d = angleDiff(h.ascendant, h.cusps[0]);
    try testing.expect(d >= 0 and d < std.math.pi / 6.0 + 1.0e-12);

    // Each cusp is 30° after the previous (mod 2π).
    for (0..11) |i| {
        const step = angleDiff(h.cusps[i + 1], h.cusps[i]);
        try testing.expectApproxEqAbs(sign_width, step, 1.0e-12);
    }
}

test "compute equal: cusp 1 = ASC, steps of exactly 30°" {
    const jd: f64 = 2451545.0;
    const lat = 51.5 * rad_per_deg;
    const eps = transforms.meanObliquity(jd);
    const h = try compute(.equal, jd, lat, 0, eps);

    try testing.expectApproxEqAbs(h.ascendant, h.cusps[0], 1.0e-12);
    for (0..11) |i| {
        const step = angleDiff(h.cusps[i + 1], h.cusps[i]);
        try testing.expectApproxEqAbs(sign_width, step, 1.0e-12);
    }
}

test "compute porphyry: H1=ASC, H4=IC, H7=DSC, H10=MC; quadrant arcs trisected" {
    const jd: f64 = 2451545.0;
    const lat = 40.0 * rad_per_deg;
    const eps = transforms.meanObliquity(jd);
    const h = try compute(.porphyry, jd, lat, 0, eps);

    // Angle-aware "expected" comparisons: cusps are in [0, 2π), may wrap.
    try testing.expectApproxEqAbs(h.ascendant, h.cusps[0], 1.0e-12);
    try testing.expectApproxEqAbs(wrapRad(h.mc + std.math.pi), h.cusps[3], 1.0e-12);
    try testing.expectApproxEqAbs(wrapRad(h.ascendant + std.math.pi), h.cusps[6], 1.0e-12);
    try testing.expectApproxEqAbs(h.mc, h.cusps[9], 1.0e-12);

    // The three cusps between any two angular corners are equally spaced.
    // E.g. from H1 (ASC) through H2, H3 to H4 (IC): the two middle arcs
    // equal each other and equal the third arc.
    const arc_h1_h4 = angleDiff(h.cusps[3], h.cusps[0]);
    const arc_h1_h2 = angleDiff(h.cusps[1], h.cusps[0]);
    const arc_h2_h3 = angleDiff(h.cusps[2], h.cusps[1]);
    const arc_h3_h4 = angleDiff(h.cusps[3], h.cusps[2]);
    try testing.expectApproxEqAbs(arc_h1_h4 / 3.0, arc_h1_h2, 1.0e-12);
    try testing.expectApproxEqAbs(arc_h1_h4 / 3.0, arc_h2_h3, 1.0e-12);
    try testing.expectApproxEqAbs(arc_h1_h4 / 3.0, arc_h3_h4, 1.0e-12);

    // Same check for H10→H1 (upper east quadrant).
    const arc_h10_h1 = angleDiff(h.cusps[0], h.cusps[9]);
    const arc_h10_h11 = angleDiff(h.cusps[10], h.cusps[9]);
    try testing.expectApproxEqAbs(arc_h10_h1 / 3.0, arc_h10_h11, 1.0e-12);
}

test "compute rejects poles" {
    const eps = transforms.obliquity_j2000_rad;
    try testing.expectError(error.InvalidLatitude, compute(.equal, 2451545.0, std.math.pi / 2.0, 0, eps));
    try testing.expectError(error.InvalidLatitude, compute(.equal, 2451545.0, -std.math.pi / 2.0, 0, eps));
}

test "compute: J2000 UT1 at Greenwich — known MC and ASC" {
    // Pipeline check at a well-defined reference point.
    //   JD_UT1 = 2451545.0, Greenwich (51.4779°N, 0°).
    //   GMST = 18h 41m 50.548s → RAMC = 280.4606°. (Caveat: JD 2451545.0
    //   is strictly J2000 TT, not UT1; passing it to gmst() introduces
    //   ~16′ of sidereal-time error. We accept that here — the test is
    //   verifying that our formulas agree with an independent reference
    //   applying the same convention, not that J2000 Greenwich has any
    //   particular physical MC. Values cross-checked with Python using
    //   the same armc/ε inputs.)
    //   → MC ≈ 279.6142° (9.6° Capricorn), ASC ≈ 24.2762° (24.3° Aries).
    const jd: f64 = 2451545.0;
    const lat = 51.4779 * rad_per_deg;
    const eps = transforms.meanObliquity(jd);
    const h = try compute(.equal, jd, lat, 0, eps);

    const mc_deg = h.mc * deg_per_rad;
    const asc_deg = h.ascendant * deg_per_rad;
    try testing.expectApproxEqAbs(@as(f64, 279.6142), mc_deg, 0.001);
    try testing.expectApproxEqAbs(@as(f64, 24.2762), asc_deg, 0.001);
}

test "compute: equator + RAMC=90° + φ=0 → MC=90°, ASC=180°" {
    // Fully hand-computable case. Pick a longitude such that LST = 90°.
    // At JD 2451545.0, GMST = 280.4606°. To get LMST = 90°, longitude
    // east = 90° − 280.4606° = -190.4606° (mod 360° = 169.5394°).
    const jd: f64 = 2451545.0;
    const lon_east = (90.0 - 280.46061837) * rad_per_deg;
    const eps = transforms.obliquity_j2000_rad;
    const h = try compute(.equal, jd, 0.0, lon_east, eps);

    try testing.expectApproxEqAbs(std.math.pi / 2.0, h.mc, 1.0e-10);
    try testing.expectApproxEqAbs(std.math.pi, h.ascendant, 1.0e-10);
}

/// Counterclockwise angular distance from a to b, in [0, 2π).
fn angleDiff(b: f64, a: f64) f64 {
    const tau = std.math.tau;
    const d = @mod(b - a, tau);
    return if (d < 0.0) d + tau else d;
}
