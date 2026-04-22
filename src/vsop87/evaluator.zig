//! VSOP87D series evaluator.
//!
//! A single planet's position is represented as three variables (L, B, R)
//! each expressed as a power series in t = (JD - 2451545) / 365250
//! (Julian millennia from J2000.0):
//!
//!   var(t) = Σ_{i=0..5}  t^i · Σ_k  A_{i,k} · cos(B_{i,k} + C_{i,k} · t)
//!
//! Coefficient arrays live in per-planet modules (auto-generated from the
//! IMCCE VSOP87D tables — see tools/vsop87_gen.py). This module just does
//! the arithmetic.

const std = @import("std");

/// One trigonometric term in a VSOP87 series.
pub const Term = struct {
    a: f64, // amplitude
    b: f64, // phase (rad)
    c: f64, // frequency (rad / Julian millennium)
};

/// A single planet's 18 coefficient arrays (3 variables × 6 powers of t).
pub const PlanetSeries = struct {
    /// L0..L5 — heliocentric ecliptic longitude, radians.
    l: *const [6][]const Term,
    /// B0..B5 — heliocentric ecliptic latitude, radians.
    b: *const [6][]const Term,
    /// R0..R5 — heliocentric distance, AU.
    r: *const [6][]const Term,
};

pub const Coords = struct {
    /// Heliocentric ecliptic longitude (rad), equinox of date, range [0, 2π).
    L: f64,
    /// Heliocentric ecliptic latitude (rad), ecliptic of date.
    B: f64,
    /// Heliocentric distance, AU.
    R: f64,
};

/// Reduce an angle to the [0, 2π) range.
pub fn wrap2Pi(x: f64) f64 {
    const two_pi = std.math.tau;
    const r = @mod(x, two_pi);
    return if (r < 0.0) r + two_pi else r;
}

/// Evaluate one variable's full series (the 6 power-of-t subseries).
fn evalVariable(powers: *const [6][]const Term, t: f64) f64 {
    var total: f64 = 0.0;
    var t_pow: f64 = 1.0;
    inline for (0..6) |i| {
        const terms = powers[i];
        var sum: f64 = 0.0;
        for (terms) |term| sum += term.a * @cos(term.b + term.c * t);
        total += sum * t_pow;
        t_pow *= t;
    }
    return total;
}

/// Evaluate a planet's VSOP87D series at JD TDB. Returns heliocentric
/// ecliptic coordinates in the equinox/ecliptic of the date.
pub fn evaluate(series: PlanetSeries, jd_tdb: f64) Coords {
    const t = (jd_tdb - 2451545.0) / 365250.0;
    const L = evalVariable(series.l, t);
    return .{
        .L = wrap2Pi(L),
        .B = evalVariable(series.b, t),
        .R = evalVariable(series.r, t),
    };
}

// ============================================================================
// Tests — tiny hand-built series to verify arithmetic.
// ============================================================================

const testing = std.testing;

test "evalVariable: T^0 single cosine term" {
    const terms = [_]Term{.{ .a = 2.0, .b = 0.0, .c = 0.0 }};
    var e: [6][]const Term = undefined;
    e[0] = &terms;
    inline for (1..6) |i| e[i] = &[_]Term{};
    try testing.expectApproxEqAbs(@as(f64, 2.0), evalVariable(&e, 0.5), 1e-15);
}

test "evalVariable: T^1 multiplies by t" {
    // Series: L(t) = 0 + t · 3·cos(0) = 3t
    const t0: []const Term = &[_]Term{};
    const t1_terms = [_]Term{.{ .a = 3.0, .b = 0.0, .c = 0.0 }};
    var e: [6][]const Term = undefined;
    e[0] = t0;
    e[1] = &t1_terms;
    inline for (2..6) |i| e[i] = &[_]Term{};
    try testing.expectApproxEqAbs(@as(f64, 0.0), evalVariable(&e, 0.0), 1e-15);
    try testing.expectApproxEqAbs(@as(f64, 1.5), evalVariable(&e, 0.5), 1e-15);
    try testing.expectApproxEqAbs(@as(f64, -1.5), evalVariable(&e, -0.5), 1e-15);
}

test "evalVariable: cosine argument with frequency" {
    // cos(π + 2t) at t = π/4:  cos(π + π/2) = cos(3π/2) = 0
    const terms = [_]Term{.{ .a = 1.0, .b = std.math.pi, .c = 2.0 }};
    var e: [6][]const Term = undefined;
    e[0] = &terms;
    inline for (1..6) |i| e[i] = &[_]Term{};
    try testing.expectApproxEqAbs(@as(f64, 0.0), evalVariable(&e, std.math.pi / 4.0), 1e-14);
}

test "wrap2Pi" {
    try testing.expectApproxEqAbs(@as(f64, 0.0), wrap2Pi(0.0), 1e-15);
    try testing.expectApproxEqAbs(@as(f64, 1.0), wrap2Pi(1.0), 1e-15);
    try testing.expectApproxEqAbs(@as(f64, 1.0), wrap2Pi(1.0 + std.math.tau), 1e-14);
    try testing.expectApproxEqAbs(@as(f64, std.math.tau - 1.0), wrap2Pi(-1.0), 1e-14);
}
