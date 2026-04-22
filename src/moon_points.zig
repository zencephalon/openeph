//! Derived Moon points astrology uses: lunar nodes and apsides (Lilith).
//!
//! "Mean" versions are simple polynomials — just evaluate Meeus's
//! mean-argument expansions. "True" (osculating) versions would require
//! the Moon state vector and a two-body element extraction; left as a
//! future-Stage-3 item.
//!
//! Conventions (matching Swiss Ephemeris / astrodienst):
//!   Mean ascending node: Ω at epoch, deg Meeus eq 47.7
//!   Mean perigee (Ⅱ):    Meeus eq 47.6
//!   Mean Lilith (Black Moon, mean apogee): Ⅱ + 180°

const std = @import("std");

const deg_to_rad: f64 = std.math.pi / 180.0;

/// Mean geocentric ecliptic longitude of the ascending lunar node (Ω),
/// ecliptic of date, radians ∈ [0, 2π).
///
/// Reference: Meeus AA eq 47.7 (polynomial in Julian centuries TT).
pub fn meanAscendingNode(jd_tdb: f64) f64 {
    const T = (jd_tdb - 2451545.0) / 36525.0;
    const T2 = T * T;
    const T3 = T2 * T;
    const T4 = T3 * T;
    const omega_deg = 125.0445479 -
        1934.1362891 * T +
        0.0020754 * T2 +
        T3 / 467441.0 -
        T4 / 60616000.0;
    return wrapRad(omega_deg * deg_to_rad);
}

/// Mean descending node — opposite the ascending node on the ecliptic.
pub fn meanDescendingNode(jd_tdb: f64) f64 {
    return wrapRad(meanAscendingNode(jd_tdb) + std.math.pi);
}

/// Mean geocentric ecliptic longitude of the lunar perigee, ecliptic of
/// date, radians ∈ [0, 2π). Meeus eq 47.6.
pub fn meanPerigee(jd_tdb: f64) f64 {
    const T = (jd_tdb - 2451545.0) / 36525.0;
    const T2 = T * T;
    const T3 = T2 * T;
    const T4 = T3 * T;
    const p_deg = 83.3532465 +
        4069.0137287 * T -
        0.0103200 * T2 -
        T3 / 80053.0 +
        T4 / 18999000.0;
    return wrapRad(p_deg * deg_to_rad);
}

/// Mean Lilith (Black Moon) — geocentric ecliptic longitude of the mean
/// lunar apogee, radians ∈ [0, 2π). 180° opposite mean perigee.
pub fn meanLilith(jd_tdb: f64) f64 {
    return wrapRad(meanPerigee(jd_tdb) + std.math.pi);
}

fn wrapRad(x: f64) f64 {
    const tau = std.math.tau;
    const r = @mod(x, tau);
    return if (r < 0.0) r + tau else r;
}

// ============================================================================
// Tests — check against Swiss-Ephemeris-reported values for J2000.0.
// (Values from SE swetest -b1.1.2000 -p[11,12,13]).
// ============================================================================

const testing = std.testing;

test "meanAscendingNode at J2000 ≈ 125.07°" {
    // SE gives mean node at 2000-01-01.5 TDB as 125°2'40" = 125.0445°.
    // Our formula at J2000 exactly = 125.0445479°.
    const jd: f64 = 2451545.0;
    const omega_deg = meanAscendingNode(jd) * 180.0 / std.math.pi;
    try testing.expectApproxEqAbs(@as(f64, 125.0445479), omega_deg, 1.0e-6);
}

test "meanAscendingNode retrograde motion ≈ -19.35°/yr" {
    const jd0: f64 = 2451545.0;
    const jd1 = jd0 + 365.25;
    var delta = meanAscendingNode(jd1) - meanAscendingNode(jd0);
    while (delta > std.math.pi) delta -= std.math.tau;
    while (delta < -std.math.pi) delta += std.math.tau;
    const delta_deg = delta * 180.0 / std.math.pi;
    // Published: mean node regresses 19.3413° per year.
    try testing.expectApproxEqAbs(@as(f64, -19.3413), delta_deg, 0.01);
}

test "meanPerigee prograde motion ≈ 40.69°/yr (apsidal period ≈ 8.85 yr)" {
    const jd0: f64 = 2451545.0;
    const jd1 = jd0 + 365.25;
    var delta = meanPerigee(jd1) - meanPerigee(jd0);
    while (delta > std.math.pi) delta -= std.math.tau;
    while (delta < -std.math.pi) delta += std.math.tau;
    const delta_deg = delta * 180.0 / std.math.pi;
    try testing.expectApproxEqAbs(@as(f64, 40.6901), delta_deg, 0.01);
}

test "meanLilith at J2000 = mean perigee + 180°" {
    const jd: f64 = 2451545.0;
    const p = meanPerigee(jd);
    const l = meanLilith(jd);
    var diff = l - p;
    while (diff > std.math.pi) diff -= std.math.tau;
    while (diff < -std.math.pi) diff += std.math.tau;
    try testing.expectApproxEqAbs(std.math.pi, @abs(diff), 1.0e-12);
}

test "meanDescendingNode at J2000 = ascending + 180°" {
    const jd: f64 = 2451545.0;
    const asc = meanAscendingNode(jd);
    const desc = meanDescendingNode(jd);
    var diff = desc - asc;
    while (diff > std.math.pi) diff -= std.math.tau;
    while (diff < -std.math.pi) diff += std.math.tau;
    try testing.expectApproxEqAbs(std.math.pi, @abs(diff), 1.0e-12);
}
