//! Coordinate transforms needed across stages. Stage 2 uses these to
//! convert DE440 output (ICRF barycentric equatorial cartesian) into the
//! same frame VSOP87D works in (heliocentric ecliptic-of-date spherical)
//! for cross-validation.
//!
//! Stage 4 will expand this file with nutation, aberration, light-time,
//! and full IAU 2006 precession. For now we carry just the pieces needed
//! to compare the two backends.

const std = @import("std");

pub const au_km: f64 = 149597870.7; // IAU 2012 exact
pub const arcsec_per_rad: f64 = 648000.0 / std.math.pi;
pub const rad_per_arcsec: f64 = 1.0 / arcsec_per_rad;

/// Mean obliquity of the ecliptic at J2000.0 (IAU 2006 P03).
/// 84381.406″ → radians.
pub const obliquity_j2000_rad: f64 = 84381.406 * rad_per_arcsec;

/// Mean obliquity of the ecliptic at `jd_tdb`, IAU 2006 (Capitaine et al.
/// 2003) polynomial. Radians.
///
/// Good to microarcsecond over ±1000 years from J2000. For houses, this
/// is the ε that rotates equatorial RA into ecliptic longitude. Strict
/// "apparent" obliquity would add nutation (Δε) — deferred to Stage 4.
pub fn meanObliquity(jd_tdb: f64) f64 {
    const T = (jd_tdb - 2451545.0) / 36525.0;
    // Arcseconds; IAU 2006 P03 coefficients (Hilton et al. 2006 Table 1).
    const eps_as = 84381.406 -
        46.836769 * T -
        0.0001831 * T * T +
        0.00200340 * T * T * T -
        5.76e-7 * T * T * T * T -
        4.34e-8 * T * T * T * T * T;
    return eps_as * rad_per_arcsec;
}

/// Rotate a cartesian vector by angle θ about the X axis: (y, z) spins,
/// x stays fixed. Positive θ carries +y toward +z.
pub fn rotateX(v: [3]f64, theta: f64) [3]f64 {
    const c = @cos(theta);
    const s = @sin(theta);
    return .{
        v[0],
        c * v[1] - s * v[2],
        s * v[1] + c * v[2],
    };
}

/// Convert ICRF (ICRS, equatorial J2000) to J2000 mean ecliptic: rotate
/// around the x-axis by negative obliquity. Preserves x, pivots y and z.
pub fn icrfEquatorialToEclipticJ2000(v_xyz: [3]f64) [3]f64 {
    return rotateX(v_xyz, -obliquity_j2000_rad);
}

/// Cartesian (x, y, z) → spherical (L, B, R). L in [0, 2π), B in [-π/2, π/2],
/// R = |v|.
pub const Spherical = struct { L: f64, B: f64, R: f64 };

pub fn cartesianToSpherical(v: [3]f64) Spherical {
    const r = @sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
    const l_raw = std.math.atan2(v[1], v[0]);
    const tau = std.math.tau;
    const L = if (l_raw < 0.0) l_raw + tau else l_raw;
    const B = std.math.asin(std.math.clamp(v[2] / r, -1.0, 1.0));
    return .{ .L = L, .B = B, .R = r };
}

// ---------------------------------------------------------------------------
// Precession of the mean ecliptic — Meeus (Astronomical Algorithms, ch. 21).
// These are IAU 1976-derived; accuracy ~1 arcsec over a century. Stage 4
// will upgrade to IAU 2006 P03 for sub-mas precision.
// ---------------------------------------------------------------------------

/// Precess an (L, B) pair given in J2000 mean ecliptic to the mean ecliptic
/// of JD `jd_tdb`. Distance R is invariant under this rotation — callers
/// pass it through unchanged.
///
/// Reference: Meeus eq 21.6-21.7. T is Julian centuries TT from J2000.0;
/// TDB ≈ TT at the sub-millisecond level over our 400-year range, so we
/// treat them as identical.
pub fn precessEclipticJ2000ToDate(jd_tdb: f64, L_j2000: f64, B_j2000: f64) struct { L: f64, B: f64 } {
    const T = (jd_tdb - 2451545.0) / 36525.0;

    // η — inclination of ecliptic-of-date to J2000 ecliptic (arcsec).
    const eta_as = (47.0029 * T) - (0.03302 * T * T) + (0.00006 * T * T * T);
    // Π — longitude (on J2000 ecliptic) of the ascending node of the
    // ecliptic-of-date. Meeus gives 174°.876384 − 869″.8089·T + 0.03536″·T².
    // Convert to radians, handling degrees+arcsec mix carefully.
    const pi_deg: f64 = 174.876384;
    const pi_as: f64 = -869.8089 * T + 0.03536 * T * T;
    const Pi = pi_deg * std.math.pi / 180.0 + pi_as * rad_per_arcsec;
    // p — general precession in longitude (arcsec).
    const p_as = (5029.0966 * T) + (1.11113 * T * T) - (0.000006 * T * T * T);

    const eta = eta_as * rad_per_arcsec;
    const p = p_as * rad_per_arcsec;

    const A = @cos(eta) * @cos(B_j2000) * @sin(Pi - L_j2000) - @sin(eta) * @sin(B_j2000);
    const B_num = @cos(B_j2000) * @cos(Pi - L_j2000);
    const C = @cos(eta) * @sin(B_j2000) + @sin(eta) * @cos(B_j2000) * @sin(Pi - L_j2000);

    var L_new = p + Pi - std.math.atan2(A, B_num);
    const tau = std.math.tau;
    L_new = @mod(L_new, tau);
    if (L_new < 0.0) L_new += tau;

    return .{ .L = L_new, .B = std.math.asin(std.math.clamp(C, -1.0, 1.0)) };
}

// ============================================================================
// Tests
// ============================================================================

const testing = std.testing;

test "rotateX: right-hand rule" {
    // +y rotated by +π/2 about X → +z.
    const r = rotateX(.{ 0, 1, 0 }, std.math.pi / 2.0);
    try testing.expectApproxEqAbs(@as(f64, 0), r[0], 1e-15);
    try testing.expectApproxEqAbs(@as(f64, 0), r[1], 1e-15);
    try testing.expectApproxEqAbs(@as(f64, 1), r[2], 1e-15);
}

test "icrfEquatorialToEclipticJ2000: z-axis (celestial pole) → tilted" {
    // ICRF +z (celestial north pole) rotated by -ε becomes a vector in
    // the yz-plane at angle ε below the ecliptic pole. Expected:
    //   x = 0, y = +sin(ε), z = +cos(ε).
    const r = icrfEquatorialToEclipticJ2000(.{ 0, 0, 1 });
    try testing.expectApproxEqAbs(@as(f64, 0), r[0], 1e-15);
    try testing.expectApproxEqAbs(@sin(obliquity_j2000_rad), r[1], 1e-15);
    try testing.expectApproxEqAbs(@cos(obliquity_j2000_rad), r[2], 1e-15);
}

test "cartesianToSpherical: axis unit vectors" {
    {
        const s = cartesianToSpherical(.{ 1, 0, 0 });
        try testing.expectApproxEqAbs(@as(f64, 0), s.L, 1e-15);
        try testing.expectApproxEqAbs(@as(f64, 0), s.B, 1e-15);
        try testing.expectApproxEqAbs(@as(f64, 1), s.R, 1e-15);
    }
    {
        const s = cartesianToSpherical(.{ 0, 1, 0 });
        try testing.expectApproxEqAbs(std.math.pi / 2.0, s.L, 1e-15);
    }
    {
        const s = cartesianToSpherical(.{ -1, 0, 0 });
        try testing.expectApproxEqAbs(std.math.pi, s.L, 1e-15);
    }
    {
        const s = cartesianToSpherical(.{ 0, -1, 0 });
        // atan2(-1, 0) = -π/2 → wrapped to 3π/2
        try testing.expectApproxEqAbs(3.0 * std.math.pi / 2.0, s.L, 1e-14);
    }
    {
        const s = cartesianToSpherical(.{ 0, 0, 2 });
        try testing.expectApproxEqAbs(std.math.pi / 2.0, s.B, 1e-15);
        try testing.expectApproxEqAbs(@as(f64, 2), s.R, 1e-15);
    }
}

test "meanObliquity: J2000 matches constant" {
    try testing.expectApproxEqAbs(obliquity_j2000_rad, meanObliquity(2451545.0), 1.0e-15);
}

test "meanObliquity: decreases ~46.8″/century" {
    const eps_j2000 = meanObliquity(2451545.0);
    const eps_j2100 = meanObliquity(2451545.0 + 36525.0);
    const d_as = (eps_j2000 - eps_j2100) * arcsec_per_rad;
    // Linear term is 46.836769″/cy; at T=1 the T² and T³ corrections nudge
    // the first-difference to 46.8349″. 0.01″ tolerance captures the
    // leading term while allowing for higher-order corrections.
    try testing.expectApproxEqAbs(@as(f64, 46.835), d_as, 0.01);
}

test "precessEclipticJ2000ToDate: identity at J2000" {
    const L = 1.5;
    const B = 0.1;
    const r = precessEclipticJ2000ToDate(2451545.0, L, B);
    try testing.expectApproxEqAbs(L, r.L, 1e-10);
    try testing.expectApproxEqAbs(B, r.B, 1e-10);
}

test "precessEclipticJ2000ToDate: one-century drift is ~50'/cy in longitude" {
    // At β = 0 on the J2000 ecliptic, precession in longitude is
    // p ≈ 5029″/cy. One century → 5029″ ≈ 0.0244 rad.
    // Latitude picks up a small drift too, because ecliptic-of-date is
    // tilted from J2000 ecliptic by η ≈ 47″/cy. Object at J2000 (L=0,B=0)
    // lands a few arcsec off the new ecliptic — ~4.4″ for L=0 specifically.
    const L0: f64 = 0.0;
    const B0: f64 = 0.0;
    const r = precessEclipticJ2000ToDate(2451545.0 + 36525.0, L0, B0);
    const expected_rad: f64 = 5029.0966 * rad_per_arcsec;
    try testing.expectApproxEqAbs(expected_rad, r.L, 1.0e-5);
    // Bound the latitude drift to ≤ η (the ecliptic-obliquity change).
    try testing.expect(@abs(r.B) < 50.0 * rad_per_arcsec);
}
