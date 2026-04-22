//! Sidereal time — the angle that drives the house-system calculation.
//!
//! House cusps depend on Local Sidereal Time (the Right Ascension of the
//! local meridian). Everything in `houses.zig` takes LST as input, so this
//! module's job is converting a civil timestamp (UT1 expressed as a Julian
//! Date) into sidereal-time angles.
//!
//! We implement **mean** sidereal time here. The gap between mean and
//! apparent sidereal time is the equation of the equinoxes (nutation
//! projected onto the equator) — at most ~1″, and that's a Stage 4 add.
//! The houses module will accept either flavor, so upgrading later is a
//! one-line swap at the call site.
//!
//! Time-scale note: GMST is defined from UT1 (Earth rotation), not TT/TDB.
//! Over our 1800-2200 range |UT1 − UTC| ≤ 0.9 s by definition, so callers
//! who pass JD_UTC introduce ≤ 13″ of sidereal-time error — visible at
//! arcsecond scale but irrelevant for astrology. Strict callers can layer
//! ΔUT1 on top. TT vs UT1 differs by ΔT (~70 s today, ~tens-of-minutes at
//! edges of the range): **do not** pass a TDB/TT JD here — that would be
//! a ~15′ sidereal-time error at 2200.
//!
//! Reference: Meeus, *Astronomical Algorithms* 2nd ed., chapter 12,
//! equation 12.4. Agrees with IAU 1982 / IAU 2006 mean-sidereal formulas
//! to sub-arcsecond in our date range.

const std = @import("std");

const deg_per_rad: f64 = 180.0 / std.math.pi;
const rad_per_deg: f64 = std.math.pi / 180.0;

/// Greenwich Mean Sidereal Time at `jd_ut1`, in radians, wrapped to
/// [0, 2π). Meeus eq 12.4.
///
/// Input is UT1 expressed as a Julian Date (fractional day from noon UT1).
/// See module doc for the UT1-vs-UTC-vs-TT distinction.
pub fn gmst(jd_ut1: f64) f64 {
    const D = jd_ut1 - 2451545.0; // days since J2000.0
    const T = D / 36525.0; // Julian centuries
    const T2 = T * T;
    const T3 = T2 * T;

    // Meeus 12.4 — in degrees, valid over millennia around J2000.
    const theta_deg = 280.46061837 +
        360.98564736629 * D +
        0.000387933 * T2 -
        T3 / 38710000.0;

    return wrapRad(theta_deg * rad_per_deg);
}

/// Local Mean Sidereal Time at a geographic longitude, in radians,
/// wrapped to [0, 2π).
///
/// `longitude_east_rad` is positive east of Greenwich (astronomical
/// convention, matches IAU and IERS). Some older sources use positive-
/// west — callers passing that will get an LST ~12h off.
pub fn lmst(jd_ut1: f64, longitude_east_rad: f64) f64 {
    return wrapRad(gmst(jd_ut1) + longitude_east_rad);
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

test "gmst matches Meeus example 12.a at 0h UT 1987-04-10" {
    // Meeus example 12.a: JD 2446895.5 (1987 April 10, 0h UT).
    // Expected θ_0 = 13h 10m 46.3668s
    //              = (13 + 10/60 + 46.3668/3600) * 15°
    //              = 197.69319444°
    const jd: f64 = 2446895.5;
    const theta = gmst(jd);
    const expected_deg: f64 = 13.0 * 15.0 + 10.0 / 60.0 * 15.0 + 46.3668 / 3600.0 * 15.0;
    const got_deg = theta * deg_per_rad;
    // Meeus quotes to 0.0001s (= 0.0015″ of angle); our formula should match
    // to ~1e-6 deg.
    try testing.expectApproxEqAbs(expected_deg, got_deg, 1.0e-5);
}

test "gmst matches Meeus example 12.b at 19:21:00 UT 1987-04-10" {
    // Meeus 12.b: JD 2446896.30625 (1987-04-10 19:21:00 UT).
    // Expected θ = 8h 34m 57.0896s = 128.7378733°.
    const jd: f64 = 2446896.30625;
    const theta = gmst(jd);
    const expected_deg: f64 = 8.0 * 15.0 + 34.0 / 60.0 * 15.0 + 57.0896 / 3600.0 * 15.0;
    try testing.expectApproxEqAbs(expected_deg, theta * deg_per_rad, 1.0e-5);
}

test "gmst advances 360.9856°/solar day (sidereal rate)" {
    // Between two successive 0h UT moments, GMST advances by one full
    // turn plus the daily precession of the mean equinox — net
    // 360.98564736629°/day per Meeus 12.4.
    const jd0: f64 = 2451545.0;
    const jd1 = jd0 + 1.0;
    var d = gmst(jd1) - gmst(jd0);
    while (d < 0.0) d += std.math.tau;
    const d_deg = d * deg_per_rad;
    // 360.98564... mod 360 = 0.98564...
    try testing.expectApproxEqAbs(@as(f64, 0.98564736629), d_deg, 1.0e-6);
}

test "gmst at J2000.0 (JD 2451545.0 = 2000-01-01 12:00 UT1) ≈ 18h 41m 50.5s" {
    // Well-known value: at J2000 epoch noon UT1, GMST is 18h 41m 50.54841s.
    const jd: f64 = 2451545.0;
    const got = gmst(jd);
    const expected_deg: f64 = 18.0 * 15.0 + 41.0 / 60.0 * 15.0 + 50.54841 / 3600.0 * 15.0;
    try testing.expectApproxEqAbs(expected_deg, got * deg_per_rad, 1.0e-5);
}

test "lmst adds longitude east" {
    const jd: f64 = 2451545.0;
    const lon_e: f64 = 30.0 * rad_per_deg; // 30°E (e.g. Cairo-ish)
    const want = wrapRad(gmst(jd) + lon_e);
    const got = lmst(jd, lon_e);
    try testing.expectApproxEqAbs(want, got, 1.0e-15);
}

test "lmst: 180°W (-π) and 180°E (+π) wrap to same meridian" {
    const jd: f64 = 2451545.0;
    const a = lmst(jd, std.math.pi);
    const b = lmst(jd, -std.math.pi);
    try testing.expectApproxEqAbs(a, b, 1.0e-15);
}
