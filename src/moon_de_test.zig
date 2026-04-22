//! Sweep the Meeus-abridged Moon against DE440 across 1800-2200.
//!
//! Pipeline for DE → Moon geocentric ecliptic-of-date:
//!   DE Moon-geocentric ICRF equatorial (km)
//!     → rotate by −ε₀ to J2000 ecliptic (AU → km again, R unaffected)
//!     → to spherical (L, B, R) in J2000 ecliptic
//!     → precess (L, B) J2000 → date
//!
//! Target: ≤ 30″ in longitude (abridged 60-term theory; full ELP2000 hits
//! 1″ but costs ~40k coefficients). 30″ is ~8 arcsec/minute of Moon
//! motion — invisible at typical astrology resolutions.
//!
//! For callers who need the canonical <1″ Moon, the DE backend already
//! provides it directly — the abridged analytical path is the zero-data
//! convenience.

const std = @import("std");
const de = @import("de.zig");
const moon = @import("moon.zig");
const transforms = @import("transforms.zig");

const de_path = "ephe/linux_p1550p2650.440";

fn angleDiff(a: f64, b: f64) f64 {
    var d = a - b;
    while (d > std.math.pi) d -= std.math.tau;
    while (d < -std.math.pi) d += std.math.tau;
    return @abs(d);
}

test "Meeus Moon matches DE440 to ≤ 30″ across 1800-2200" {
    const testing = std.testing;

    var file = de.File.open(testing.allocator, de_path) catch |e| switch (e) {
        error.FileNotFound => return error.SkipZigTest,
        else => return e,
    };
    defer file.close();

    const jd_lo: f64 = 2378497.0;
    const jd_hi: f64 = 2524603.0;
    const step_days: f64 = 30.0; // sample ~every lunar cycle; finer is slow, coarser misses peaks

    const tol_l_rad: f64 = 30.0 * transforms.rad_per_arcsec;
    const tol_b_rad: f64 = 30.0 * transforms.rad_per_arcsec;
    const tol_delta_km: f64 = 50.0;

    var worst_L: f64 = 0.0;
    var worst_L_jd: f64 = 0.0;
    var worst_B: f64 = 0.0;
    var worst_D: f64 = 0.0;

    var jd = jd_lo;
    var n: usize = 0;
    while (jd <= jd_hi) : (jd += step_days) {
        n += 1;

        // DE Moon geocentric ICRF (km). This is already geocentric — just
        // rotate to J2000 ecliptic and precess.
        const moon_geo = try file.rawState(.moon_geocentric, jd);
        const ecl = transforms.icrfEquatorialToEclipticJ2000(.{ moon_geo.position[0], moon_geo.position[1], moon_geo.position[2] });
        const sph = transforms.cartesianToSpherical(ecl);
        const date = transforms.precessEclipticJ2000ToDate(jd, sph.L, sph.B);

        const m = moon.position(jd);

        const dL = angleDiff(m.lambda, date.L);
        const dB = @abs(m.beta - date.B);
        const dD = @abs(m.delta_km - sph.R);

        if (dL > worst_L) {
            worst_L = dL;
            worst_L_jd = jd;
        }
        if (dB > worst_B) worst_B = dB;
        if (dD > worst_D) worst_D = dD;
    }

    std.debug.print(
        "\n  Meeus Moon vs DE440 ({d} samples):\n    worst |Δλ| = {d:.3}″  worst |Δβ| = {d:.3}″  worst |ΔΔ| = {d:.3} km  @jd={d}\n",
        .{ n, worst_L * transforms.arcsec_per_rad, worst_B * transforms.arcsec_per_rad, worst_D, worst_L_jd },
    );

    try testing.expect(worst_L < tol_l_rad);
    try testing.expect(worst_B < tol_b_rad);
    try testing.expect(worst_D < tol_delta_km);
}
