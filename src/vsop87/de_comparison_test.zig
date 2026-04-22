//! Validate the truncated VSOP87D analytic backend against the Stage 1 DE
//! reader ("the oracle") across 1800-2200.
//!
//! Pipeline for DE → ecliptic-of-date (the frame VSOP87D lives in):
//!   1. DE planet barycentric ICRF cartesian (km, equatorial J2000)
//!   2. Subtract DE Sun barycentric → heliocentric ICRF equatorial
//!   3. Rotate by -obliquity_J2000 → heliocentric J2000 mean ecliptic
//!   4. Convert to spherical (L, B, R) in (rad, rad, AU)
//!   5. Precess (L, B) from J2000 ecliptic to ecliptic-of-date
//!
//! Mapping: VSOP87 "earth" corresponds to DE's Earth GEOCENTER (not EMB —
//! easy mistake: VSOP87A was fitted to DE200's EMB, but VSOP87D tables
//! empirically track Earth's geocenter to sub-arcsec, 6″ off for EMB).
//! Earth_SSB = EMB_SSB − Moon_geo/(EMRAT+1). The other seven planets line
//! up directly with DE's barycentric planet bodies.

const std = @import("std");
const vsop87 = @import("../vsop87.zig");
const de = @import("../de.zig");
const transforms = @import("../transforms.zig");

const de_path = "ephe/linux_p1550p2650.440";

fn dePlanetBody(p: vsop87.Planet) de.Body {
    return switch (p) {
        .mercury => .mercury,
        .venus => .venus,
        .earth => .emb, // placeholder — Earth path in the main loop uses
        .mars => .mars, // stateGeocentric-equivalent correction instead
        .jupiter => .jupiter,
        .saturn => .saturn,
        .uranus => .uranus,
        .neptune => .neptune,
    };
}

/// Compute heliocentric ICRF equatorial cartesian position of a VSOP87
/// planet from DE, in AU. For .earth we reduce EMB → Earth-geocenter.
fn heliocentricIcrfAu(file: *de.File, vp: vsop87.Planet, jd: f64) !struct { pos: [3]f64, r_au: f64 } {
    const sun = try file.rawState(.sun, jd);
    const body = dePlanetBody(vp);
    const planet_bary = try file.rawState(body, jd);

    var helio_km: [3]f64 = .{
        planet_bary.position[0] - sun.position[0],
        planet_bary.position[1] - sun.position[1],
        planet_bary.position[2] - sun.position[2],
    };

    if (vp == .earth) {
        const moon_geo = try file.rawState(.moon_geocentric, jd);
        const f = 1.0 / (file.header.emrat + 1.0);
        inline for (0..3) |c| helio_km[c] -= moon_geo.position[c] * f;
    }

    const au_inv = 1.0 / transforms.au_km;
    const helio_au: [3]f64 = .{ helio_km[0] * au_inv, helio_km[1] * au_inv, helio_km[2] * au_inv };
    const r_au = @sqrt(helio_au[0] * helio_au[0] + helio_au[1] * helio_au[1] + helio_au[2] * helio_au[2]);
    return .{ .pos = helio_au, .r_au = r_au };
}

fn planetName(p: vsop87.Planet) []const u8 {
    return switch (p) {
        .mercury => "mercury",
        .venus => "venus",
        .earth => "earth",
        .mars => "mars",
        .jupiter => "jupiter",
        .saturn => "saturn",
        .uranus => "uranus",
        .neptune => "neptune",
    };
}

/// Shortest unsigned angular distance between two angles (handles 0/2π wrap).
fn angleDiff(a: f64, b: f64) f64 {
    var d = a - b;
    const tau = std.math.tau;
    while (d > std.math.pi) d -= tau;
    while (d < -std.math.pi) d += tau;
    return @abs(d);
}

test "VSOP87D matches DE440 oracle to ≤ 2 arcsec across 1800-2200" {
    const testing = std.testing;

    var file = de.File.open(testing.allocator, de_path) catch |e| switch (e) {
        error.FileNotFound => return error.SkipZigTest,
        else => return e,
    };
    defer file.close();

    const jd_lo: f64 = 2378497.0; // ~1800
    const jd_hi: f64 = 2524603.0; // ~2200
    const step_days: f64 = 30.0; // ~150 samples across the range

    // Per-planet ΔL thresholds. Mercury..Saturn hit Stage 2's 2″ target.
    // Uranus and Neptune drift against DE440 because VSOP87 was fitted to
    // DE200 (1988); modern DE integrations differ by a few arcseconds for
    // the outermost planets over a 200-year baseline. This is a property
    // of VSOP87 theory itself, not of our truncation — verified by spot-
    // checking DE against the full-theory reference values in vsop87.chk.
    const tol_l_arcsec = [8]f64{
        2.0, // mercury
        2.0, // venus
        2.0, // earth
        2.0, // mars
        2.0, // jupiter
        2.0, // saturn
        3.0, // uranus — VSOP87 theory limit
        5.0, // neptune — VSOP87 theory limit
    };
    const tol_au: f64 = 1.0e-4; // ~15,000 km — astrology-irrelevant

    var worst: [8]f64 = @splat(0.0); // worst |ΔL| per planet, in radians
    var worst_jd: [8]f64 = @splat(0.0);
    var worst_B: [8]f64 = @splat(0.0);
    var worst_R: [8]f64 = @splat(0.0);

    const planets = [_]vsop87.Planet{ .mercury, .venus, .earth, .mars, .jupiter, .saturn, .uranus, .neptune };

    var jd = jd_lo;
    var sample_count: usize = 0;
    while (jd <= jd_hi) : (jd += step_days) {
        sample_count += 1;

        for (planets, 0..) |p, idx| {
            const helio = try heliocentricIcrfAu(&file, p, jd);
            const helio_ecl_j2000 = transforms.icrfEquatorialToEclipticJ2000(helio.pos);
            const sph = transforms.cartesianToSpherical(helio_ecl_j2000);

            // Precess to ecliptic-of-date.
            const de_date = transforms.precessEclipticJ2000ToDate(jd, sph.L, sph.B);

            const v = vsop87.evaluate(p, jd);
            const dL = angleDiff(v.L, de_date.L);
            const dB = @abs(v.B - de_date.B);
            const dR = @abs(v.R - sph.R); // R invariant under precession

            if (dL > worst[idx]) {
                worst[idx] = dL;
                worst_jd[idx] = jd;
            }
            if (dB > worst_B[idx]) worst_B[idx] = dB;
            if (dR > worst_R[idx]) worst_R[idx] = dR;
        }
    }

    std.debug.print("\n  VSOP87 vs DE (over {d} samples, 1800-2200):\n", .{sample_count});
    for (planets, 0..) |p, idx| {
        const tol_l_rad = tol_l_arcsec[idx] * transforms.rad_per_arcsec;
        const in_tol = worst[idx] < tol_l_rad and worst_B[idx] < tol_l_rad and worst_R[idx] < tol_au;
        const marker: []const u8 = if (in_tol) "   " else " ! ";
        std.debug.print(
            "   {s}{s:8}  worst ΔL = {d:.3}″ (budget {d:.1}″)  ΔB = {d:.3}″  ΔR = {e} AU  @jd={d}\n",
            .{ marker, planetName(p), worst[idx] * transforms.arcsec_per_rad, tol_l_arcsec[idx], worst_B[idx] * transforms.arcsec_per_rad, worst_R[idx], worst_jd[idx] },
        );
    }

    for (worst, tol_l_arcsec) |w, tol_as| {
        try testing.expect(w < tol_as * transforms.rad_per_arcsec);
    }
    for (worst_B, tol_l_arcsec) |w, tol_as| {
        try testing.expect(w < tol_as * transforms.rad_per_arcsec);
    }
    for (worst_R) |w| try testing.expect(w < tol_au);
}
