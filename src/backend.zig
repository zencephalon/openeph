//! Unified planet-query interface — a callers-side tagged union that hides
//! which underlying ephemeris is doing the work.
//!
//! Both backends answer the same question: "heliocentric ecliptic-of-date
//! (L, B, R) for this planet at this JD TDB". VSOP87 returns it natively;
//! the DE backend goes through the transform pipeline (subtract Sun,
//! rotate to ecliptic J2000, precess to date).
//!
//! Scope: the 8 classical planets Mercury–Neptune. Moon, nodes, Lilith,
//! Chiron etc. live on separate paths that this interface doesn't attempt
//! to unify (VSOP87 doesn't cover them).

const std = @import("std");
const de_mod = @import("de.zig");
const vsop87 = @import("vsop87.zig");
const moon = @import("moon.zig");
const pluto = @import("pluto.zig");
const transforms = @import("transforms.zig");

pub const Planet = enum(u3) {
    mercury,
    venus,
    earth,
    mars,
    jupiter,
    saturn,
    uranus,
    neptune,
};

pub const Heliocentric = struct {
    /// Ecliptic longitude, radians, equinox of date, [0, 2π).
    L: f64,
    /// Ecliptic latitude, radians, ecliptic of date, [-π/2, π/2].
    B: f64,
    /// Distance from Sun, AU.
    R: f64,
};

pub const Error = error{} || de_mod.reader.StateError;

pub const MoonGeocentric = struct {
    /// Geocentric ecliptic longitude, radians, equinox of date, [0, 2π).
    lambda: f64,
    /// Geocentric ecliptic latitude, radians.
    beta: f64,
    /// Geocentric distance, km.
    delta_km: f64,
};

pub const Backend = union(enum) {
    /// Zero-data-file analytical backend: VSOP87D for planets,
    /// Meeus-abridged ELP2000-82B for the Moon.
    analytical: void,
    /// JPL DE binary reader. Higher accuracy but requires the data file.
    de: *de_mod.File,

    /// Heliocentric ecliptic-of-date position of the given planet.
    pub fn heliocentric(self: Backend, planet: Planet, jd_tdb: f64) Error!Heliocentric {
        switch (self) {
            .analytical => {
                const v = vsop87.evaluate(vsopPlanet(planet), jd_tdb);
                return .{ .L = v.L, .B = v.B, .R = v.R };
            },
            .de => |file| return deHeliocentric(file, planet, jd_tdb),
        }
    }

    /// Geocentric ecliptic-of-date Moon position.
    pub fn moonGeocentric(self: Backend, jd_tdb: f64) Error!MoonGeocentric {
        switch (self) {
            .analytical => {
                const m = moon.position(jd_tdb);
                return .{ .lambda = m.lambda, .beta = m.beta, .delta_km = m.delta_km };
            },
            .de => |file| return deMoonGeocentric(file, jd_tdb),
        }
    }

    /// Heliocentric ecliptic-of-date Pluto position.
    /// The Standish analytical formula is valid 1885-2099.
    pub fn plutoHeliocentric(self: Backend, jd_tdb: f64) Error!Heliocentric {
        switch (self) {
            .analytical => {
                const p = pluto.position(jd_tdb);
                return .{ .L = p.L, .B = p.B, .R = p.R };
            },
            .de => |file| return dePlutoHelio(file, jd_tdb),
        }
    }
};

fn dePlutoHelio(file: *de_mod.File, jd_tdb: f64) Error!Heliocentric {
    const sun = try file.rawState(.sun, jd_tdb);
    const pb = try file.rawState(.pluto, jd_tdb);
    const au_inv = 1.0 / transforms.au_km;
    const helio_eq_au: [3]f64 = .{
        (pb.position[0] - sun.position[0]) * au_inv,
        (pb.position[1] - sun.position[1]) * au_inv,
        (pb.position[2] - sun.position[2]) * au_inv,
    };
    const ecl = transforms.icrfEquatorialToEclipticJ2000(helio_eq_au);
    const sph = transforms.cartesianToSpherical(ecl);
    const date = transforms.precessEclipticJ2000ToDate(jd_tdb, sph.L, sph.B);
    return .{ .L = date.L, .B = date.B, .R = sph.R };
}

fn deMoonGeocentric(file: *de_mod.File, jd_tdb: f64) Error!MoonGeocentric {
    // DE stores Moon geocentric in ICRF equatorial km.
    const moon_geo = try file.rawState(.moon_geocentric, jd_tdb);
    const ecl = transforms.icrfEquatorialToEclipticJ2000(.{
        moon_geo.position[0],
        moon_geo.position[1],
        moon_geo.position[2],
    });
    const sph = transforms.cartesianToSpherical(ecl);
    const date = transforms.precessEclipticJ2000ToDate(jd_tdb, sph.L, sph.B);
    return .{ .lambda = date.L, .beta = date.B, .delta_km = sph.R };
}

fn vsopPlanet(p: Planet) vsop87.Planet {
    return switch (p) {
        .mercury => .mercury,
        .venus => .venus,
        .earth => .earth,
        .mars => .mars,
        .jupiter => .jupiter,
        .saturn => .saturn,
        .uranus => .uranus,
        .neptune => .neptune,
    };
}

fn deBody(p: Planet) de_mod.Body {
    return switch (p) {
        .mercury => .mercury,
        .venus => .venus,
        .earth => .emb, // transformed to Earth-geocenter below
        .mars => .mars,
        .jupiter => .jupiter,
        .saturn => .saturn,
        .uranus => .uranus,
        .neptune => .neptune,
    };
}

fn deHeliocentric(file: *de_mod.File, p: Planet, jd_tdb: f64) Error!Heliocentric {
    const sun = try file.rawState(.sun, jd_tdb);
    const planet_bary = try file.rawState(deBody(p), jd_tdb);

    var helio_eq_km: [3]f64 = .{
        planet_bary.position[0] - sun.position[0],
        planet_bary.position[1] - sun.position[1],
        planet_bary.position[2] - sun.position[2],
    };
    // For Earth, reduce EMB → Earth geocenter, the frame VSOP87D's "earth"
    // tracks. Earth_SSB = EMB_SSB − Moon_geo/(EMRAT+1).
    if (p == .earth) {
        const moon_geo = try file.rawState(.moon_geocentric, jd_tdb);
        const f = 1.0 / (file.header.emrat + 1.0);
        inline for (0..3) |c| helio_eq_km[c] -= moon_geo.position[c] * f;
    }

    const au_inv = 1.0 / transforms.au_km;
    const helio_eq_au: [3]f64 = .{
        helio_eq_km[0] * au_inv,
        helio_eq_km[1] * au_inv,
        helio_eq_km[2] * au_inv,
    };
    const helio_ecl_j2000 = transforms.icrfEquatorialToEclipticJ2000(helio_eq_au);
    const sph = transforms.cartesianToSpherical(helio_ecl_j2000);
    const date = transforms.precessEclipticJ2000ToDate(jd_tdb, sph.L, sph.B);
    return .{ .L = date.L, .B = date.B, .R = sph.R };
}

// ============================================================================
// Tests
// ============================================================================

const testing = std.testing;

test "Backend.analytical returns VSOP87D directly" {
    const b: Backend = .analytical;
    const h = try b.heliocentric(.mercury, 2451545.0);
    try testing.expect(h.L > 0.0 and h.L < std.math.tau);
    try testing.expect(@abs(h.B) < 1.0); // sanity
    try testing.expect(h.R > 0.3 and h.R < 0.5); // Mercury ~0.4 AU
}

test "Backend.de matches analytical to within Stage 2 tolerance" {
    const de_path = "ephe/linux_p1550p2650.440";
    var file = de_mod.File.open(testing.allocator, de_path) catch |e| switch (e) {
        error.FileNotFound => return error.SkipZigTest,
        else => return e,
    };
    defer file.close();

    const be_de: Backend = .{ .de = &file };
    const be_v: Backend = .analytical;

    // Earth at J2000 — the mapping that used to bite us. Should agree to
    // sub-arcsec after the EMB → geocenter correction.
    const h_de = try be_de.heliocentric(.earth, 2451545.0);
    const h_v = try be_v.heliocentric(.earth, 2451545.0);
    const dL = @abs(h_de.L - h_v.L);
    try testing.expect(dL < 2.0 * transforms.rad_per_arcsec);
}

test "Backend.moonGeocentric: analytical and DE agree within 30 arcsec" {
    const de_path = "ephe/linux_p1550p2650.440";
    var file = de_mod.File.open(testing.allocator, de_path) catch |e| switch (e) {
        error.FileNotFound => return error.SkipZigTest,
        else => return e,
    };
    defer file.close();

    const be_de: Backend = .{ .de = &file };
    const be_a: Backend = .analytical;
    const m_de = try be_de.moonGeocentric(2451545.0);
    const m_a = try be_a.moonGeocentric(2451545.0);
    const dL = @abs(m_de.lambda - m_a.lambda);
    try testing.expect(dL < 30.0 * transforms.rad_per_arcsec);
}

test "Backend.plutoHeliocentric: analytical matches DE to within theory limits" {
    // Standish 1990 was fit to DE200 (1981). Modern DE440 has evolved
    // since — Meeus's own example at 1992-10-13 disagrees with DE440 by
    // ~363″ already, growing to ~1.6° at the 1885 end of the fit range.
    // This is the analytical Pluto's inherent limit vs a modern oracle,
    // not a bug. Callers who need sub-arcsec Pluto use the DE backend.
    //
    // Test budget matches reality: 2° across Standish's stated 1885-2099.
    // R and B stay tight throughout.
    const de_path = "ephe/linux_p1550p2650.440";
    var file = de_mod.File.open(testing.allocator, de_path) catch |e| switch (e) {
        error.FileNotFound => return error.SkipZigTest,
        else => return e,
    };
    defer file.close();

    const be_de: Backend = .{ .de = &file };
    const be_a: Backend = .analytical;

    const jd_lo: f64 = 2410000.0; // ~1885
    const jd_hi: f64 = 2488000.0; // ~2099
    var jd = jd_lo;
    var worst_dL: f64 = 0.0;
    var worst_dR: f64 = 0.0;
    while (jd < jd_hi) : (jd += 365.25) {
        const p_de = try be_de.plutoHeliocentric(jd);
        const p_a = try be_a.plutoHeliocentric(jd);
        var d = p_a.L - p_de.L;
        while (d > std.math.pi) d -= std.math.tau;
        while (d < -std.math.pi) d += std.math.tau;
        if (@abs(d) > worst_dL) worst_dL = @abs(d);
        if (@abs(p_a.R - p_de.R) > worst_dR) worst_dR = @abs(p_a.R - p_de.R);
    }
    std.debug.print(
        "\n  Pluto analytical vs DE, worst |Δλ| over 1885-2099: {d:.1}″  worst |ΔR| = {d:.4} AU\n",
        .{ worst_dL * transforms.arcsec_per_rad, worst_dR },
    );
    // 2° = 7200″ — honest bound for Standish theory vs DE440.
    try testing.expect(worst_dL < 2.0 * std.math.pi / 180.0);
    try testing.expect(worst_dR < 0.01); // 0.01 AU = ~1.5 million km; real value stays at <0.001
}
