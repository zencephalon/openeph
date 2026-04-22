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

pub const Backend = union(enum) {
    vsop87: void,
    de: *de_mod.File,

    /// Heliocentric ecliptic-of-date position of the given planet.
    pub fn heliocentric(self: Backend, planet: Planet, jd_tdb: f64) Error!Heliocentric {
        switch (self) {
            .vsop87 => {
                const v = vsop87.evaluate(vsopPlanet(planet), jd_tdb);
                return .{ .L = v.L, .B = v.B, .R = v.R };
            },
            .de => |file| return deHeliocentric(file, planet, jd_tdb),
        }
    }
};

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

test "Backend.vsop87 returns VSOP87D directly" {
    const b: Backend = .vsop87;
    const h = try b.heliocentric(.mercury, 2451545.0);
    try testing.expect(h.L > 0.0 and h.L < std.math.tau);
    try testing.expect(@abs(h.B) < 1.0); // sanity
    try testing.expect(h.R > 0.3 and h.R < 0.5); // Mercury ~0.4 AU
}

test "Backend.de requires a file and matches VSOP87 to within Stage 2 tolerance" {
    const de_path = "ephe/linux_p1550p2650.440";
    var file = de_mod.File.open(testing.allocator, de_path) catch |e| switch (e) {
        error.FileNotFound => return error.SkipZigTest,
        else => return e,
    };
    defer file.close();

    const be_de: Backend = .{ .de = &file };
    const be_v: Backend = .vsop87;

    // Earth at J2000 — the mapping that used to bite us. Should agree to
    // sub-arcsec after the EMB → geocenter correction.
    const h_de = try be_de.heliocentric(.earth, 2451545.0);
    const h_v = try be_v.heliocentric(.earth, 2451545.0);
    const dL = @abs(h_de.L - h_v.L);
    try testing.expect(dL < 2.0 * transforms.rad_per_arcsec);
}
