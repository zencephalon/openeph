//! VSOP87D analytical backend.
//!
//! Per-planet coefficient modules are auto-generated; evaluator and
//! dispatch live here. See tools/vsop87_gen.py for provenance.

pub const evaluator = @import("vsop87/evaluator.zig");
pub const Term = evaluator.Term;
pub const PlanetSeries = evaluator.PlanetSeries;
pub const Coords = evaluator.Coords;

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

pub const mercury = @import("vsop87/mercury.zig");
pub const venus = @import("vsop87/venus.zig");
pub const earth = @import("vsop87/earth.zig");
pub const mars = @import("vsop87/mars.zig");
pub const jupiter = @import("vsop87/jupiter.zig");
pub const saturn = @import("vsop87/saturn.zig");
pub const uranus = @import("vsop87/uranus.zig");
pub const neptune = @import("vsop87/neptune.zig");

/// Evaluate VSOP87D for the given planet at JD TDB.
/// Returns (L, B, R) in (rad, rad, AU), heliocentric ecliptic of date.
pub fn evaluate(planet: Planet, jd_tdb: f64) Coords {
    return switch (planet) {
        .mercury => evaluator.evaluate(mercury.series, jd_tdb),
        .venus => evaluator.evaluate(venus.series, jd_tdb),
        .earth => evaluator.evaluate(earth.series, jd_tdb),
        .mars => evaluator.evaluate(mars.series, jd_tdb),
        .jupiter => evaluator.evaluate(jupiter.series, jd_tdb),
        .saturn => evaluator.evaluate(saturn.series, jd_tdb),
        .uranus => evaluator.evaluate(uranus.series, jd_tdb),
        .neptune => evaluator.evaluate(neptune.series, jd_tdb),
    };
}

test {
    @import("std").testing.refAllDecls(@This());
}

comptime {
    // Hand-maintained imports for tests living alongside
    // generated modules. Add new test files here.
    _ = @import("vsop87/reference_test.zig");
    _ = @import("vsop87/de_comparison_test.zig");
}
