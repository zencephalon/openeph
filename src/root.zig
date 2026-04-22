//! openeph — open-source astrology ephemeris.
//!
//! Public API surface. See IMPLEMENTATION_PLAN.md for staging and scope.

pub const cheby = @import("cheby.zig");
pub const de = @import("de.zig");
pub const vsop87 = @import("vsop87.zig");
pub const transforms = @import("transforms.zig");
pub const backend = @import("backend.zig");
pub const moon = @import("moon.zig");
pub const moon_points = @import("moon_points.zig");
pub const pluto = @import("pluto.zig");
pub const sidereal = @import("sidereal.zig");
pub const houses = @import("houses.zig");
pub const aspects = @import("aspects.zig");

comptime {
    _ = @import("moon_de_test.zig");
}

pub const Backend = backend.Backend;
pub const Planet = backend.Planet;
pub const Heliocentric = backend.Heliocentric;

test {
    // Pull in tests from all submodules so `zig build test` exercises them.
    @import("std").testing.refAllDecls(@This());
}
