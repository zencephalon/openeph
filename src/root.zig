//! openeph — open-source astrology ephemeris.
//!
//! Public API surface. See IMPLEMENTATION_PLAN.md for staging and scope.

pub const cheby = @import("cheby.zig");
pub const de = @import("de.zig");
pub const vsop87 = @import("vsop87.zig");

test {
    // Pull in tests from all submodules so `zig build test` exercises them.
    @import("std").testing.refAllDecls(@This());
}
