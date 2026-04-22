//! JPL Development Ephemeris backend.
//!
//! Re-exports the submodules so callers write `openeph.de.Body`, etc.

pub const format = @import("de/format.zig");
pub const header = @import("de/header.zig");
pub const reader = @import("de/reader.zig");

// Horizons fixture test lives in its own file — pulled in by refAllDecls.
comptime {
    _ = @import("de/horizons_test.zig");
}

pub const Body = format.Body;
pub const Header = format.Header;
pub const IPTEntry = format.IPTEntry;
pub const File = reader.File;
pub const State = reader.State;

test {
    @import("std").testing.refAllDecls(@This());
}
