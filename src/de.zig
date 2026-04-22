//! JPL Development Ephemeris backend.
//!
//! Re-exports the submodules so callers write `openeph.de.Body`, etc.

pub const format = @import("de/format.zig");
pub const header = @import("de/header.zig");

pub const Body = format.Body;
pub const Header = format.Header;
pub const IPTEntry = format.IPTEntry;

test {
    @import("std").testing.refAllDecls(@This());
}
