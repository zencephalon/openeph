//! Example binary — will be replaced by a real CLI in Stage 5.
//! For now it queries both backends for Mercury at J2000 as a smoke test.

const std = @import("std");
const openeph = @import("openeph");

pub fn main() !void {
    var gpa_state = std.heap.GeneralPurposeAllocator(.{}){};
    defer _ = gpa_state.deinit();
    const alloc = gpa_state.allocator();

    var stdout_buffer: [1024]u8 = undefined;
    var stdout_writer = std.fs.File.stdout().writer(&stdout_buffer);
    const out = &stdout_writer.interface;

    const jd: f64 = 2451545.0; // J2000.0

    // VSOP87 backend: zero data files, always available.
    const be_vsop: openeph.Backend = .vsop87;
    const v = try be_vsop.heliocentric(.mercury, jd);
    try out.print("Mercury at J2000 (VSOP87):     L = {d:.6} rad, B = {d:.6} rad, R = {d:.6} AU\n", .{ v.L, v.B, v.R });

    // DE backend: needs ephe/linux_p1550p2650.440.
    if (openeph.de.File.open(alloc, "ephe/linux_p1550p2650.440")) |opened| {
        var f = opened;
        defer f.close();
        const be_de: openeph.Backend = .{ .de = &f };
        const d = try be_de.heliocentric(.mercury, jd);
        try out.print("Mercury at J2000 (DE440):      L = {d:.6} rad, B = {d:.6} rad, R = {d:.6} AU\n", .{ d.L, d.B, d.R });
        const dL_as = (d.L - v.L) * openeph.transforms.arcsec_per_rad;
        try out.print("ΔL = {d:.3}″\n", .{dL_as});
    } else |_| {
        try out.print("(DE440 not present — skipping DE comparison)\n", .{});
    }
    try out.flush();
}
