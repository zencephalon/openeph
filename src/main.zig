//! Sanity-check binary. Prints DE440 state vectors at J2000.0 for spot-check
//! against JPL Horizons.

const std = @import("std");
const openeph = @import("openeph");

pub fn main() !void {
    var gpa_state = std.heap.GeneralPurposeAllocator(.{}){};
    defer _ = gpa_state.deinit();
    const alloc = gpa_state.allocator();

    var stdout_buffer: [4096]u8 = undefined;
    var stdout_writer = std.fs.File.stdout().writer(&stdout_buffer);
    const out = &stdout_writer.interface;

    var f = openeph.de.File.open(alloc, "ephe/linux_p1550p2650.440") catch |e| {
        try out.print("cannot open DE440: {s}\n", .{@errorName(e)});
        try out.flush();
        return;
    };
    defer f.close();

    const jd = 2451545.0; // J2000.0 TDB
    try out.print("DE{d}, J2000.0 TDB (JD {d})\n", .{ f.header.de_number, jd });
    try out.print("AU = {d} km, EMRAT = {d}\n\n", .{ f.header.au_km, f.header.emrat });

    const bodies = [_]struct { body: openeph.de.Body, name: []const u8 }{
        .{ .body = .sun, .name = "Sun" },
        .{ .body = .emb, .name = "EMB" },
        .{ .body = .moon_geocentric, .name = "Moon (geo)" },
    };
    for (bodies) |b| {
        const s = try f.rawState(b.body, jd);
        try out.print("{s:10} pos [km]  = [{d: >18.6}, {d: >18.6}, {d: >18.6}]\n", .{ b.name, s.position[0], s.position[1], s.position[2] });
        try out.print("           vel [km/d]= [{d: >18.9}, {d: >18.9}, {d: >18.9}]\n", .{ s.velocity[0], s.velocity[1], s.velocity[2] });
    }

    // Derived centers.
    try out.print("\nDerived:\n", .{});
    const sun_ssb = try f.stateBarycentric(.sun, jd);
    const earth_sun = try f.stateGeocentric(.sun, jd);
    // Earth-Sun distance, one way or the other.
    const r = @sqrt(earth_sun.position[0] * earth_sun.position[0] +
        earth_sun.position[1] * earth_sun.position[1] +
        earth_sun.position[2] * earth_sun.position[2]);
    try out.print("  |Earth→Sun| = {d:.9} AU   ({d:.3} km)\n", .{ r / f.header.au_km, r });
    _ = sun_ssb;
    try out.flush();
}
