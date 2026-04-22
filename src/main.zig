//! Example binary — placeholder until Stage 5 adds a real CLI.
//! For now it just exercises the library so `zig build run` has something to do.

const std = @import("std");
const openeph = @import("openeph");

pub fn main() !void {
    var stdout_buffer: [1024]u8 = undefined;
    var stdout_writer = std.fs.File.stdout().writer(&stdout_buffer);
    const stdout = &stdout_writer.interface;

    // Evaluate a small Chebyshev series just to prove the library is wired up.
    // f(x) = -2 + 2x + 6x²   (coeffs 1·T₀ + 2·T₁ + 3·T₂)
    const coeffs = [_]f64{ 1.0, 2.0, 3.0 };
    const r = openeph.cheby.evaluateWithDerivative(&coeffs, 0.5);
    try stdout.print("openeph: f(0.5) = {d}, f'(0.5) = {d}\n", .{ r.value, r.derivative });
    try stdout.flush();
}
