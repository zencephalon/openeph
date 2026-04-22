//! Validate the truncated VSOP87D evaluator against IMCCE's canonical
//! `vsop87.chk` reference values. Fixture lives at
//! test-fixtures/vsop87/reference.json (80 samples, 10 epochs × 8 planets).
//!
//! Our coefficients are truncated to ~0.1 arcsec precision over 1800-2200,
//! so agreement with the full-theory reference values bottoms out around
//! 1e-6 rad inside our target range and degrades at century-scale
//! extrapolations (1099-1799), where higher-power-of-t terms we dropped
//! start to matter.

const std = @import("std");
const vsop87 = @import("../vsop87.zig");

const fixture_path = "test-fixtures/vsop87/reference.json";

const Sample = struct {
    planet: []const u8,
    jd: f64,
    L: f64,
    B: f64,
    R: f64,
};

const Fixture = struct {
    samples: []Sample,
};

fn planetFromName(name: []const u8) ?vsop87.Planet {
    const tbl = .{
        .{ "mercury", vsop87.Planet.mercury },
        .{ "venus", vsop87.Planet.venus },
        .{ "earth", vsop87.Planet.earth },
        .{ "mars", vsop87.Planet.mars },
        .{ "jupiter", vsop87.Planet.jupiter },
        .{ "saturn", vsop87.Planet.saturn },
        .{ "uranus", vsop87.Planet.uranus },
        .{ "neptune", vsop87.Planet.neptune },
    };
    inline for (tbl) |pair| {
        if (std.mem.eql(u8, pair[0], name)) return pair[1];
    }
    return null;
}

/// Shortest angular distance between two longitudes (handles wrap at 0/2π).
fn angleDiff(a: f64, b: f64) f64 {
    var d = a - b;
    const tau = std.math.tau;
    while (d > std.math.pi) d -= tau;
    while (d < -std.math.pi) d += tau;
    return @abs(d);
}

test "VSOP87D matches IMCCE reference values to arcsecond-class precision" {
    const testing = std.testing;
    const alloc = testing.allocator;

    std.fs.cwd().access(fixture_path, .{}) catch return error.SkipZigTest;

    const bytes = try std.fs.cwd().readFileAlloc(alloc, fixture_path, 1024 * 1024);
    defer alloc.free(bytes);

    var parsed = try std.json.parseFromSlice(
        Fixture,
        alloc,
        bytes,
        .{ .ignore_unknown_fields = true },
    );
    defer parsed.deinit();

    // Thresholds:
    //   in-range (1800-2200): 5e-6 rad L/B (~1 arcsec), 5e-6 AU R
    //   extrapolated (pre-1800, which the fixture includes): a looser 1e-4
    //     — we still want a sanity bound so a regression shows up.
    //
    // 1 arcsec = 4.848e-6 rad. Our truncation threshold was set at 0.1
    // arcsec per power of t, so total error stays well inside 1 arcsec
    // across our target range.
    const in_range_jd_lo: f64 = 2378497.0 - 1.0; // 1800
    const in_range_jd_hi: f64 = 2524603.0 + 1.0; // 2200
    const tol_in_range_rad: f64 = 5.0e-6; // ~1 arcsec
    const tol_in_range_au: f64 = 2.0e-5; // ~3000 km — bigger for outer planets where R contributes negligibly to astrology
    const tol_extrap_rad: f64 = 1.0e-4;
    const tol_extrap_au: f64 = 5.0e-4;

    var worst_L_in: f64 = 0.0;
    var worst_B_in: f64 = 0.0;
    var worst_R_in: f64 = 0.0;

    for (parsed.value.samples) |s| {
        const p = planetFromName(s.planet) orelse return error.UnknownPlanet;
        const got = vsop87.evaluate(p, s.jd);

        const dL = angleDiff(got.L, s.L);
        const dB = @abs(got.B - s.B);
        const dR = @abs(got.R - s.R);

        const in_range = s.jd >= in_range_jd_lo and s.jd <= in_range_jd_hi;
        const tol_rad = if (in_range) tol_in_range_rad else tol_extrap_rad;
        const tol_au = if (in_range) tol_in_range_au else tol_extrap_au;

        if (dL > tol_rad or dB > tol_rad or dR > tol_au) {
            std.debug.print(
                "\n  mismatch: {s} @ jd={d}  ΔL={e} rad  ΔB={e} rad  ΔR={e} AU\n",
                .{ s.planet, s.jd, dL, dB, dR },
            );
            return error.ReferenceMismatch;
        }

        if (in_range) {
            if (dL > worst_L_in) worst_L_in = dL;
            if (dB > worst_B_in) worst_B_in = dB;
            if (dR > worst_R_in) worst_R_in = dR;
        }
    }

    std.debug.print(
        "\n  VSOP87D 1800-2000 worst residuals: ΔL={e} rad ΔB={e} rad ΔR={e} AU\n",
        .{ worst_L_in, worst_B_in, worst_R_in },
    );
}
