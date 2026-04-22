//! Pluto heliocentric ecliptic-of-date position — Standish 1990.
//!
//! 43-term analytical series in Jupiter-Saturn-Pluto mean-argument
//! combinations. Valid roughly 1885-2099 (the range over which the
//! series was fit to numerical integration); accuracy ~0.1″ inside that
//! band, degrading smoothly outside.
//!
//! Reference: Meeus, *Astronomical Algorithms* 2nd ed., Chapter 37.
//! Standish 1990 (JPL internal memo).

const std = @import("std");

pub const Heliocentric = struct {
    /// Heliocentric ecliptic longitude, radians, equinox of date, [0, 2π).
    L: f64,
    /// Heliocentric ecliptic latitude, radians.
    B: f64,
    /// Heliocentric distance, AU.
    R: f64,
};

const deg_to_rad: f64 = std.math.pi / 180.0;

/// Heliocentric (L, B, R) of Pluto at JD TDB, ecliptic & equinox of date.
/// The Standish formula was fit over 1885-2099 — stay inside for 0.1″
/// accuracy. Outside this band accuracy degrades but the function is
/// still finite.
pub fn position(jd_tdb: f64) Heliocentric {
    const T = (jd_tdb - 2451545.0) / 36525.0;

    // Mean arguments of Jupiter, Saturn, Pluto (deg → rad).
    const J = (34.35 + 3034.9057 * T) * deg_to_rad;
    const S = (50.08 + 1222.1138 * T) * deg_to_rad;
    const P = (238.96 + 144.9600 * T) * deg_to_rad;

    var dL: f64 = 0.0; // arcseconds (sin), multiplied by 1e-6
    var dL_c: f64 = 0.0; // arcseconds (cos), multiplied by 1e-6
    var dB: f64 = 0.0;
    var dB_c: f64 = 0.0;
    var dR: f64 = 0.0; // 10^-7 AU (sin)
    var dR_c: f64 = 0.0;

    for (terms) |t| {
        const arg = @as(f64, @floatFromInt(t.jmul)) * J +
            @as(f64, @floatFromInt(t.smul)) * S +
            @as(f64, @floatFromInt(t.pmul)) * P;
        const s = @sin(arg);
        const c = @cos(arg);
        dL += @as(f64, @floatFromInt(t.l_a)) * s;
        dL_c += @as(f64, @floatFromInt(t.l_b)) * c;
        dB += @as(f64, @floatFromInt(t.b_a)) * s;
        dB_c += @as(f64, @floatFromInt(t.b_b)) * c;
        dR += @as(f64, @floatFromInt(t.r_a)) * s;
        dR_c += @as(f64, @floatFromInt(t.r_b)) * c;
    }

    // Combine sin/cos into a single total per coordinate, applying the
    // table's unit scales: L/B coefficients are stored in 10⁻⁶ degrees,
    // R in 10⁻⁷ AU.
    const lambda_deg = 238.958116 + 144.96 * T + (dL + dL_c) * 1e-6;
    const beta_deg = -3.908239 + (dB + dB_c) * 1e-6;
    const r_units = 40.7241346 + (dR + dR_c) * 1e-7;

    var lambda_rad = @mod(lambda_deg * deg_to_rad, std.math.tau);
    if (lambda_rad < 0.0) lambda_rad += std.math.tau;

    return .{
        .L = lambda_rad,
        .B = beta_deg * deg_to_rad,
        .R = r_units,
    };
}

// ============================================================================
// Meeus Table 37.A — Standish 1990 Pluto periodic terms.
// Coefficients: L and B in 10⁻⁶ arcsec, R in 10⁻⁷ AU.
// ============================================================================

const Term = struct {
    jmul: i8,
    smul: i8,
    pmul: i8,
    l_a: i64, // coefficient on sin(arg) for longitude, 1e-6 arcsec
    l_b: i64, // coefficient on cos(arg) for longitude, 1e-6 arcsec
    b_a: i64,
    b_b: i64,
    r_a: i64, // 10^-7 AU
    r_b: i64,
};

const terms = [_]Term{
    .{ .jmul = 0, .smul = 0, .pmul = 1, .l_a = -19799805, .l_b = 19850055, .b_a = -5452852, .b_b = -14974862, .r_a = 66865439, .r_b = 68951812 },
    .{ .jmul = 0, .smul = 0, .pmul = 2, .l_a = 897144, .l_b = -4954829, .b_a = 3527812, .b_b = 1672790, .r_a = -11827535, .r_b = -332538 },
    .{ .jmul = 0, .smul = 0, .pmul = 3, .l_a = 611149, .l_b = 1211027, .b_a = -1050748, .b_b = 327647, .r_a = 1593179, .r_b = -1438890 },
    .{ .jmul = 0, .smul = 0, .pmul = 4, .l_a = -341243, .l_b = -189585, .b_a = 178690, .b_b = -292153, .r_a = -18444, .r_b = 483220 },
    .{ .jmul = 0, .smul = 0, .pmul = 5, .l_a = 129287, .l_b = -34992, .b_a = 18650, .b_b = 100340, .r_a = -65977, .r_b = -85431 },
    .{ .jmul = 0, .smul = 0, .pmul = 6, .l_a = -38164, .l_b = 30893, .b_a = -30697, .b_b = -25823, .r_a = 31174, .r_b = -6032 },
    .{ .jmul = 0, .smul = 1, .pmul = -1, .l_a = 20442, .l_b = -9987, .b_a = 4878, .b_b = 11248, .r_a = -5794, .r_b = 22161 },
    .{ .jmul = 0, .smul = 1, .pmul = 0, .l_a = -4063, .l_b = -5071, .b_a = 226, .b_b = -64, .r_a = 4601, .r_b = 4032 },
    .{ .jmul = 0, .smul = 1, .pmul = 1, .l_a = -6016, .l_b = -3336, .b_a = 2030, .b_b = -836, .r_a = -1729, .r_b = 234 },
    .{ .jmul = 0, .smul = 1, .pmul = 2, .l_a = -3956, .l_b = 3039, .b_a = 69, .b_b = -604, .r_a = -415, .r_b = 702 },
    .{ .jmul = 0, .smul = 1, .pmul = 3, .l_a = -667, .l_b = 3572, .b_a = -247, .b_b = -567, .r_a = 239, .r_b = 723 },
    .{ .jmul = 0, .smul = 2, .pmul = -2, .l_a = 1276, .l_b = 501, .b_a = -57, .b_b = 1, .r_a = 67, .r_b = -67 },
    .{ .jmul = 0, .smul = 2, .pmul = -1, .l_a = 1152, .l_b = -917, .b_a = -122, .b_b = 175, .r_a = 1034, .r_b = -451 },
    .{ .jmul = 0, .smul = 2, .pmul = 0, .l_a = 630, .l_b = -1277, .b_a = -49, .b_b = -164, .r_a = -129, .r_b = 504 },
    .{ .jmul = 1, .smul = -1, .pmul = 0, .l_a = 2571, .l_b = -459, .b_a = -197, .b_b = 199, .r_a = 480, .r_b = -231 },
    .{ .jmul = 1, .smul = -1, .pmul = 1, .l_a = 899, .l_b = -1449, .b_a = -25, .b_b = 217, .r_a = 2, .r_b = -441 },
    .{ .jmul = 1, .smul = 0, .pmul = -3, .l_a = -1016, .l_b = 1043, .b_a = 589, .b_b = -248, .r_a = -3359, .r_b = 265 },
    .{ .jmul = 1, .smul = 0, .pmul = -2, .l_a = -2343, .l_b = -1012, .b_a = -269, .b_b = 711, .r_a = 7856, .r_b = -7832 },
    .{ .jmul = 1, .smul = 0, .pmul = -1, .l_a = 7042, .l_b = 788, .b_a = 185, .b_b = 193, .r_a = 36, .r_b = 45763 },
    .{ .jmul = 1, .smul = 0, .pmul = 0, .l_a = 1199, .l_b = -338, .b_a = 315, .b_b = 807, .r_a = 8663, .r_b = 8547 },
    .{ .jmul = 1, .smul = 0, .pmul = 1, .l_a = 418, .l_b = -67, .b_a = -130, .b_b = -43, .r_a = -809, .r_b = -769 },
    .{ .jmul = 1, .smul = 0, .pmul = 2, .l_a = 120, .l_b = -274, .b_a = 5, .b_b = 3, .r_a = 263, .r_b = -144 },
    .{ .jmul = 1, .smul = 0, .pmul = 3, .l_a = -60, .l_b = -159, .b_a = 2, .b_b = 17, .r_a = -126, .r_b = 32 },
    .{ .jmul = 1, .smul = 0, .pmul = 4, .l_a = -82, .l_b = -29, .b_a = 2, .b_b = 5, .r_a = -35, .r_b = -16 },
    .{ .jmul = 1, .smul = 1, .pmul = -3, .l_a = -36, .l_b = -29, .b_a = 2, .b_b = 3, .r_a = -19, .r_b = -4 },
    .{ .jmul = 1, .smul = 1, .pmul = -2, .l_a = -40, .l_b = 7, .b_a = 3, .b_b = 1, .r_a = -15, .r_b = 8 },
    .{ .jmul = 1, .smul = 1, .pmul = -1, .l_a = -14, .l_b = 22, .b_a = 2, .b_b = -1, .r_a = -4, .r_b = 12 },
    .{ .jmul = 1, .smul = 1, .pmul = 0, .l_a = 4, .l_b = 13, .b_a = 1, .b_b = -1, .r_a = 5, .r_b = 6 },
    .{ .jmul = 1, .smul = 1, .pmul = 1, .l_a = 5, .l_b = 2, .b_a = 0, .b_b = -1, .r_a = 3, .r_b = 1 },
    .{ .jmul = 1, .smul = 1, .pmul = 3, .l_a = -1, .l_b = 0, .b_a = 0, .b_b = 0, .r_a = 6, .r_b = -2 },
    .{ .jmul = 2, .smul = 0, .pmul = -6, .l_a = 2, .l_b = 0, .b_a = 0, .b_b = -2, .r_a = 2, .r_b = 2 },
    .{ .jmul = 2, .smul = 0, .pmul = -5, .l_a = -4, .l_b = 5, .b_a = 2, .b_b = 2, .r_a = -2, .r_b = -2 },
    .{ .jmul = 2, .smul = 0, .pmul = -4, .l_a = 4, .l_b = -7, .b_a = -7, .b_b = 0, .r_a = 14, .r_b = 13 },
    .{ .jmul = 2, .smul = 0, .pmul = -3, .l_a = 14, .l_b = 24, .b_a = 10, .b_b = -8, .r_a = -63, .r_b = 13 },
    .{ .jmul = 2, .smul = 0, .pmul = -2, .l_a = -49, .l_b = -34, .b_a = -3, .b_b = 20, .r_a = 136, .r_b = -236 },
    .{ .jmul = 2, .smul = 0, .pmul = -1, .l_a = 163, .l_b = -48, .b_a = 6, .b_b = 5, .r_a = 273, .r_b = 1065 },
    .{ .jmul = 2, .smul = 0, .pmul = 0, .l_a = 9, .l_b = -24, .b_a = 14, .b_b = 17, .r_a = 251, .r_b = 149 },
    .{ .jmul = 2, .smul = 0, .pmul = 1, .l_a = -4, .l_b = 1, .b_a = -2, .b_b = 0, .r_a = -25, .r_b = -9 },
    .{ .jmul = 2, .smul = 0, .pmul = 2, .l_a = -3, .l_b = 1, .b_a = 0, .b_b = 0, .r_a = 9, .r_b = -2 },
    .{ .jmul = 2, .smul = 0, .pmul = 3, .l_a = 1, .l_b = 3, .b_a = 0, .b_b = 0, .r_a = -8, .r_b = 7 },
    .{ .jmul = 3, .smul = 0, .pmul = -2, .l_a = -3, .l_b = -1, .b_a = 0, .b_b = 1, .r_a = 2, .r_b = -10 },
    .{ .jmul = 3, .smul = 0, .pmul = -1, .l_a = 5, .l_b = -3, .b_a = 0, .b_b = 0, .r_a = 19, .r_b = 35 },
    .{ .jmul = 3, .smul = 0, .pmul = 0, .l_a = 0, .l_b = 0, .b_a = 1, .b_b = 0, .r_a = 10, .r_b = 3 },
};

// ============================================================================
// Tests
// ============================================================================

const testing = std.testing;

test "Pluto at Meeus example date matches book value" {
    // Meeus Chapter 37, Example 37.a: 1992 Oct 13.0 TD = JD 2448908.5.
    // Published: l = 232.74071° (helio), b = 14.58782°, r = 29.711111 AU.
    //
    // Meeus prints these as heliocentric ecliptic of date (mean equinox).
    const p = position(2448908.5);
    const lambda_deg = p.L * 180.0 / std.math.pi;
    const beta_deg = p.B * 180.0 / std.math.pi;
    try testing.expectApproxEqAbs(@as(f64, 232.74071), lambda_deg, 0.001);
    try testing.expectApproxEqAbs(@as(f64, 14.58782), beta_deg, 0.001);
    try testing.expectApproxEqAbs(@as(f64, 29.711111), p.R, 0.001);
}
