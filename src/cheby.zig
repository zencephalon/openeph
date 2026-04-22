//! Chebyshev polynomial series evaluation.
//!
//! JPL DE ephemeris files encode planetary positions as truncated Chebyshev
//! series in a normalized time variable tau ∈ [-1, 1]. Evaluating those
//! series — and their derivatives, for velocities — is the innermost loop of
//! the DE reader, so it lives in its own module with exhaustive tests.

const std = @import("std");

/// Evaluate a Chebyshev series   f(x) = Σ cₖ Tₖ(x)   at x ∈ [-1, 1]
/// using Clenshaw's recurrence. Numerically stable and faster than
/// computing Tₖ(x) explicitly.
pub fn evaluate(coeffs: []const f64, x: f64) f64 {
    if (coeffs.len == 0) return 0.0;
    if (coeffs.len == 1) return coeffs[0];

    var b_kp1: f64 = 0.0;
    var b_kp2: f64 = 0.0;
    var k: usize = coeffs.len - 1;
    while (k >= 1) : (k -= 1) {
        const b_k = 2.0 * x * b_kp1 - b_kp2 + coeffs[k];
        b_kp2 = b_kp1;
        b_kp1 = b_k;
    }
    return coeffs[0] + x * b_kp1 - b_kp2;
}

pub const ValueAndDerivative = struct {
    value: f64,
    /// d f / d x, NOT d f / d t. Caller scales by dτ/dt = 2/(t₁ − t₀)
    /// for JPL DE velocities.
    derivative: f64,
};

/// Evaluate f(x) and f'(x) simultaneously. Uses the explicit Tₖ / Tₖ'
/// recurrences rather than Clenshaw — slightly less efficient but mirrors
/// the standard JPL reference implementation and keeps the derivative
/// handling self-evident.
///
/// Recurrences:
///   T₀(x) = 1,         T₁(x) = x,        Tₖ(x)  = 2x·Tₖ₋₁  − Tₖ₋₂
///   T₀'(x) = 0,        T₁'(x) = 1,       Tₖ'(x) = 2·Tₖ₋₁ + 2x·Tₖ₋₁' − Tₖ₋₂'
pub fn evaluateWithDerivative(coeffs: []const f64, x: f64) ValueAndDerivative {
    if (coeffs.len == 0) return .{ .value = 0.0, .derivative = 0.0 };
    if (coeffs.len == 1) return .{ .value = coeffs[0], .derivative = 0.0 };

    var t_km2: f64 = 1.0; // T₀
    var t_km1: f64 = x; // T₁
    var dt_km2: f64 = 0.0; // T₀'
    var dt_km1: f64 = 1.0; // T₁'

    var value: f64 = coeffs[0] * t_km2 + coeffs[1] * t_km1;
    var deriv: f64 = coeffs[1] * dt_km1;

    var k: usize = 2;
    while (k < coeffs.len) : (k += 1) {
        const t_k = 2.0 * x * t_km1 - t_km2;
        const dt_k = 2.0 * t_km1 + 2.0 * x * dt_km1 - dt_km2;
        value += coeffs[k] * t_k;
        deriv += coeffs[k] * dt_k;
        t_km2 = t_km1;
        t_km1 = t_k;
        dt_km2 = dt_km1;
        dt_km1 = dt_k;
    }
    return .{ .value = value, .derivative = deriv };
}

// ============================================================================
// Tests
// ============================================================================

const expectApproxEqAbs = std.testing.expectApproxEqAbs;
const tol: f64 = 1e-14;

test "evaluate: empty series is zero" {
    try expectApproxEqAbs(@as(f64, 0.0), evaluate(&.{}, 0.5), tol);
}

test "evaluate: constant series T₀ = 1" {
    try expectApproxEqAbs(@as(f64, 3.25), evaluate(&.{3.25}, -0.7), tol);
    try expectApproxEqAbs(@as(f64, 3.25), evaluate(&.{3.25}, 1.0), tol);
}

test "evaluate: T₁(x) = x" {
    const c = [_]f64{ 0.0, 1.0 };
    try expectApproxEqAbs(@as(f64, 0.5), evaluate(&c, 0.5), tol);
    try expectApproxEqAbs(@as(f64, -0.7), evaluate(&c, -0.7), tol);
    try expectApproxEqAbs(@as(f64, 1.0), evaluate(&c, 1.0), tol);
    try expectApproxEqAbs(@as(f64, -1.0), evaluate(&c, -1.0), tol);
}

test "evaluate: T₂(x) = 2x² − 1" {
    const c = [_]f64{ 0.0, 0.0, 1.0 };
    try expectApproxEqAbs(@as(f64, -1.0), evaluate(&c, 0.0), tol);
    try expectApproxEqAbs(@as(f64, -0.5), evaluate(&c, 0.5), tol);
    try expectApproxEqAbs(@as(f64, 1.0), evaluate(&c, 1.0), tol);
    try expectApproxEqAbs(@as(f64, 1.0), evaluate(&c, -1.0), tol);
}

test "evaluate: T₃(x) = 4x³ − 3x" {
    const c = [_]f64{ 0.0, 0.0, 0.0, 1.0 };
    try expectApproxEqAbs(@as(f64, 0.0), evaluate(&c, 0.0), tol);
    try expectApproxEqAbs(@as(f64, -1.0), evaluate(&c, 0.5), tol); // 0.5 − 1.5
    try expectApproxEqAbs(@as(f64, 1.0), evaluate(&c, 1.0), tol);
    try expectApproxEqAbs(@as(f64, -1.0), evaluate(&c, -1.0), tol);
}

test "evaluate: T_n(1) = 1 and T_n(-1) = (-1)^n for high n" {
    // Single-term series c = [0,0,...,0,1] picks out T_n.
    var coeffs = [_]f64{0.0} ** 16;
    var n: usize = 0;
    while (n < coeffs.len) : (n += 1) {
        coeffs[n] = 1.0;
        try expectApproxEqAbs(@as(f64, 1.0), evaluate(&coeffs, 1.0), tol);
        const expected: f64 = if (n % 2 == 0) 1.0 else -1.0;
        try expectApproxEqAbs(expected, evaluate(&coeffs, -1.0), tol);
        coeffs[n] = 0.0;
    }
}

test "evaluate: hand-computed series f(x) = -2 + 2x + 6x²" {
    // c = [1, 2, 3]  →  1·T₀ + 2·T₁ + 3·T₂ = 1 + 2x + 3(2x²−1) = −2 + 2x + 6x²
    const c = [_]f64{ 1.0, 2.0, 3.0 };
    try expectApproxEqAbs(@as(f64, -2.0), evaluate(&c, 0.0), tol);
    try expectApproxEqAbs(@as(f64, 0.5), evaluate(&c, 0.5), tol); // −2 + 1 + 1.5
    try expectApproxEqAbs(@as(f64, 6.0), evaluate(&c, 1.0), tol); // −2 + 2 + 6
    try expectApproxEqAbs(@as(f64, 2.0), evaluate(&c, -1.0), tol); // −2 − 2 + 6
}

test "evaluateWithDerivative: empty and single-coefficient cases" {
    {
        const r = evaluateWithDerivative(&.{}, 0.3);
        try expectApproxEqAbs(@as(f64, 0.0), r.value, tol);
        try expectApproxEqAbs(@as(f64, 0.0), r.derivative, tol);
    }
    {
        const r = evaluateWithDerivative(&.{7.5}, 0.3);
        try expectApproxEqAbs(@as(f64, 7.5), r.value, tol);
        try expectApproxEqAbs(@as(f64, 0.0), r.derivative, tol);
    }
}

test "evaluateWithDerivative: T₁ derivative is 1 everywhere" {
    const c = [_]f64{ 0.0, 1.0 };
    const r = evaluateWithDerivative(&c, 0.3);
    try expectApproxEqAbs(@as(f64, 0.3), r.value, tol);
    try expectApproxEqAbs(@as(f64, 1.0), r.derivative, tol);
}

test "evaluateWithDerivative: T₂ derivative is 4x" {
    const c = [_]f64{ 0.0, 0.0, 1.0 };
    const r = evaluateWithDerivative(&c, 0.5);
    try expectApproxEqAbs(@as(f64, -0.5), r.value, tol); // 2·0.25 − 1
    try expectApproxEqAbs(@as(f64, 2.0), r.derivative, tol); // 4·0.5
}

test "evaluateWithDerivative: T₃ derivative is 12x² − 3" {
    const c = [_]f64{ 0.0, 0.0, 0.0, 1.0 };
    const r = evaluateWithDerivative(&c, 0.5);
    try expectApproxEqAbs(@as(f64, -1.0), r.value, tol);
    try expectApproxEqAbs(@as(f64, 0.0), r.derivative, tol); // 12·0.25 − 3
}

test "evaluateWithDerivative: hand-computed f(x) = -2 + 2x + 6x², f'(x) = 2 + 12x" {
    const c = [_]f64{ 1.0, 2.0, 3.0 };
    {
        const r = evaluateWithDerivative(&c, 0.0);
        try expectApproxEqAbs(@as(f64, -2.0), r.value, tol);
        try expectApproxEqAbs(@as(f64, 2.0), r.derivative, tol);
    }
    {
        const r = evaluateWithDerivative(&c, 0.5);
        try expectApproxEqAbs(@as(f64, 0.5), r.value, tol);
        try expectApproxEqAbs(@as(f64, 8.0), r.derivative, tol);
    }
    {
        const r = evaluateWithDerivative(&c, -1.0);
        try expectApproxEqAbs(@as(f64, 2.0), r.value, tol);
        try expectApproxEqAbs(@as(f64, -10.0), r.derivative, tol);
    }
}

test "evaluate and evaluateWithDerivative.value agree on a random series" {
    // Fixed-seed property check — evaluate via Clenshaw and the direct
    // recurrence must produce the same value to within round-off.
    var prng = std.Random.DefaultPrng.init(0xC0FFEE);
    const rand = prng.random();
    var coeffs: [12]f64 = undefined;
    for (&coeffs) |*c| c.* = rand.floatNorm(f64);

    var i: usize = 0;
    while (i < 100) : (i += 1) {
        const x = rand.float(f64) * 2.0 - 1.0;
        const v1 = evaluate(&coeffs, x);
        const v2 = evaluateWithDerivative(&coeffs, x).value;
        try expectApproxEqAbs(v1, v2, 1e-12);
    }
}
