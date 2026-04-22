//! DE file reader: open a traditional DE binary, resolve a JD to the right
//! record + subinterval, evaluate Chebyshev coefficients for a body, and
//! return its ICRF state.
//!
//! Units: positions in km, velocities in km/day. Time is Julian Date TDB.
//!
//! Centers:
//!   • Bodies 0..8 and 10 (Mercury..Pluto, Sun) are returned barycentric (SSB).
//!   • Body 9 (Moon) is returned geocentric (Earth-centered — i.e. Moon − Earth),
//!     because that's what the DE file stores. Callers wanting SSB Moon compute
//!     it from EMB + Moon_geo (see stateBarycentric).

const std = @import("std");
const cheby = @import("../cheby.zig");
const format = @import("format.zig");
const header_parser = @import("header.zig");

pub const OpenError = error{
    HeaderTooShort,
    InvalidMagic,
    BadRecordDays,
    BadDateRange,
} || std.fs.File.OpenError || std.fs.File.ReadError || std.mem.Allocator.Error;

pub const StateError = error{
    JdOutOfRange,
    BodyNotPresent,
    BodyHasNoPosition,
} || std.fs.File.ReadError || std.fs.File.SeekError;

/// Cartesian state of a body.
pub const State = struct {
    /// Position components in kilometers.
    position: [3]f64,
    /// Velocity components in km/day.
    velocity: [3]f64,
};

// We rely on host byte order matching the file (little-endian JPL "Linux"
// distribution). All modern targets we care about are little-endian.
comptime {
    const native = @import("builtin").cpu.arch.endian();
    if (native != .little) @compileError("openeph's DE reader currently requires a little-endian host");
}

pub const File = struct {
    allocator: std.mem.Allocator,
    header: format.Header,
    file: std.fs.File,
    /// Reusable record buffer, laid out as a direct array of f64s.
    /// `record_bytes == record_buffer.len * 8`.
    record_buffer: []f64,
    /// Index of the record currently in record_buffer, or null if nothing
    /// valid is cached. Records are 0-indexed against the data region —
    /// data record 0 corresponds to the third physical record in the file
    /// (after the header record and the CVAL record).
    cached_record: ?u64 = null,

    pub fn open(allocator: std.mem.Allocator, path: []const u8) OpenError!File {
        const file = try std.fs.cwd().openFile(path, .{});
        errdefer file.close();

        // Read a fixed-size prefix big enough to parse the header metadata.
        var prefix: [format.min_header_prefix_bytes]u8 = undefined;
        const n = try file.readAll(&prefix);
        if (n < format.min_header_prefix_bytes) return error.HeaderTooShort;

        const h = try header_parser.parse(&prefix);

        const buf = try allocator.alloc(f64, h.ncoeff());
        errdefer allocator.free(buf);

        return .{
            .allocator = allocator,
            .header = h,
            .file = file,
            .record_buffer = buf,
        };
    }

    pub fn close(self: *File) void {
        self.allocator.free(self.record_buffer);
        self.file.close();
        self.* = undefined;
    }

    /// Raw body state in the frame the DE file stores it in.
    /// Bodies 0..8, 10: SSB-centered. Body 9 (Moon): Earth-centered.
    pub fn rawState(self: *File, body: format.Body, jd_tdb: f64) StateError!State {
        const bi = body.iptIndex();
        if (bi >= format.n_bodies_with_positions) return error.BodyHasNoPosition;
        const ipt = self.header.ipt[bi];
        if (!ipt.isPresent()) return error.BodyNotPresent;

        if (jd_tdb < self.header.start_jd or jd_tdb > self.header.end_jd)
            return error.JdOutOfRange;

        // --- Locate record ---------------------------------------------------
        const n_records = self.header.nRecords();
        const record_days = self.header.record_days;
        var rec_idx: u64 = @intFromFloat(@floor((jd_tdb - self.header.start_jd) / record_days));
        if (rec_idx >= n_records) rec_idx = n_records - 1; // clamp upper bound

        try self.loadRecord(rec_idx);

        // --- Decode record header (first two f64s: start/end JD) -------------
        const rec_f64 = self.record_buffer;
        const record_start_jd = rec_f64[0];

        // --- Pick subinterval -----------------------------------------------
        const n_sub: f64 = @floatFromInt(ipt.n_subintervals);
        const sub_days = record_days / n_sub;
        var sub_idx: u32 = @intFromFloat(@floor((jd_tdb - record_start_jd) / sub_days));
        if (sub_idx >= ipt.n_subintervals) sub_idx = ipt.n_subintervals - 1;

        const sub_start_jd = record_start_jd + @as(f64, @floatFromInt(sub_idx)) * sub_days;

        // Normalize time to τ ∈ [-1, 1] over the subinterval.
        const tau = 2.0 * (jd_tdb - sub_start_jd) / sub_days - 1.0;
        const dtau_dt = 2.0 / sub_days; // dτ/dt; t in days — so velocity is km/day

        // --- Coefficient layout ---------------------------------------------
        // Each subinterval: 3 components × n_coeffs coefficients, packed
        // [x_0..x_{N-1}, y_0..y_{N-1}, z_0..z_{N-1}], then next subinterval.
        //
        // IPT offsets are 1-indexed against f64 words from the record start.
        const nc: usize = ipt.n_coeffs;
        const sub_stride: usize = nc * 3;
        const sub_base: usize = (ipt.offset_words - 1) + sub_idx * sub_stride;

        var state: State = undefined;
        inline for (0..3) |c| {
            const coeff_start = sub_base + c * nc;
            const coeffs = rec_f64[coeff_start .. coeff_start + nc];
            const r = cheby.evaluateWithDerivative(coeffs, tau);
            state.position[c] = r.value;
            state.velocity[c] = r.derivative * dtau_dt;
        }
        return state;
    }

    /// SSB-centered state for any body that has a stored position. For Moon,
    /// this synthesizes Moon_SSB = EMB_SSB + Moon_geo × EMRAT/(EMRAT+1).
    pub fn stateBarycentric(self: *File, body: format.Body, jd_tdb: f64) StateError!State {
        if (body == .moon_geocentric) {
            const emb = try self.rawState(.emb, jd_tdb);
            const moon_geo = try self.rawState(.moon_geocentric, jd_tdb);
            // Moon_SSB = EMB + (M_earth / (M_earth + M_moon)) · Moon_geo
            //         = EMB + EMRAT/(EMRAT+1) · Moon_geo
            const f = self.header.emrat / (self.header.emrat + 1.0);
            var s: State = undefined;
            inline for (0..3) |c| {
                s.position[c] = emb.position[c] + f * moon_geo.position[c];
                s.velocity[c] = emb.velocity[c] + f * moon_geo.velocity[c];
            }
            return s;
        }
        return self.rawState(body, jd_tdb);
    }

    /// Geocentric state of a body. Earth SSB = EMB − Moon_geo/(EMRAT+1).
    pub fn stateGeocentric(self: *File, body: format.Body, jd_tdb: f64) StateError!State {
        if (body == .moon_geocentric) return self.rawState(.moon_geocentric, jd_tdb);

        const target = try self.stateBarycentric(body, jd_tdb);
        const earth = try self.earthBarycentric(jd_tdb);
        var s: State = undefined;
        inline for (0..3) |c| {
            s.position[c] = target.position[c] - earth.position[c];
            s.velocity[c] = target.velocity[c] - earth.velocity[c];
        }
        return s;
    }

    fn earthBarycentric(self: *File, jd_tdb: f64) StateError!State {
        const emb = try self.rawState(.emb, jd_tdb);
        const moon_geo = try self.rawState(.moon_geocentric, jd_tdb);
        // Earth_SSB = EMB − (M_moon / (M_earth + M_moon)) · Moon_geo
        //           = EMB − Moon_geo / (EMRAT + 1)
        const f = 1.0 / (self.header.emrat + 1.0);
        var s: State = undefined;
        inline for (0..3) |c| {
            s.position[c] = emb.position[c] - f * moon_geo.position[c];
            s.velocity[c] = emb.velocity[c] - f * moon_geo.velocity[c];
        }
        return s;
    }

    /// Seek to and read the data record at the given 0-indexed position.
    /// Data record 0 is the third physical record in the file (after header
    /// and CVAL). No-op if already cached.
    fn loadRecord(self: *File, rec_idx: u64) StateError!void {
        if (self.cached_record) |cached| if (cached == rec_idx) return;
        const rec_bytes = self.header.recordBytes();
        const offset: u64 = (rec_idx + 2) * rec_bytes;
        try self.file.seekTo(offset);
        _ = try self.file.readAll(std.mem.sliceAsBytes(self.record_buffer));
        self.cached_record = rec_idx;
    }
};

// ============================================================================
// Tests
// ============================================================================

const testing = std.testing;

/// Build a synthetic one-record DE file on disk with a single body (EMB)
/// whose Chebyshev coefficients we set by hand, then verify rawState()
/// recovers the expected polynomial values.
///
/// IPT-derived data extent is small (26 words for EMB only), but all DE
/// records are sized to fit the header metadata, which for our minimal
/// NCON=0 case is 2856 bytes = 357 f64 words. So every record is 2856 bytes.
fn writeSyntheticDE(path: []const u8) !void {
    const nc: usize = 4;
    const n_sub: usize = 2;
    const offset_words: usize = 3; // 1-indexed
    const record_bytes: usize = 2856; // ceil(min_header_prefix_bytes / 8) * 8

    var header_rec = [_]u8{0} ** record_bytes;
    // Title starts with "JPL".
    const title = "JPL Synthetic DE";
    @memcpy(header_rec[0..title.len], title);

    writeF64Bytes(&header_rec, format.offset_ss + 0, 2451544.5);
    writeF64Bytes(&header_rec, format.offset_ss + 8, 2451576.5);
    writeF64Bytes(&header_rec, format.offset_ss + 16, 32.0);
    writeU32Bytes(&header_rec, format.offset_ncon, 0);
    writeF64Bytes(&header_rec, format.offset_au, 149597870.7);
    writeF64Bytes(&header_rec, format.offset_emrat, 81.30056789);
    // All IPT rows zeroed; we set EMB (row 2) only.
    const emb_base = format.offset_ipt + 2 * 12;
    writeU32Bytes(&header_rec, emb_base + 0, @intCast(offset_words));
    writeU32Bytes(&header_rec, emb_base + 4, @intCast(nc));
    writeU32Bytes(&header_rec, emb_base + 8, @intCast(n_sub));
    writeU32Bytes(&header_rec, format.offset_denum, 440);

    // CVAL record — all zero is fine.
    var cval_rec = [_]u8{0} ** record_bytes;

    // Data record: [start_jd, end_jd, then 2 subs × 3 comps × 4 coeffs = 24 doubles]
    // plus padding out to record_bytes.
    var data_rec = [_]u8{0} ** record_bytes;
    writeF64Bytes(&data_rec, 0, 2451544.5);
    writeF64Bytes(&data_rec, 8, 2451576.5);

    // Subinterval 0: x = 100 + 50 T₁(τ), y = 200 − 30 T₂(τ), z = 0
    // Subinterval 1: x = 400 + 10 T₁ + 5 T₂, y = 0, z = 700 − 20 T₃
    const subs: [2][3][4]f64 = .{
        .{
            .{ 100.0, 50.0, 0.0, 0.0 }, // x
            .{ 200.0, 0.0, -30.0, 0.0 }, // y
            .{ 0.0, 0.0, 0.0, 0.0 }, // z
        },
        .{
            .{ 400.0, 10.0, 5.0, 0.0 }, // x
            .{ 0.0, 0.0, 0.0, 0.0 }, // y
            .{ 700.0, 0.0, 0.0, -20.0 }, // z
        },
    };

    var woff: usize = (offset_words - 1) * 8; // byte offset of EMB data
    for (subs) |sub| {
        for (sub) |comp| {
            for (comp) |c| {
                writeF64Bytes(&data_rec, woff, c);
                woff += 8;
            }
        }
    }

    var f = try std.fs.cwd().createFile(path, .{ .truncate = true });
    defer f.close();
    try f.writeAll(&header_rec);
    try f.writeAll(&cval_rec);
    try f.writeAll(&data_rec);
}

fn writeF64Bytes(buf: []u8, off: usize, v: f64) void {
    const bits: u64 = @bitCast(v);
    std.mem.writeInt(u64, buf[off..][0..8], bits, .little);
}
fn writeU32Bytes(buf: []u8, off: usize, v: u32) void {
    std.mem.writeInt(u32, buf[off..][0..4], v, .little);
}

test "synthetic DE: EMB x/y/z match hand-computed Chebyshev values" {
    const tmp_path = "zig-out/synth.de";
    try std.fs.cwd().makePath("zig-out");
    try writeSyntheticDE(tmp_path);
    defer std.fs.cwd().deleteFile(tmp_path) catch {};

    var file = try File.open(testing.allocator, tmp_path);
    defer file.close();

    // With NCON=0, ncoeff is driven by header-metadata fit (357 words).
    try testing.expectEqual(@as(u32, 357), file.header.ncoeff());
    try testing.expectEqual(@as(u64, 1), file.header.nRecords());

    // --- Subinterval 0: spans JD [2451544.5, 2451560.5], 16 days ------------
    //   x = 100 + 50 T₁(τ) = 100 + 50τ, y = 200 − 30 T₂(τ) = 200 − 30(2τ²−1)
    //
    // At τ = 0 (midpoint, JD = 2451552.5):
    //   x = 100, y = 200 + 30 = 230, z = 0
    {
        const s = try file.rawState(.emb, 2451552.5);
        try testing.expectApproxEqAbs(@as(f64, 100.0), s.position[0], 1e-12);
        try testing.expectApproxEqAbs(@as(f64, 230.0), s.position[1], 1e-12);
        try testing.expectApproxEqAbs(@as(f64, 0.0), s.position[2], 1e-12);
        // vx = 50 · (dτ/dt) = 50 · 2/16 = 6.25 km/day
        try testing.expectApproxEqAbs(@as(f64, 6.25), s.velocity[0], 1e-12);
        // vy = −30 · 4τ · (dτ/dt) = 0 at τ=0
        try testing.expectApproxEqAbs(@as(f64, 0.0), s.velocity[1], 1e-12);
    }

    // At τ = -1 (left edge, JD = 2451544.5 = record/subinterval start):
    //   x = 100 − 50 = 50, y = 200 − 30·1 = 170
    {
        const s = try file.rawState(.emb, 2451544.5);
        try testing.expectApproxEqAbs(@as(f64, 50.0), s.position[0], 1e-12);
        try testing.expectApproxEqAbs(@as(f64, 170.0), s.position[1], 1e-12);
    }

    // --- Subinterval 1: spans JD [2451560.5, 2451576.5] --------------------
    //   x = 400 + 10τ + 5(2τ²−1) = 395 + 10τ + 10τ²
    //   z = 700 − 20(4τ³−3τ) = 700 − 80τ³ + 60τ
    //
    // At τ = 0 (JD = 2451568.5):  x = 395, z = 700
    {
        const s = try file.rawState(.emb, 2451568.5);
        try testing.expectApproxEqAbs(@as(f64, 395.0), s.position[0], 1e-12);
        try testing.expectApproxEqAbs(@as(f64, 0.0), s.position[1], 1e-12);
        try testing.expectApproxEqAbs(@as(f64, 700.0), s.position[2], 1e-12);
    }

    // At τ = +1 (record end): x = 395+10+10 = 415, z = 700−80+60 = 680
    {
        const s = try file.rawState(.emb, 2451576.5);
        try testing.expectApproxEqAbs(@as(f64, 415.0), s.position[0], 1e-12);
        try testing.expectApproxEqAbs(@as(f64, 680.0), s.position[2], 1e-12);
    }
}

test "synthetic DE: subinterval boundary is continuous" {
    const tmp_path = "zig-out/synth_boundary.de";
    try std.fs.cwd().makePath("zig-out");
    try writeSyntheticDE(tmp_path);
    defer std.fs.cwd().deleteFile(tmp_path) catch {};

    var file = try File.open(testing.allocator, tmp_path);
    defer file.close();

    // Right at the subinterval boundary JD = 2451560.5.
    // Sub-0 at τ=+1:  x = 100+50 = 150
    // Sub-1 at τ=−1:  x = 395 − 10 + 10 = 395
    //
    // The two subintervals use different coefficients — a real DE file
    // wouldn't have a discontinuity, but our synthetic does, and this test
    // verifies the subinterval-picking logic sits on the "next" side at the
    // boundary (as JPL's convention does).
    const s = try file.rawState(.emb, 2451560.5);
    try testing.expectApproxEqAbs(@as(f64, 395.0), s.position[0], 1e-12);
}

test "synthetic DE: JD out of range yields JdOutOfRange" {
    const tmp_path = "zig-out/synth_oor.de";
    try std.fs.cwd().makePath("zig-out");
    try writeSyntheticDE(tmp_path);
    defer std.fs.cwd().deleteFile(tmp_path) catch {};

    var file = try File.open(testing.allocator, tmp_path);
    defer file.close();

    try testing.expectError(error.JdOutOfRange, file.rawState(.emb, 1.0));
    try testing.expectError(error.JdOutOfRange, file.rawState(.emb, 9e9));
}

test "synthetic DE: body with no data yields BodyNotPresent" {
    const tmp_path = "zig-out/synth_absent.de";
    try std.fs.cwd().makePath("zig-out");
    try writeSyntheticDE(tmp_path);
    defer std.fs.cwd().deleteFile(tmp_path) catch {};

    var file = try File.open(testing.allocator, tmp_path);
    defer file.close();

    try testing.expectError(error.BodyNotPresent, file.rawState(.mars, 2451552.5));
}

// ---------------------------------------------------------------------------
// Real-file tests against DE440 — gated on the file's presence.
// ---------------------------------------------------------------------------

fn openRealDE440() ?File {
    const path = "ephe/linux_p1550p2650.440";
    // Skip if not present.
    std.fs.cwd().access(path, .{}) catch return null;
    return File.open(testing.allocator, path) catch null;
}

test "real DE440: Sun SSB position at J2000.0 is small (a few km)" {
    var file = openRealDE440() orelse return error.SkipZigTest;
    defer file.close();

    // J2000.0 TDB = 2451545.0. The Sun relative to SSB should be ~O(10⁶ km)
    // (dominated by Jupiter's pull). We just verify the call works and
    // returns finite, reasonable numbers.
    const s = try file.rawState(.sun, 2451545.0);
    for (s.position) |p| try testing.expect(std.math.isFinite(p));
    for (s.velocity) |v| try testing.expect(std.math.isFinite(v));

    // |Sun - SSB| should be between ~1e5 and ~2e6 km (sun wobble range).
    const r = @sqrt(s.position[0] * s.position[0] +
        s.position[1] * s.position[1] +
        s.position[2] * s.position[2]);
    try testing.expect(r > 1.0e5 and r < 2.0e6);
}

test "real DE440: Earth-Sun distance at J2000.0 is about 1 AU" {
    var file = openRealDE440() orelse return error.SkipZigTest;
    defer file.close();

    const sun = try file.stateBarycentric(.sun, 2451545.0);
    const emb = try file.rawState(.emb, 2451545.0);
    const dx = emb.position[0] - sun.position[0];
    const dy = emb.position[1] - sun.position[1];
    const dz = emb.position[2] - sun.position[2];
    const r = @sqrt(dx * dx + dy * dy + dz * dz);

    // On 2000-01-01 we're near perihelion (Jan 3–4), so distance ≈ 0.9833 AU.
    // 1 AU = 149597870.7 km; expect ~0.98 .. 0.99 AU.
    const au = file.header.au_km;
    const r_au = r / au;
    try testing.expect(r_au > 0.980 and r_au < 0.990);
}

test "real DE440: Earth-Moon distance at J2000.0 is about 0.00257 AU" {
    var file = openRealDE440() orelse return error.SkipZigTest;
    defer file.close();

    const moon = try file.rawState(.moon_geocentric, 2451545.0);
    const r = @sqrt(moon.position[0] * moon.position[0] +
        moon.position[1] * moon.position[1] +
        moon.position[2] * moon.position[2]);
    const au = file.header.au_km;
    const r_au = r / au;
    // Earth-Moon distance swings 0.00238 (perigee) to 0.00271 (apogee).
    try testing.expect(r_au > 0.00230 and r_au < 0.00275);
}

test "real DE440: record-boundary continuity for Sun" {
    var file = openRealDE440() orelse return error.SkipZigTest;
    defer file.close();

    // Pick a record boundary well inside the file. Record days = 32, start =
    // 2287184.5, so interior boundaries are at 2287184.5 + 32k for k in [1, ...].
    // J2000 = 2451545 ≈ start + 32*5136 = 2451536.5; use 2451536.5 as a boundary.
    const jd_boundary: f64 = 2451536.5;

    // Evaluate at slightly before and slightly after the boundary. A tight
    // ε within the same record should give essentially the same value;
    // stepping across the boundary should agree to sub-millimeter precision.
    const eps = 1e-9;
    const before = try file.rawState(.sun, jd_boundary - eps);
    const after = try file.rawState(.sun, jd_boundary + eps);
    // Position continuity: differ by at most |v|·2·eps + rounding.
    // Sun barycentric velocity is tiny (~<10 km/day), so 2e-9 days × 10 = 2e-8 km.
    // Allow 1e-4 km (100 microns) of slack to absorb Chebyshev round-off at
    // record edges.
    inline for (0..3) |c| {
        try testing.expectApproxEqAbs(before.position[c], after.position[c], 1.0e-4);
    }
}
