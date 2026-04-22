//! Parse a JPL DE binary file's header record (record 1).
//!
//! Only reads the fixed-layout prefix (through LPT); does not read CNAM2 or
//! constant values — those aren't needed for position queries.

const std = @import("std");
const format = @import("format.zig");

pub const ParseError = error{
    HeaderTooShort,
    InvalidMagic,
    BadRecordDays,
    BadDateRange,
};

/// Parse the binary header prefix. Input must be at least
/// `format.min_header_prefix_bytes` long. Content is assumed little-endian —
/// matches JPL's Linux DE distribution.
pub fn parse(bytes: []const u8) ParseError!format.Header {
    if (bytes.len < format.min_header_prefix_bytes) return error.HeaderTooShort;

    var h: format.Header = undefined;

    // Titles: three 84-byte strings, space-padded.
    inline for (0..3) |i| {
        const o = format.offset_ttl + i * 84;
        @memcpy(&h.title[i], bytes[o .. o + 84]);
    }

    // The first title should start with "JPL" — cheap sanity gate.
    if (!std.mem.startsWith(u8, &h.title[0], "JPL")) return error.InvalidMagic;

    // SS: start_jd, end_jd, record_days as three little-endian f64s.
    h.start_jd = readF64(bytes, format.offset_ss + 0);
    h.end_jd = readF64(bytes, format.offset_ss + 8);
    h.record_days = readF64(bytes, format.offset_ss + 16);

    if (!(h.record_days > 0.0) or !std.math.isFinite(h.record_days)) return error.BadRecordDays;
    if (!(h.end_jd > h.start_jd)) return error.BadDateRange;

    h.n_constants = readU32(bytes, format.offset_ncon);
    h.au_km = readF64(bytes, format.offset_au);
    h.emrat = readF64(bytes, format.offset_emrat);

    // IPT(3, 12) — body slots 0..11 (Mercury..Nutation).
    var i: usize = 0;
    while (i < 12) : (i += 1) {
        const base = format.offset_ipt + i * 3 * 4;
        h.ipt[i] = .{
            .offset_words = readU32(bytes, base + 0),
            .n_coeffs = readU32(bytes, base + 4),
            .n_subintervals = readU32(bytes, base + 8),
        };
    }

    h.de_number = readU32(bytes, format.offset_denum);

    // LPT — lunar libration pointer, stored as IPT row 12.
    h.ipt[12] = .{
        .offset_words = readU32(bytes, format.offset_lpt + 0),
        .n_coeffs = readU32(bytes, format.offset_lpt + 4),
        .n_subintervals = readU32(bytes, format.offset_lpt + 8),
    };

    return h;
}

fn readF64(bytes: []const u8, off: usize) f64 {
    const bits = std.mem.readInt(u64, bytes[off..][0..8], .little);
    return @bitCast(bits);
}

fn readU32(bytes: []const u8, off: usize) u32 {
    return std.mem.readInt(u32, bytes[off..][0..4], .little);
}

// ============================================================================
// Tests — a hand-built minimal header buffer plus a parse of the real DE440
// file if it's present on disk.
// ============================================================================

const testing = std.testing;

/// Synthesize a header buffer that declares one body: EMB at offset=3,
/// ncoeffs=13, nsub=2. Lets us test the parser without external data.
fn buildSynthHeader() [format.min_header_prefix_bytes]u8 {
    var buf: [format.min_header_prefix_bytes]u8 = @splat(' ');

    // Title: "JPL ..." — must start with JPL so parse() accepts.
    const title = "JPL Test Ephemeris                                                                  ";
    @memcpy(buf[0..title.len], title);

    // SS: start=2451544.5, end=2451576.5, step=32.0  (J2000 epoch, one record)
    writeF64(&buf, format.offset_ss + 0, 2451544.5);
    writeF64(&buf, format.offset_ss + 8, 2451576.5);
    writeF64(&buf, format.offset_ss + 16, 32.0);

    writeU32(&buf, format.offset_ncon, 3);
    writeF64(&buf, format.offset_au, 149597870.7);
    writeF64(&buf, format.offset_emrat, 81.30056789);

    // IPT: only EMB (row 2) populated — rest zeroed via splat doesn't actually
    // zero the integer bytes because we filled with spaces. Clear those first.
    @memset(buf[format.offset_ipt .. format.offset_ipt + format.size_ipt_12], 0);
    // EMB: row 2, offset 3, 13 coeffs, 2 subintervals
    const emb_base = format.offset_ipt + 2 * 12;
    writeU32(&buf, emb_base + 0, 3);
    writeU32(&buf, emb_base + 4, 13);
    writeU32(&buf, emb_base + 8, 2);

    writeU32(&buf, format.offset_denum, 440);
    // LPT zeroed.
    @memset(buf[format.offset_lpt .. format.offset_lpt + 12], 0);

    return buf;
}

fn writeF64(buf: []u8, off: usize, v: f64) void {
    const bits: u64 = @bitCast(v);
    std.mem.writeInt(u64, buf[off..][0..8], bits, .little);
}
fn writeU32(buf: []u8, off: usize, v: u32) void {
    std.mem.writeInt(u32, buf[off..][0..4], v, .little);
}

test "parse synthetic header: basic fields" {
    const buf = buildSynthHeader();
    const h = try parse(&buf);
    try testing.expectEqualSlices(u8, "JPL", h.title[0][0..3]);
    try testing.expectEqual(@as(f64, 2451544.5), h.start_jd);
    try testing.expectEqual(@as(f64, 2451576.5), h.end_jd);
    try testing.expectEqual(@as(f64, 32.0), h.record_days);
    try testing.expectEqual(@as(u32, 3), h.n_constants);
    try testing.expectEqual(@as(f64, 149597870.7), h.au_km);
    try testing.expectEqual(@as(u32, 440), h.de_number);
}

test "parse synthetic header: IPT for EMB and nRecords/ncoeff" {
    const buf = buildSynthHeader();
    const h = try parse(&buf);
    const emb = h.ipt[@intFromEnum(format.Body.emb)];
    try testing.expectEqual(@as(u32, 3), emb.offset_words);
    try testing.expectEqual(@as(u32, 13), emb.n_coeffs);
    try testing.expectEqual(@as(u32, 2), emb.n_subintervals);
    try testing.expect(emb.isPresent());
    try testing.expectEqual(@as(u32, 13 * 3 * 2), emb.wordsPerRecord());

    // Mercury left zero → not present.
    try testing.expect(!h.ipt[@intFromEnum(format.Body.mercury)].isPresent());

    // One record covers exactly 32 days of (end - start).
    try testing.expectEqual(@as(u64, 1), h.nRecords());
    // ncoeff = max(IPT extent = 80, header_words = 357). With only EMB
    // populated and NCON < 400, header metadata drives the record size.
    try testing.expectEqual(@as(u32, 357), h.ncoeff());
}

test "parse: reject missing JPL magic" {
    var buf = buildSynthHeader();
    // Clobber the title.
    @memset(buf[0..3], 'X');
    try testing.expectError(error.InvalidMagic, parse(&buf));
}

test "parse: reject too-short buffer" {
    const short: [100]u8 = @splat(0);
    try testing.expectError(error.HeaderTooShort, parse(&short));
}

test "parse: reject non-positive record_days" {
    var buf = buildSynthHeader();
    writeF64(&buf, format.offset_ss + 16, -5.0);
    try testing.expectError(error.BadRecordDays, parse(&buf));
}

test "parse: reject inverted date range" {
    var buf = buildSynthHeader();
    writeF64(&buf, format.offset_ss + 0, 2500000.0);
    writeF64(&buf, format.offset_ss + 8, 2400000.0);
    try testing.expectError(error.BadDateRange, parse(&buf));
}

// ---------------------------------------------------------------------------
// Real-file smoke test — only runs if DE440 is present under ephe/.
// Gated so CI without the data file still passes.
// ---------------------------------------------------------------------------
test "parse: real DE440 header if present" {
    const path = "ephe/linux_p1550p2650.440";
    const file = std.fs.cwd().openFile(path, .{}) catch |e| switch (e) {
        error.FileNotFound => return error.SkipZigTest,
        else => return e,
    };
    defer file.close();

    var prefix: [format.min_header_prefix_bytes]u8 = undefined;
    _ = try file.readAll(&prefix);
    const h = try parse(&prefix);

    try testing.expectEqualSlices(u8, "JPL Planetary Ephemeris DE440/LE440", h.title[0][0..35]);
    try testing.expectEqual(@as(f64, 2287184.5), h.start_jd);
    try testing.expectEqual(@as(f64, 2688976.5), h.end_jd);
    try testing.expectEqual(@as(f64, 32.0), h.record_days);
    try testing.expectEqual(@as(u32, 645), h.n_constants);
    try testing.expectEqual(@as(f64, 149597870.7), h.au_km);
    try testing.expectEqual(@as(u32, 440), h.de_number);

    // EMRAT to high precision.
    try testing.expectApproxEqAbs(@as(f64, 81.30056822149722), h.emrat, 1e-12);

    // IPT spot-checks against the known DE440 layout.
    const emb = h.ipt[@intFromEnum(format.Body.emb)];
    try testing.expectEqual(@as(u32, 231), emb.offset_words);
    try testing.expectEqual(@as(u32, 13), emb.n_coeffs);
    try testing.expectEqual(@as(u32, 2), emb.n_subintervals);

    const sun = h.ipt[@intFromEnum(format.Body.sun)];
    try testing.expectEqual(@as(u32, 753), sun.offset_words);
    try testing.expectEqual(@as(u32, 11), sun.n_coeffs);
    try testing.expectEqual(@as(u32, 2), sun.n_subintervals);

    const moon = h.ipt[@intFromEnum(format.Body.moon_geocentric)];
    try testing.expectEqual(@as(u32, 441), moon.offset_words);
    try testing.expectEqual(@as(u32, 13), moon.n_coeffs);
    try testing.expectEqual(@as(u32, 8), moon.n_subintervals);

    const lib = h.ipt[@intFromEnum(format.Body.libration)];
    try testing.expectEqual(@as(u32, 899), lib.offset_words);
    try testing.expectEqual(@as(u32, 10), lib.n_coeffs);
    try testing.expectEqual(@as(u32, 4), lib.n_subintervals);

    // Derived: ncoeff should match the published value.
    try testing.expectEqual(@as(u32, 1018), h.ncoeff());

    // Record count: span = 2688976.5 - 2287184.5 = 401792 days / 32 = 12556.
    try testing.expectEqual(@as(u64, 12556), h.nRecords());
}
