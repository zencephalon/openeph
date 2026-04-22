//! JPL Development Ephemeris — binary file format constants and types.
//!
//! We target the "Linux" (little-endian, f64/i32) traditional DE binary.
//! For DE440 this is `linux_p1550p2650.440` from JPL SSD.
//!
//! Record 1 is the header:
//!   offset   size    field
//!   0        84×3    TTL       three title strings
//!   252      6×400   CNAM      first 400 six-char constant names
//!   2652     3×8     SS        [start_jd, end_jd, record_days]
//!   2676     4       NCON      number of constants total
//!   2680     8       AU        astronomical unit in km
//!   2688     8       EMRAT     Earth / Moon mass ratio
//!   2696     3×12×4  IPT       pointer table (see IPTEntry)
//!   2840     4       DENUM     DE version (440 for DE440)
//!   2844     3×4     LPT       pointer for lunar librations (IPT row 13)
//!   2856+    6×(NCON−400)  CNAM2  continuation of constant names if NCON > 400
//!
//! Record 2 is the constant values array (NCON × 8 bytes).
//!
//! Records 3+ are Chebyshev coefficient blocks, each record spanning
//! `record_days` days starting at its own embedded [record_start_jd,
//! record_end_jd] at the very top.
//!
//! Body numbering (0-indexed here; 1-indexed in JPL docs):
//!   0  Mercury
//!   1  Venus
//!   2  Earth-Moon barycenter (EMB) — NOT Earth alone
//!   3  Mars
//!   4  Jupiter
//!   5  Saturn
//!   6  Uranus
//!   7  Neptune
//!   8  Pluto
//!   9  Moon (geocentric, i.e. Moon − Earth in ICRF)
//!  10  Sun
//!  11  Earth nutations (Δψ, Δε)
//!  12  Lunar librations (φ, θ, ψ) — stored via LPT, not IPT
//!
//! Only bodies 0–10 are "positions in ICRF"; 11 and 12 are angles.

const std = @import("std");

pub const n_bodies_with_positions: usize = 11; // 0..10
pub const n_ipt_entries: usize = 13; // 12 IPT rows + 1 LPT

/// Per-body layout in a Chebyshev record.
pub const IPTEntry = struct {
    /// 1-based offset in f64 words inside the record where this body's
    /// coefficients start. The record's first two f64s are [start_jd, end_jd],
    /// so real body data starts at offset 3.
    offset_words: u32,
    /// Number of Chebyshev coefficients per coordinate component.
    n_coeffs: u32,
    /// Number of subintervals the record is split into for this body.
    /// Each subinterval gets its own n_coeffs × 3 block of coefficients
    /// (for x, y, z or φ, θ, ψ).
    n_subintervals: u32,

    /// Number of f64 words this body occupies in a record.
    pub fn wordsPerRecord(self: IPTEntry) u32 {
        return self.n_coeffs * 3 * self.n_subintervals;
    }

    /// True if this body is actually stored in this ephemeris (some DE
    /// files zero out unused IPT rows, e.g. TT-TDB or Mars system barycenter).
    pub fn isPresent(self: IPTEntry) bool {
        return self.n_coeffs != 0 and self.n_subintervals != 0;
    }
};

/// Logical body identifiers. Lines up with the IPT row index.
pub const Body = enum(u4) {
    mercury = 0,
    venus = 1,
    emb = 2,
    mars = 3,
    jupiter = 4,
    saturn = 5,
    uranus = 6,
    neptune = 7,
    pluto = 8,
    moon_geocentric = 9,
    sun = 10,
    nutation = 11,
    libration = 12,

    pub fn iptIndex(self: Body) usize {
        return @intFromEnum(self);
    }
};

/// Parsed DE binary header.
pub const Header = struct {
    /// Three 84-char title strings, each NUL/space-trimmed to its raw bytes.
    title: [3][84]u8,
    /// First JD covered by the file (inclusive).
    start_jd: f64,
    /// Last JD covered by the file (exclusive on record upper bound — the final
    /// record's end_jd equals this).
    end_jd: f64,
    /// Days per Chebyshev record (32.0 for DE440).
    record_days: f64,
    /// Total number of named constants in the file.
    n_constants: u32,
    /// Astronomical unit in kilometers (from the file, not hardcoded).
    au_km: f64,
    /// Earth / Moon mass ratio.
    emrat: f64,
    /// DE version — 440 for DE440.
    de_number: u32,
    /// Per-body coefficient layout. Index by `Body.iptIndex()`.
    ipt: [n_ipt_entries]IPTEntry,

    /// Number of f64 words in a data record. All records in a DE file are the
    /// same size, so this is also the size of the header record. We take the
    /// max of (IPT-implied data extent) and (bytes needed for the header
    /// metadata — fixed prefix plus CNAM2 continuation for NCON > 400),
    /// rounded up to an 8-byte boundary.
    ///
    /// In a real DE440 the IPT extent (1018 words, 8144 bytes) dominates; in
    /// a minimal synthetic file the header prefix dominates. Either way this
    /// matches the JPL-declared KSIZE/2 for all the ephemeris versions we've
    /// checked (DE405/421/430/440).
    pub fn ncoeff(self: Header) u32 {
        var max_end: u32 = 2; // the [start_jd, end_jd] pair
        for (self.ipt) |e| {
            if (!e.isPresent()) continue;
            const end = e.offset_words - 1 + e.wordsPerRecord();
            if (end > max_end) max_end = end;
        }
        const cnam2_bytes: u32 = if (self.n_constants > 400)
            (self.n_constants - 400) * 6
        else
            0;
        const header_bytes: u32 = @as(u32, @intCast(offset_cnam2)) + cnam2_bytes;
        const header_words: u32 = (header_bytes + 7) / 8;
        if (header_words > max_end) max_end = header_words;
        return max_end;
    }

    /// Record size in bytes.
    pub fn recordBytes(self: Header) usize {
        return @as(usize, self.ncoeff()) * @sizeOf(f64);
    }

    /// Total number of data records in the file.
    pub fn nRecords(self: Header) u64 {
        const span_days = self.end_jd - self.start_jd;
        return @intFromFloat(@round(span_days / self.record_days));
    }
};

// ---------------------------------------------------------------------------
// Byte offsets into record 1. These are positions in the raw header buffer,
// NOT f64 word indices.
// ---------------------------------------------------------------------------

pub const offset_ttl: usize = 0;
pub const size_ttl: usize = 84 * 3; // 252

pub const offset_cnam: usize = offset_ttl + size_ttl; // 252
pub const size_cnam: usize = 6 * 400; // 2400

pub const offset_ss: usize = offset_cnam + size_cnam; // 2652
pub const size_ss: usize = 8 * 3; // 24

pub const offset_ncon: usize = offset_ss + size_ss; // 2676
pub const offset_au: usize = offset_ncon + 4; // 2680
pub const offset_emrat: usize = offset_au + 8; // 2688
pub const offset_ipt: usize = offset_emrat + 8; // 2696
pub const size_ipt_12: usize = 3 * 12 * 4; // 144

pub const offset_denum: usize = offset_ipt + size_ipt_12; // 2840
pub const offset_lpt: usize = offset_denum + 4; // 2844
pub const offset_cnam2: usize = offset_lpt + 12; // 2856

/// Minimum number of bytes we need from the start of record 1 to parse the
/// fixed-layout portion (before CNAM2).
pub const min_header_prefix_bytes: usize = offset_cnam2; // 2856

// ---------------------------------------------------------------------------
// Compile-time sanity checks so these offsets don't drift silently.
// ---------------------------------------------------------------------------
comptime {
    std.debug.assert(offset_ss == 2652);
    std.debug.assert(offset_ncon == 2676);
    std.debug.assert(offset_au == 2680);
    std.debug.assert(offset_emrat == 2688);
    std.debug.assert(offset_ipt == 2696);
    std.debug.assert(offset_denum == 2840);
    std.debug.assert(offset_lpt == 2844);
    std.debug.assert(offset_cnam2 == 2856);
}
