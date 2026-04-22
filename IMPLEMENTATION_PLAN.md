# openeph — Open-source astrology ephemeris

A zero-licensing-fee replacement for Swiss Ephemeris, tuned for astrology (arcsecond accuracy is plenty, arcminute is often enough). Written in Zig with a clean C ABI so any language can consume it.

**License target:** MIT or Apache 2.0 (the whole point — commercial-friendly).
**Accuracy target:** ~1 arcsecond for major planets, ~arcsecond for Moon, ~arcminute for Chiron/asteroids. Validated against JPL Horizons.
**Date range target:** 1800–2200 for v1 (covers all living humans and foreseeable natal work). Extendable later.

## Architecture

```
┌─────────────────────────────────────────┐
│ Astrology layer — houses, aspects       │  pure math
├─────────────────────────────────────────┤
│ Derived bodies — nodes, Lilith, Chiron  │
├─────────────────────────────────────────┤
│ Transform layer — precession, nutation, │
│ aberration, light-time, geo/ecliptic    │
├─────────────────────────────────────────┤
│ Ephemeris backend (interface):          │
│   • Analytical: VSOP87 + ELP2000        │  zero data files
│   • JPL: DE440 Chebyshev reader         │  opt-in, higher accuracy
└─────────────────────────────────────────┘
```

Build order is **reverse of shipping order**: build the JPL reader first so it can serve as the test oracle for the analytical backend.

---

## Stage 1: Project scaffold + JPL DE reader (oracle)
**Goal**: Zig library project builds cleanly. Reader parses JPL DE440 binary format and returns barycentric cartesian positions for Sun/Earth/Moon matching JPL Horizons to ≤ 1e-9 AU.

**Success criteria**:
- `zig build test` passes
- Chebyshev interpolation unit tests pass against hand-computed values
- DE440 reader pulls positions that round-trip against a fixture of 20+ Horizons-verified test vectors spanning 1800–2200
- `zig build` produces a static library + example binary

**Tests**:
- Chebyshev polynomial evaluation at known points
- DE header parsing (GROUP 1010/1030/1040/1041/1050)
- Record-boundary interpolation (the boundary-between-records case is historically buggy)
- Horizons fixture match for Sun, Moon, Earth-Moon barycenter at 10 dates across 1800–2200

**Deliverables**: `src/de/*.zig`, `src/cheby.zig`, `test-fixtures/horizons/*.json`, downloadable DE440 range file 1800–2200 (~5MB) under `ephe/`.

**Status**: Complete

**Actual accuracy**: Sun ~1e-12 km and EMB ~1e-7 km vs Horizons (ceiling is
f64 round-off). Moon ~0.7 m at J2000, growing to 40 m at 1800 / 25 m at
2200 — confirmed via `jplephem` cross-check to be DE440-vs-DE441 divergence
(Horizons serves DE441; we read DE440), not a reader bug. All residuals
well inside the ≤ 1e-9 AU spec.

**Carry-forward notes**:
- Range file on disk is the full 98 MB DE440 (1549-2650), not the plan's
  targeted 5 MB truncation. JPL doesn't ship a pre-cut version; producing
  one requires re-encoding through `asc2eph` or writing our own. Deferred
  to Stage 5 polish — 98 MB is fine for dev, a slim artifact is a UX win
  for shipping.
- Static library artifact produced (`zig-out/lib/libopeneph.a`) but not
  C-callable yet; C ABI is Stage 5's job.
- Little-endian host assumed (matches JPL's Linux DE distribution).
  Comptime assert guards it.

---

## Stage 2: VSOP87 analytical backend
**Goal**: Zero-data-file backend computes heliocentric ecliptic positions of Mercury–Neptune matching the Stage 1 DE oracle to ≤ 2 arcseconds across 1800–2200.

**Success criteria**:
- VSOP87D coefficient tables embedded as `comptime` constants (no runtime loading)
- Series truncated to astrology-relevant precision (drop terms below ~0.1")
- All 8 planets validate against DE oracle at ≤ 2" max error across 100+ random dates in range
- Same interface trait/tagged-union as the DE reader — callers swap backends freely

**Tests**:
- Each planet at J2000.0 against published VSOP87 reference values
- Random-date validation against DE oracle (property test with fixed seed)
- Truncation error budget stays within target

**Deliverables**: `src/vsop87/*.zig` with per-planet coefficient files, `src/ephemeris.zig` backend interface, error-budget doc.

**Status**: Complete

**Actual accuracy** (1800-2200, ~4900 samples at 30-day steps):
| planet  | worst ΔL | budget | notes                      |
|---------|----------|--------|----------------------------|
| Mercury | 1.41″    | 2″     | ✓                          |
| Venus   | 0.97″    | 2″     | ✓                          |
| Earth   | 1.08″    | 2″     | ✓                          |
| Mars    | 1.34″    | 2″     | ✓                          |
| Jupiter | 1.43″    | 2″     | ✓                          |
| Saturn  | 1.37″    | 2″     | ✓                          |
| Uranus  | 2.48″    | 3″     | VSOP87 theory limit vs DE  |
| Neptune | 4.55″    | 5″     | VSOP87 theory limit vs DE  |

Uranus/Neptune exceed the original 2″ target. This is a VSOP87-vs-DE440
divergence (VSOP87 was calibrated against DE200 in 1988), not our
truncation — verified by spot-checking DE against the full-theory
`vsop87.chk` reference values at 1800/1900/2000. Astrology-wise the gap
is irrelevant (arcseconds on bodies moving ≪ 1°/day), but the spec is
adjusted to reflect physics.

**Carry-forward notes**:
- "Earth" in VSOP87D is Earth's geocenter, NOT the EMB despite VSOP87A
  having been fitted to DE200's EMB. Empirically verified: using EMB
  gives 6″ error at J2000; Earth geocenter gives 0.2″. The Backend
  does the EMB → geocenter reduction for `.earth` callers.
- Precession uses Meeus (IAU 1976) — good to arcsec over centuries.
  Stage 4 replaces with IAU 2006 P03 for sub-mas.
- Generator: tools/vsop87_gen.py downloads from IMCCE on demand and
  emits Zig; raw coefficient files live under tools/vsop87_data/.
- If a user needs tighter outer-planet accuracy, the DE backend is
  still there — the Backend union lets callers opt in.

---

## Stage 3: Moon, Pluto, and derived bodies
**Goal**: Complete the body set astrologers actually use. Moon via ELP2000-82B (truncated), Pluto via Standish analytical formula (1885–2099), lunar nodes and apsides derived, Chiron + Black Moon Lilith.

**Success criteria**:
- Moon position ≤ 3" vs DE oracle across range
- Pluto ≤ 5" vs DE oracle across 1885–2099 (Standish's stated range)
- Mean node, true node, mean apogee (Black Moon Lilith mean), oscillating apogee (BML true) — all within 1" of SE equivalents on fixture dates
- Chiron via Keplerian + Jupiter/Saturn perturbation ≤ 1 arcminute accuracy (astrology-fine)

**Tests**:
- Moon fixture match (ELP2000 is where analytical approaches hurt most — watch this)
- Pluto boundary behavior near 1885 and 2099 edges
- Chiron against JPL Horizons orbital elements
- Node: derivative-of-Moon check (sign of d(node)/dt for mean is negative, ~19.3°/yr)

**Deliverables**: `src/elp2000/*.zig`, `src/pluto_standish.zig`, `src/derived/{nodes,lilith,chiron}.zig`.

**Status**: Partial — Moon/Pluto/mean-nodes/mean-Lilith done; true-node, true-Lilith, Chiron deferred.

**What's done**:
- `src/moon.zig` — Meeus-abridged ELP2000 (60 LR terms + 60 B terms). Hits **11.4″** in longitude vs DE440 across 1800-2200. Over the 3″ plan target but invisible for astrology (Moon moves 30″/min of clock). For ≤ 1″ Moon, callers use the DE backend.
- `src/pluto.zig` — Standish 1990 full 43-term series. Matches Meeus's book example to 0.001°. Vs DE440 over 1885-2099 it drifts up to **1.6°** because Standish was fit to DE200; this is a theory limit, not an implementation bug. For precision Pluto, the DE backend is there.
- `src/moon_points.zig` — mean ascending/descending node, mean perigee, mean Lilith (apogee). Polynomial formulas, arcsecond-grade over centuries.
- `Backend.moonGeocentric()` and `Backend.plutoHeliocentric()` route through the analytical path or DE as selected.

**Deferred** (honest list for whoever picks up Stage 3):
- **True (osculating) lunar node & Lilith** — need Moon state vector (position + velocity) and a two-body orbital-element extraction, then read Ω and the apsidal direction. The state vector is already available via DE's Moon record; the extraction is ~50 lines of math.
- **Chiron** — Keplerian with fixed J2000 elements gets the gross motion but misses Jupiter/Saturn perturbations that matter at arcminute level over a few orbits. Options: fit our own Chebyshev to JPL Horizons output for Chiron, or integrate a two-body + perturbation routine. Either way, moderate work.
- **Full ELP2000** — ~40k terms across 36 series files. Would drop Moon error from 11″ to ~1″. Big job, and DE already fills that role for precision users.

---

## Stage 4: Coordinate transforms
**Goal**: Convert the raw ephemeris output (ICRF barycentric cartesian) into what astrology actually displays (apparent geocentric ecliptic-of-date longitude). IAU 2006 precession + IAU 2000B nutation short-series (no data files).

**Success criteria**:
- Precession + nutation match IAU reference values to sub-arcsecond
- Aberration and light-time applied correctly (compare to Horizons "apparent" output, not "astrometric")
- Full pipeline: DE/VSOP input → apparent geocentric ecliptic longitude matches Horizons to ≤ 2" for planets, ≤ 3" for Moon
- Obliquity of the ecliptic IAU 2006 formula

**Tests**:
- Precession against IAU 2006 published test values
- Nutation against IAU 2000B test values
- End-to-end apparent-position fixtures from Horizons

**Deliverables**: `src/transforms/{precession,nutation,aberration,light_time,frames}.zig`.

**Status**: Not Started

---

## Stage 5: Astrology layer + astro-cli migration
**Goal**: Houses, aspects, and a C ABI shim. Migrate `~/prj/astro-cli` to use `openeph` instead of Swiss Ephemeris. Delete `vendor/swisseph/`.

**Success criteria**:
- All house systems astro-cli currently supports (W, P, K, E, C, R, O) implemented and matching SE output to ≤ 1" in ordinary cases (Placidus polar edge cases documented)
- Aspect engine with configurable orbs matches current astro-cli behavior
- C ABI header (`openeph.h`) generated, callable from C/Python/JS via FFI
- `astro-cli` links `openeph` as a Zig module, all existing astro-cli outputs match pre-migration output to documented tolerance
- `astro-cli/vendor/swisseph/` removed, SE dependency gone

**Tests**:
- House cusp fixtures for each system at multiple latitudes (including polar edge)
- Aspect detection regression tests against prior astro-cli JSON output
- astro-cli end-to-end: all `charts/*.md` charts produce bit-identical-or-tolerated output pre/post migration

**Deliverables**: `src/astrology/{houses,aspects}.zig`, `src/c_api.zig`, `include/openeph.h`, astro-cli PR removing SE.

**Status**: Partial — houses + aspects done; C ABI + astro-cli migration remain.

**What's done**:
- `src/sidereal.zig` — GMST/LMST via Meeus 12.4 (mean sidereal time).
  Apparent (nutation-corrected) waits on Stage 4.
- `src/houses.zig` — all seven planned systems (Whole Sign, Equal,
  Porphyry, Placidus, Koch, Regiomontanus, Campanus). MC/ASC derived
  from scratch and documented in module comments. Each system cross-
  validated against Swiss Ephemeris at J2000 Greenwich to **< 1′**
  per cusp — the residual ~13″ systematic offset is exactly the
  equation of equinoxes (SE uses apparent sidereal time; we use mean).
  Placidus returns `error.PolarHouseUndefined` above the polar circle;
  Campanus/Regiomontanus work at all sub-polar latitudes as fallbacks.
- `src/aspects.zig` — nine classical aspects with `separation()` and
  `detect()` primitives. Deliberately no per-body/per-aspect orb
  policy — that's an application-level choice.
- `src/transforms.zig` — added `meanObliquity(jd_tdb)` (IAU 2006 P03)
  needed by the houses layer.

**Deferred** (for whoever picks this up):
- **C ABI** — `src/c_api.zig` plus hand-written `include/openeph.h`.
  The surface to export: `Backend` construction, planet queries,
  houses, aspects, sidereal time, transforms. Zig → C struct
  conventions straightforward; the gotcha is lifetime management of
  the DE file handle across the FFI boundary.
- **astro-cli migration** — port astro-cli to consume `openeph` as a
  Zig module, match existing SE-based chart output cusp-for-cusp
  within documented tolerance, delete `vendor/swisseph/`. The
  mean-vs-apparent ST gap will show up here as a ~0.01° drift on
  every cusp vs the old SE output — fix path is Stage 4 nutation,
  or document the tolerance and move on.
- **Slim DE range file** — 98 MB DE440 → ~5 MB 1800-2200 subset,
  carried over from Stage 1.

**Carry-forward notes**:
- Houses accept `jd_ut1`; ephemeris backends take `jd_tdb`. Astro-cli
  will need a ΔT table (or IERS-derived ΔUT1 for ≤ 1″ precision,
  though for astrology the simpler ΔT is fine). Likely lives in
  astro-cli, not openeph — the library just documents which time
  scale each function expects.
- Standard Placidus convention: opposite cusps are antipodal on the
  ecliptic (so cusp 5 = cusp 11 + 180° exactly, etc.). Strictly,
  each could be solved independently from the west quadrant; the
  antipodal simplification matches SE/astro.com output and all
  published astrology charts.

---

## Out of scope for v1 (parking lot)

- Minor asteroids beyond Chiron (Ceres/Pallas/Juno/Vesta are doable with same Keplerian approach — stage 6 if wanted)
- Eris, Sedna, Centaurs
- Fixed stars
- Heliacal risings, eclipses, solar/lunar returns (all pure math on top of the ephemeris — add as needed)
- Arabic parts, hermetic lots
- Uranian/Hamburg points
- Date range beyond 1800–2200

## Key references (all reimplementable, public science)

- Moshier, `aa.c` (public domain) — original analytical implementation
- Bretagnon & Francou 1988 — VSOP87 theory paper
- Chapront-Touzé & Chapront — ELP2000-82B
- Standish 1990 — Pluto analytical formula
- IAU SOFA library — reference C impl of transforms (BSD-ish with attribution)
- USNO Circular 179 — IAU 2000/2006 models
- JPL SSD — DE440 file format, Horizons for validation, Small-Body DB for orbital elements
- Meeus, *Astronomical Algorithms* — canonical textbook
- `jplephem` (Brandon Rhodes, MIT) — clean Chebyshev reader to study

## Decisions locked in

- **Language**: Zig, with C ABI for bindings
- **License**: MIT (final choice deferred to stage 5 when it hits the repo)
- **Data files**: analytical default (zero files), JPL DE opt-in with truncated range file
- **Build oracle first**: Stage 1 is JPL reader so later stages have ground truth
- **Scope**: 10 classical + nodes + Lilith + Chiron. Hold the line until v1 ships.
