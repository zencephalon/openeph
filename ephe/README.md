# `ephe/` — Ephemeris data files

Large binary data lives here. **Nothing in this directory except this README
and `.gitkeep` is tracked in git** (see `.gitignore`).

## DE440 — JPL Development Ephemeris

openeph's JPL backend reads the traditional little-endian binary DE format
("Linux" distribution). Download once:

```sh
curl -fL -o ephe/linux_p1550p2650.440 \
  https://ssd.jpl.nasa.gov/ftp/eph/planets/Linux/de440/linux_p1550p2650.440
```

| file                        | size  | JD range      | year range    | sha-256 (first 12) |
|-----------------------------|-------|---------------|---------------|--------------------|
| `linux_p1550p2650.440`      | ~98M  | 2287184.5 – 2688976.5 | 1549-12-21 – 2650-01-25 | `29915576d0a6` |

DE440 covers 1550–2650 CE. For v1 our validated target range is 1800–2200
(covers all living humans and any realistic natal work). We do not currently
ship a truncated range file; if disk cost matters, users can produce one with
JPL's `asc2eph` from the ASCII data files.

Tests that depend on this file are gated behind its presence — absence
degrades to skipped tests, not build failure.

## Provenance note

All data here originates with publicly distributed JPL sources. DE440 itself
is in the public domain. See `IMPLEMENTATION_PLAN.md` → "Key references" for
the science-paper citations.
