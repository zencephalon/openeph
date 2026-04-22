#!/usr/bin/env python3
"""Parse Horizons CSV VECTORS output into a fixture JSON."""
import json
import pathlib
import re
import sys


def parse_raw(path: pathlib.Path) -> list[dict]:
    text = path.read_text()
    # Rows live between $$SOE and $$EOE. Format: JDTDB, Calendar, X, Y, Z, VX, VY, VZ
    m = re.search(r"\$\$SOE\n(.*?)\n\$\$EOE", text, re.DOTALL)
    if not m:
        raise SystemExit(f"no $$SOE..$$EOE block in {path}")
    rows = []
    for line in m.group(1).strip().splitlines():
        fields = [f.strip() for f in line.rstrip(",").split(",")]
        jd = float(fields[0])
        x, y, z = (float(v) for v in fields[2:5])
        vx, vy, vz = (float(v) for v in fields[5:8])
        rows.append({"jd": jd, "pos": [x, y, z], "vel": [vx, vy, vz]})
    return rows


def main() -> None:
    here = pathlib.Path(__file__).parent
    mapping = {
        "sun_ssb": here / "sun_ssb.raw",
        "emb_ssb": here / "emb_ssb.raw",
        "moon_geo": here / "moon_geo.raw",
    }
    samples = []
    for body, path in mapping.items():
        if not path.exists():
            raise SystemExit(f"missing {path} — run fetch.sh first")
        for row in parse_raw(path):
            samples.append({"body": body, **row})

    # Stable order: sort by (jd, body) so diffs are readable.
    samples.sort(key=lambda s: (s["jd"], s["body"]))

    out = {
        "source": "JPL Horizons API",
        "frame": "ICRF",
        "units": {"position": "km", "velocity": "km/day", "time": "JD TDB"},
        "samples": samples,
    }
    (here / "horizons.json").write_text(json.dumps(out, indent=2) + "\n")


if __name__ == "__main__":
    main()
