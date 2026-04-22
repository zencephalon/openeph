#!/usr/bin/env python3
"""Parse IMCCE's vsop87.chk into a JSON fixture suitable for Zig tests.

vsop87.chk contains published reference values for several VSOP87 variants
at six 100-year-spaced epochs. We extract the VSOP87D entries for planets
Mercury through Neptune.
"""
import json
import pathlib
import re

HERE = pathlib.Path(__file__).parent
SRC = HERE / "vsop87.chk"
OUT = HERE / "reference.json"

HDR_RE = re.compile(r"VSOP87D\s+(\w+)\s+JD(\d+\.\d+)\s")
LBR_RE = re.compile(
    r"l\s+(-?[.\d]+)\s+rad.*?b\s+(-?[.\d]+)\s+rad.*?r\s+(-?[.\d]+)\s+au"
)

text = SRC.read_text().splitlines()

samples = []
i = 0
while i < len(text):
    line = text[i]
    hm = HDR_RE.search(line)
    if not hm:
        i += 1
        continue
    planet = hm.group(1).lower()
    jd = float(hm.group(2))
    # Next line holds l/b/r values.
    vm = LBR_RE.search(text[i + 1])
    if not vm:
        i += 1
        continue
    L = float(vm.group(1))
    B = float(vm.group(2))
    R = float(vm.group(3))
    # Only keep the 8 planets VSOP87D covers. Skip "EMB", "SUN", "SSB" if present.
    if planet in {"mercury", "venus", "earth", "mars", "jupiter", "saturn", "uranus", "neptune"}:
        samples.append({"planet": planet, "jd": jd, "L": L, "B": B, "R": R})
    i += 2

# Sort by (planet, jd) for stable diffs.
samples.sort(key=lambda s: (s["planet"], s["jd"]))

out = {
    "source": "ftp://ftp.imcce.fr/pub/ephem/planets/vsop87/vsop87.chk",
    "variant": "VSOP87D (heliocentric ecliptic, equinox of date)",
    "units": {"L": "rad", "B": "rad", "R": "AU", "jd": "JD TDB"},
    "samples": samples,
}
OUT.write_text(json.dumps(out, indent=2) + "\n")
print(f"{len(samples)} samples → {OUT}")
