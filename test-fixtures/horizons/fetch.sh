#!/usr/bin/env bash
# Fetch JPL Horizons state vectors for a grid of JDs and build a JSON fixture.
#
# Queries three bodies:
#   Sun (10) relative to SSB (500@0)           — "sun_ssb"
#   Earth-Moon Barycenter (3) relative to SSB  — "emb_ssb"
#   Moon (301) relative to Earth (500@399)     — "moon_geo"
#
# Output: horizons.json with {"samples": [{"jd": ..., "body": ..., "pos": [x,y,z], "vel": [vx,vy,vz]}, ...]}
#
# Re-run whenever you want to regenerate the fixture. Network required.

set -euo pipefail
cd "$(dirname "$0")"

# Grid: 21 dates across 1800..2200 (roughly 20-year spacing),
# offset from round thousands so none land on a record boundary.
JDS=(
  2378497.0  # 1800-01-04.5  TDB
  2385802.0  # 1820-01-02.5
  2393108.0  # 1840-01-03.5
  2400414.0  # 1860-01-03.5
  2407720.0  # 1880-01-04.5
  2415026.0  # 1900-01-04.5
  2422332.0  # 1920-01-04.5
  2429638.0  # 1940-01-04.5
  2436944.0  # 1960-01-04.5
  2444250.0  # 1980-01-04.5
  2451545.0  # J2000.0 (2000-01-01.5)
  2458849.0  # 2019-12-31.5
  2466155.0  # 2039-12-31.5
  2473461.0  # 2059-12-31.5
  2480767.0  # 2079-12-31.5
  2488073.0  # 2099-12-31.5
  2495379.0  # 2119-12-31.5
  2502685.0  # 2139-12-31.5
  2509991.0  # 2159-12-31.5
  2517297.0  # 2179-12-31.5
  2524603.0  # 2199-12-30.5
)

# Comma-separated TLIST.
TLIST=$(IFS=, ; echo "${JDS[*]}")

fetch_body() {
  local command="$1"
  local center="$2"
  local out="$3"
  curl -sfG 'https://ssd.jpl.nasa.gov/api/horizons.api' \
    --data-urlencode "format=text" \
    --data-urlencode "COMMAND='${command}'" \
    --data-urlencode "OBJ_DATA='NO'" \
    --data-urlencode "MAKE_EPHEM='YES'" \
    --data-urlencode "EPHEM_TYPE='VECTORS'" \
    --data-urlencode "CENTER='${center}'" \
    --data-urlencode "TLIST=${TLIST}" \
    --data-urlencode "OUT_UNITS='KM-D'" \
    --data-urlencode "REF_PLANE='FRAME'" \
    --data-urlencode "REF_SYSTEM='ICRF'" \
    --data-urlencode "VEC_TABLE='2'" \
    --data-urlencode "VEC_LABELS='NO'" \
    --data-urlencode "CSV_FORMAT='YES'" \
    > "${out}"
}

fetch_body "10"  "500@0"   sun_ssb.raw
fetch_body "3"   "500@0"   emb_ssb.raw
fetch_body "301" "500@399" moon_geo.raw

python3 build_json.py
echo "wrote horizons.json"
