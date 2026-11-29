"""Build the ancient-lineage table (maintainer tool).

Source: Allen Ancient DNA Resource v66 (Harvard Dataverse doi:10.7910/DVN/FFIDCW, CC0), the
annotation file only — no genotypes are used or redistributed here. For every ancient
individual that passed AADR's own quality assessment and has a published maternal or paternal
haplogroup, this keeps where and when they lived, which archaeological group they belong to,
and those two haplogroups.

Writes src/genebrowser/data/ancient_lineages.json.gz.
"""

from __future__ import annotations

import csv
import gzip
import json
from datetime import date
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
# Deliberately not imported from build_regions: that module needs numpy, and this one only
# reads a text file.
CACHE = ROOT / ".proxy_cache" / "aadr"
PASS = {"Pass", "PROVISIONAL_PASS", "MERGE_PASS"}

OUT = ROOT / "src" / "genebrowser" / "data" / "ancient_lineages.json.gz"
MIN_BP = 150          # anything more recent is a present-day or near-modern sample
MISSING = {"..", "n/a", "na", "", "..;", "-"}


def clean(value: str) -> str:
    v = (value or "").strip()
    # Check for absence BEFORE splitting: females are written "n/a (female)", and splitting
    # that on the slash yields a haplogroup called "n".
    if v.lower().startswith(("n/a", "na", "..", "-")) or v.lower() in MISSING:
        return ""
    # Otherwise strip qualifiers and keep the haplogroup itself
    v = v.split("(")[0].split("/")[0].split(" ")[0].strip()
    return v if len(v) > 1 and v[0].isalpha() else ""


def main() -> None:
    rows = []
    with open(CACHE / "ho.anno", encoding="utf-8", errors="replace") as fh:
        rd = csv.reader(fh, delimiter="\t")
        next(rd)
        for r in rd:
            if r[47] not in PASS:
                continue
            try:
                bp = float(r[10])
                lat, lon = float(r[17]), float(r[18])
            except (ValueError, IndexError):
                continue
            if bp < MIN_BP:
                continue
            mt, y = clean(r[38]), clean(r[35])
            if not mt and not y:
                continue
            rows.append([r[0].split(".")[0], r[14], r[16], round(lat, 2), round(lon, 2),
                         int(bp), mt, y])
    rows.sort(key=lambda x: -x[5])
    OUT.write_bytes(gzip.compress(json.dumps({
        "_meta": {"source": "AADR v66 annotations (doi:10.7910/DVN/FFIDCW, CC0)",
                  "columns": ["id", "group", "country", "lat", "lon", "years_before_present",
                              "mt_haplogroup", "y_haplogroup_isogg"]},
        "built": date.today().isoformat(),
        "people": rows,
    }, separators=(",", ":")).encode(), 9))
    with_mt = sum(1 for r in rows if r[6])
    with_y = sum(1 for r in rows if r[7])
    print(f"{len(rows):,} ancient individuals ({with_mt:,} with a maternal line, "
          f"{with_y:,} with a paternal line); oldest {rows[0][5]:,} years")
    print(f"wrote {OUT} ({OUT.stat().st_size / 1e6:.1f} MB)")


if __name__ == "__main__":
    main()
