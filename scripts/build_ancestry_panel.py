"""Build the ancestry reference panel (maintainer tool).

1. Sample candidate SNPs from the public GWAS Catalog rsID list (markers that genotyping
   chips tend to carry). No personal data is involved.
2. Fetch 1000 Genomes phase 3 allele frequencies for all 26 populations from the Ensembl
   GRCh37 REST API, 200 SNPs per request.
3. Keep biallelic, non-palindromic SNPs; score how well each separates continental groups;
   keep the most informative for every pair of groups, thinned to one per 200 kb.
4. Also store population frequencies for every curated trait SNP (variant-by-population view).

Writes src/genebrowser/data/ancestry_panel.json.

    python scripts/build_ancestry_panel.py [n_candidates]
"""

from __future__ import annotations

import hashlib
import json
import random
import sys
import time
import urllib.error
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from datetime import date
from itertools import combinations
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from genebrowser import store
from genebrowser.curated import load_traits

API = "https://grch37.rest.ensembl.org/variation/homo_sapiens?pops=1"
OUT = ROOT / "src" / "genebrowser" / "data" / "ancestry_panel.json"
CACHE = ROOT / ".proxy_cache" / "pops"
POPS = ["YRI", "LWK", "GWD", "MSL", "ESN", "ASW", "ACB",
        "CEU", "TSI", "FIN", "GBR", "IBS",
        "CHB", "JPT", "CHS", "CDX", "KHV",
        "MXL", "PUR", "CLM", "PEL",
        "GIH", "PJL", "BEB", "STU", "ITU"]
GROUPS = {"AFR": ["YRI", "LWK", "GWD", "MSL", "ESN"], "EUR": ["CEU", "TSI", "FIN", "GBR", "IBS"],
          "EAS": ["CHB", "JPT", "CHS", "CDX", "KHV"], "SAS": ["GIH", "PJL", "BEB", "STU", "ITU"],
          "AMR_PEL": ["PEL"]}
PER_PAIR = 2000
THIN_BP = 50_000


def fetch_batch(ids: list[str]) -> dict:
    key = CACHE / (hashlib.sha1(",".join(ids).encode()).hexdigest() + ".json")
    if key.exists():
        return json.loads(key.read_text())
    body = json.dumps({"ids": ids}).encode()
    for attempt in range(5):
        try:
            req = urllib.request.Request(API, data=body, headers={
                "Content-Type": "application/json", "Accept": "application/json",
                "User-Agent": "gene-browser-panel-builder"})
            with urllib.request.urlopen(req, timeout=120) as r:
                data = json.loads(r.read())
            # keep only what we need, to keep the cache small
            slim = {}
            for rs, v in data.items():
                if not v.get("mappings"):
                    continue
                m = v["mappings"][0]
                slim[rs] = {"chrom": m["seq_region_name"], "pos": m["start"], "alleles": m["allele_string"],
                            "pops": [(p["population"].split(":")[-1], p["allele"], p["frequency"])
                                     for p in v.get("populations", [])
                                     if p["population"].startswith("1000GENOMES:phase_3:")]}
            key.write_text(json.dumps(slim))
            time.sleep(0.5)
            return slim
        except urllib.error.HTTPError as e:
            time.sleep(float(e.headers.get("Retry-After", 2 ** attempt)) if e.code == 429 else 2 ** attempt)
        except (urllib.error.URLError, TimeoutError):
            time.sleep(2 ** attempt)
    return {}


def to_record(rs: str, v: dict, strict: bool = True):
    """(chrom, pos, ref, alt, [alt freq per POPS]) for clean biallelic SNVs, else None.

    strict=False (frequency display only, never genotype matching) allows palindromic SNPs
    and the X chromosome."""
    alleles = {a for _p, a, _f in v["pops"]}
    if len(alleles) != 2 or not alleles <= set("ACGT"):
        return None
    if strict and alleles in ({"A", "T"}, {"C", "G"}):
        return None  # palindromic: strand can't be checked
    ref = v["alleles"].split("/")[0]
    if ref not in alleles:
        return None
    alt = (alleles - {ref}).pop()
    freq = {}
    for p, a, f in v["pops"]:
        if a == alt:
            freq[p] = f
        elif p not in freq:
            freq.setdefault(p, None)
    row = []
    for p in POPS:
        f = freq.get(p)
        if f is None:
            # population listed only with the ref allele -> alt frequency 0; absent -> unusable
            if not any(pp == p for pp, _a, _f in v["pops"]):
                return None
            f = 0.0
        row.append(round(f, 4))
    if v["chrom"] not in [str(i) for i in range(1, 23)] + ([] if strict else ["X"]):
        return None
    return v["chrom"], int(v["pos"]), ref, alt, row


def main() -> None:
    n_cand = int(sys.argv[1]) if len(sys.argv) > 1 else 12000
    CACHE.mkdir(parents=True, exist_ok=True)
    con = store.connect()
    all_ids = sorted({r[0] for r in con.execute("SELECT DISTINCT rsid FROM gwas")})
    random.Random(42).shuffle(all_ids)
    cands = all_ids[:n_cand]
    # Curated trait SNPs + extra SNPs used by the "selection stories" map layer.
    extra = ["rs3827760", "rs2814778", "rs73885319", "rs12913832", "rs17822931"]
    curated = sorted({rs for t in load_traits(include_user=False) for rs in t.rsids} | set(extra))
    print(f"{len(all_ids):,} GWAS rsIDs; sampling {len(cands):,} candidates + {len(curated)} curated")

    records, curated_out = {}, {}
    batches = [cands[i:i + 200] for i in range(0, len(cands), 200)] + [curated]
    curated_set = set(curated)
    with ThreadPoolExecutor(max_workers=4) as pool:  # Ensembl allows 15 requests/second
        for i, data in enumerate(pool.map(fetch_batch, batches), 1):
            for rs, v in data.items():
                if rs in curated_set:
                    rec = to_record(rs, v, strict=False)
                    if rec:
                        curated_out[rs] = rec
                else:
                    rec = to_record(rs, v)
                    if rec:
                        records[rs] = rec
            print(f"  batch {i}/{len(batches)}: {len(records):,} usable", flush=True)

    idx = {p: i for i, p in enumerate(POPS)}
    def group_freq(row, g):
        return sum(row[idx[p]] for p in GROUPS[g]) / len(GROUPS[g])

    chosen = set()
    for a, b in combinations(GROUPS, 2):
        ranked = sorted(records.items(), key=lambda kv: -abs(group_freq(kv[1][4], a) - group_freq(kv[1][4], b)))
        chosen.update(rs for rs, _ in ranked[:PER_PAIR])
    # thin by position
    kept, last = [], {}
    for rs in sorted(chosen, key=lambda r: (int(records[r][0]), records[r][1])):
        ch, pos = records[rs][0], records[rs][1]
        if ch in last and pos - last[ch] < THIN_BP:
            continue
        last[ch] = pos
        kept.append(rs)
    print(f"panel: {len(kept):,} ancestry-informative SNPs")

    OUT.write_text(json.dumps({
        "_meta": {"source": "1000 Genomes phase 3 via Ensembl GRCh37 REST", "built": date.today().isoformat(),
                  "candidates": len(cands), "selection": f"top {PER_PAIR} per continental pair, thinned {THIN_BP} bp",
                  "note": "freqs are ALT allele frequencies in the order of 'pops'"},
        "pops": POPS,
        "snps": [[rs, *records[rs]] for rs in kept],
        "curated": [[rs, *rec] for rs, rec in sorted(curated_out.items())],
    }, separators=(",", ":")))
    print(f"wrote {OUT} ({OUT.stat().st_size / 1e6:.1f} MB)")


if __name__ == "__main__":
    main()
