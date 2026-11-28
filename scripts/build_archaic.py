"""Build the archaic-allele panel (maintainer tool).

Source: Browning et al. 2018 (Cell), "Analysis of human sequence data reveals two pulses of
archaic Denisovan admixture" - Sprime results for 1000 Genomes non-African populations and SGDP
Papuans, Mendeley Data doi:10.17632/y7hyt83vxr.1, CC BY 4.0.

For each introgressed segment we keep up to TAGS_PER_SEGMENT SNPs whose putatively archaic
allele matches the Neanderthal (or Denisovan) genome, preferring SNPs that appear in the GWAS
Catalog (a proxy for "carried by genotyping chips"). Then 1000 Genomes frequencies of the
archaic allele are fetched per continental group (Ensembl), so a user's count of archaic
alleles can be compared with typical people from each group.

Writes src/genebrowser/data/archaic_panel.json.
"""

from __future__ import annotations

import io
import json
import sys
import tarfile
import urllib.request
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from datetime import date
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

from build_ancestry_panel import CACHE, fetch_batch

from genebrowser import store

API = "https://data.mendeley.com/public-api/datasets/y7hyt83vxr/files?folder_id=root&version=1"
POPS = ["CEU", "GBR", "CHB", "JPT", "PJL", "GIH", "PEL", "MXL", "Papuans"]
TAGS_PER_SEGMENT = 5
OUT = ROOT / "src" / "genebrowser" / "data" / "archaic_panel.json"
GROUPS = {"AFR": ["YRI", "LWK", "GWD", "MSL", "ESN"], "EUR": ["CEU", "TSI", "FIN", "GBR", "IBS"],
          "EAS": ["CHB", "JPT", "CHS", "CDX", "KHV"], "SAS": ["GIH", "PJL", "BEB", "STU", "ITU"],
          "AMR": ["MXL", "PUR", "CLM", "PEL"]}


def _req(url: str) -> urllib.request.Request:
    return urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 (gene-browser archaic panel builder)"})


def files() -> dict[str, str]:
    with urllib.request.urlopen(_req(API), timeout=60) as r:
        listing = json.loads(r.read())
    return {f["filename"].split("_")[0]: f["content_details"]["download_url"]
            for f in listing if f["filename"].endswith("_sprime_results.tar.gz")}


def read_pop(url: str, pop: str):
    cache = CACHE / f"sprime_{pop}.tar.gz"
    if not cache.exists():
        with urllib.request.urlopen(_req(url), timeout=300) as r:
            cache.write_bytes(r.read())
    with tarfile.open(fileobj=io.BytesIO(cache.read_bytes())) as tf:
        for m in tf.getmembers():
            if not m.isfile():
                continue
            for line in tf.extractfile(m).read().decode().splitlines():
                p = line.split("\t")
                if len(p) < 10 or p[0] == "CHROM":
                    continue
                yield p


def main() -> None:
    CACHE.mkdir(parents=True, exist_ok=True)
    con = store.connect()
    gwas_rs = {r[0] for r in con.execute("SELECT DISTINCT rsid FROM gwas")}
    urls = files()
    sites: dict[str, dict] = {}
    for pop in POPS:
        if pop not in urls:
            continue
        by_seg: dict[str, list] = defaultdict(list)
        for chrom, pos, rsid, ref, alt, seg, allele, score, nmatch, dmatch in read_pop(urls[pop], pop):
            if not rsid.startswith("rs") or len(ref) != 1 or len(alt) != 1:
                continue
            kind = "N" if nmatch == "match" else "D" if dmatch == "match" else None
            if kind is None:
                continue
            by_seg[f"{pop}:{chrom}:{seg}"].append((rsid in gwas_rs, rsid, chrom, int(pos), ref, alt,
                                                   alt if allele == "1" else ref, kind))
        for seg, rows in by_seg.items():
            rows.sort(key=lambda r: not r[0])  # GWAS-Catalog SNPs first
            for _g, rsid, chrom, pos, ref, alt, arch, kind in rows[:TAGS_PER_SEGMENT]:
                s = sites.setdefault(rsid, {"chrom": chrom, "pos": pos, "ref": ref, "alt": alt,
                                            "archaic": arch, "kind": kind, "found_in": set()})
                s["found_in"].add(pop)
                if kind == "D":
                    s["kind"] = "D" if s["kind"] == "D" else s["kind"]
        print(f"{pop}: {len(by_seg)} segments; {len(sites):,} tag sites so far", flush=True)

    ids = sorted(sites)
    batches = [ids[i:i + 200] for i in range(0, len(ids), 200)]
    freqs: dict[str, dict] = {}
    with ThreadPoolExecutor(max_workers=4) as pool:
        for i, data in enumerate(pool.map(fetch_batch, batches), 1):
            for rs, v in data.items():
                if rs not in sites:  # Ensembl may answer with a merged/synonym ID
                    continue
                f = defaultdict(lambda: 0.0)
                seen = set()
                for p, a, fr in v["pops"]:
                    seen.add(p)
                    if a == sites[rs]["archaic"]:
                        f[p] = fr
                if not all(p in seen for g in GROUPS.values() for p in g):
                    continue
                freqs[rs] = {g: round(sum(f[p] for p in m) / len(m), 4) for g, m in GROUPS.items()}
            print(f"  freq batch {i}/{len(batches)}: {len(freqs):,}", flush=True)

    rows = []
    for rs in ids:
        if rs not in freqs:
            continue
        s = sites[rs]
        rows.append([rs, s["chrom"], s["pos"], s["archaic"], s["ref"] if s["archaic"] == s["alt"] else s["alt"],
                     s["kind"], sorted(s["found_in"]), freqs[rs]])
    OUT.write_text(json.dumps({
        "_meta": {"source": "Browning et al. 2018 Cell; Sprime results, Mendeley doi:10.17632/y7hyt83vxr.1 (CC BY 4.0); "
                            "frequencies: 1000 Genomes phase 3 via Ensembl",
                  "built": date.today().isoformat(), "tags_per_segment": TAGS_PER_SEGMENT,
                  "columns": ["rsid", "chrom", "pos", "archaic_allele", "other_allele", "N=Neanderthal match/D=Denisovan only",
                              "populations where introgressed", "archaic allele frequency by group"]},
        "sites": rows}, separators=(",", ":")))
    print(f"wrote {OUT} with {len(rows):,} sites ({OUT.stat().st_size / 1e6:.1f} MB)")


if __name__ == "__main__":
    main()
