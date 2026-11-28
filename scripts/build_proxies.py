"""Build proxy-SNP data for curated markers from phased 1000 Genomes haplotypes.

Maintainer tool; end users never need to run it. For every rsID used by a curated trait:

1. ask Ensembl's LD endpoint (1000 Genomes phase 3, EUR) for nearby candidates;
2. download phased genotypes of the target and each candidate for all 2,504 samples;
3. compute r^2 and the allele pairing (which proxy allele travels with which target allele)
   per super-population, plus genotype concordance (how often the proxy predicts the exact
   target genotype);
4. keep good proxies and write ``src/genebrowser/data/proxies.json``.

Only public rsIDs are sent to Ensembl. No personal data is involved.

    python scripts/build_proxies.py            # all curated rsIDs
    python scripts/build_proxies.py rs4244285  # just some
"""

from __future__ import annotations

import hashlib
import json
import sys
import time
import urllib.error
import urllib.request
from collections import defaultdict
from datetime import date
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from genebrowser.curated import load_traits

API = "https://grch37.rest.ensembl.org"
PANEL_URL = ("https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/"
             "integrated_call_samples_v3.20130502.ALL.panel")
OUT = ROOT / "src" / "genebrowser" / "data" / "proxies.json"
CACHE = ROOT / ".proxy_cache"  # gitignored
SUPERPOPS = ["EUR", "AFR", "AMR", "EAS", "SAS"]
MIN_R2_EUR = 0.8
MAX_CANDIDATES = 20
KEEP = 20
BASES = set("ACGT")


def get_json(url: str, retries: int = 4):
    key = CACHE / (hashlib.sha1(url.encode()).hexdigest() + ".json")
    if key.exists():
        return json.loads(key.read_text())
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"Content-Type": "application/json",
                                                       "User-Agent": "gene-browser-proxy-builder"})
            with urllib.request.urlopen(req, timeout=60) as r:
                data = json.loads(r.read())
            key.write_text(json.dumps(data))
            time.sleep(0.07)  # stay well under Ensembl's 15 requests/second
            return data
        except urllib.error.HTTPError as e:
            if e.code == 429:
                time.sleep(float(e.headers.get("Retry-After", 2)))
            elif e.code in (400, 404):
                return None
            else:
                time.sleep(2 ** attempt)
        except (urllib.error.URLError, TimeoutError):
            time.sleep(2 ** attempt)
    return None


def load_panel() -> dict[str, str]:
    p = CACHE / "panel.tsv"
    if not p.exists():
        with urllib.request.urlopen(PANEL_URL, timeout=60) as r:
            p.write_bytes(r.read())
    out = {}
    for line in p.read_text().splitlines()[1:]:
        sample, _pop, superpop, *_ = line.split("\t")
        out["1000GENOMES:phase_3:" + sample] = superpop
    return out


def haplotypes(rsid: str):
    """Return (chrom, pos, {sample: (allele_hap1, allele_hap2)}) for a biallelic SNV, else None."""
    d = get_json(f"{API}/variation/human/{rsid}?genotypes=1")
    if not d or not d.get("genotypes") or not d.get("mappings"):
        return None
    m = d["mappings"][0]
    haps, alleles = {}, set()
    for g in d["genotypes"]:
        gt = g["genotype"]
        if "|" not in gt:
            continue  # unphased (or haploid) call
        a, b = gt.split("|")
        if a not in BASES or b not in BASES:
            return None  # indel / odd allele
        haps[g["sample"]] = (a, b)
        alleles.update((a, b))
    if len(alleles) != 2 or len(haps) < 2000:
        return None
    return m["seq_region_name"], int(m["start"]), haps


def ld_stats(t_haps, p_haps, panel):
    """Per super-population r^2, allele pairing and genotype concordance."""
    t_alleles = sorted({a for h in t_haps.values() for a in h})
    p_alleles = sorted({a for h in p_haps.values() for a in h})
    ta, pa = t_alleles[0], p_alleles[0]
    by_pop = defaultdict(list)
    for s, th in t_haps.items():
        if s in p_haps and s in panel:
            by_pop[panel[s]].append((th, p_haps[s]))
    by_pop["ALL"] = [x for v in list(by_pop.values()) for x in v]

    # Allele pairing is decided on all samples, then checked per population.
    def counts(rows):
        n = n_t = n_p = n_tp = 0
        for th, ph in rows:
            for i in (0, 1):
                n += 1
                t1, p1 = th[i] == ta, ph[i] == pa
                n_t += t1
                n_p += p1
                n_tp += t1 and p1
        return n, n_t, n_p, n_tp

    n, n_t, n_p, n_tp = counts(by_pop["ALL"])
    D_all = n_tp / n - (n_t / n) * (n_p / n)
    pairing = {ta: pa, t_alleles[1]: p_alleles[1]} if D_all >= 0 else \
              {ta: p_alleles[1], t_alleles[1]: pa}
    inv = {v: k for k, v in pairing.items()}

    stats = {}
    for pop in SUPERPOPS + ["ALL"]:
        rows = by_pop.get(pop, [])
        if not rows:
            continue
        n, n_t, n_p, n_tp = counts(rows)
        pt, pp = n_t / n, n_p / n
        denom = pt * (1 - pt) * pp * (1 - pp)
        D = n_tp / n - pt * pp
        r2 = (D * D / denom) if denom > 0 else None
        conc = sum(sorted(inv[a] for a in ph) == sorted(th) for th, ph in rows) / len(rows)
        stats[pop] = {"r2": None if r2 is None else round(r2, 3),
                      "concordance": round(conc, 3), "n": len(rows)}
    return pairing, stats


def build(targets: list[str]) -> dict:
    panel = load_panel()
    result = {}
    for i, t in enumerate(targets, 1):
        print(f"[{i}/{len(targets)}] {t}", flush=True)
        th = haplotypes(t)
        if th is None:
            print("   target not biallelic SNV with phased data; skipped")
            continue
        ld = get_json(f"{API}/ld/human/{t}/1000GENOMES:phase_3:EUR?r2=0.5;window_size=500") or []
        cands = sorted(ld, key=lambda x: -float(x["r2"]))[:MAX_CANDIDATES]
        proxies = []
        for c in cands:
            pid = c["variation2"]
            if not pid.startswith("rs") or pid == t:
                continue
            ph = haplotypes(pid)
            if ph is None:
                continue
            pairing, stats = ld_stats(th[2], ph[2], panel)
            eur = stats.get("EUR", {}).get("r2") or 0
            if eur < MIN_R2_EUR:
                continue
            p_alleles = sorted(pairing.values())
            proxies.append({
                "rsid": pid, "chrom": ph[0], "pos": ph[1],
                "pairing": pairing,  # target allele -> proxy allele
                "palindromic": set(p_alleles) in ({"A", "T"}, {"C", "G"}),
                "stats": stats,
            })
        # Prefer proxies that hold up in every population, not just Europeans.
        proxies.sort(key=lambda p: (p["palindromic"],
                                    -min(s["r2"] or 0 for s in p["stats"].values()),
                                    -(p["stats"]["ALL"]["r2"] or 0)))
        result[t] = {"chrom": th[0], "pos": th[1], "proxies": proxies[:KEEP]}
        best = proxies[0] if proxies else None
        print(f"   {len(proxies)} proxies" + (f"; best {best['rsid']} r2(EUR)={best['stats']['EUR']['r2']}" if best else ""))
    return result


def main() -> None:
    CACHE.mkdir(exist_ok=True)
    targets = sys.argv[1:] or sorted({rs for t in load_traits() for rs in t.rsids})
    data = {
        "_meta": {
            "source": "1000 Genomes phase 3 phased genotypes via Ensembl GRCh37 REST API",
            "built": date.today().isoformat(),
            "min_r2_EUR": MIN_R2_EUR,
            "note": "pairing maps each target allele to the proxy allele on the same haplotype "
                    "(forward strand). r2/concordance are per 1000 Genomes super-population.",
        },
    }
    if OUT.exists() and len(sys.argv) > 1:
        data.update({k: v for k, v in json.loads(OUT.read_text()).items() if k != "_meta"})
    data.update(build(targets))
    OUT.write_text(json.dumps(data, indent=1, sort_keys=True) + "\n")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
