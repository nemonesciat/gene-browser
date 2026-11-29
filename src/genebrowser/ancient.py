"""How much of your DNA traces to each of the ancient peoples who formed Europe.

Model: the three ancestral populations described by Haak et al. 2015 (Nature 522:207) and
Lazaridis et al. 2016 (Nature 536:419) — Mesolithic hunter-gatherers, Anatolian early farmers
and Bronze Age steppe herders — plus two ancient outgroups, so ancestry those three cannot
explain has somewhere to go rather than being forced into a European source.

Reference frequencies come from the Allen Ancient DNA Resource (CC0), built by
scripts/build_ancient.py on the same markers the regional panel verified against Ensembl.

What this is not: a formal qpAdm analysis. Published proportions come from f-statistics with
carefully chosen outgroups, which test whether a model fits at all and give standard errors.
This is the same supervised mixture method the origins pages use, so treat the percentages as
approximate. The build checks them against present-day groups whose published answers are
known, and that table is shown on the page.
"""

from __future__ import annotations

import base64
import gzip
import json
import random
from functools import lru_cache
from importlib import resources

from .regions import _em

MAX_SNPS = 9_000
EPS = 0.002


@lru_cache(maxsize=1)
def panel() -> dict | None:
    f = resources.files("genebrowser") / "data" / "ancient_panel.json.gz"
    if not f.is_file():
        return None
    d = json.loads(gzip.decompress(f.read_bytes()).decode("utf-8"))
    raw = base64.b64decode(d.pop("freq"))
    k = len(d["groups"])
    d["freqs"] = [[raw[i * k + j] / 250 for j in range(k)] for i in range(len(d["snps"]))]
    return d


def estimate(genome, bootstraps: int = 5, max_snps: int = MAX_SNPS) -> dict | None:
    p = panel()
    if not p:
        return None
    groups = p["groups"]
    k = len(groups)
    cand = []
    for (rs, _chrom, _pos, a1, a2), f in zip(p["snps"], p["freqs"]):
        c = genome.get(rs)
        if c is None or not c.is_snv or len(c.alleles) != 2 or not set(c.alleles) <= {a1, a2}:
            continue
        cand.append((c.alleles.count(a1), f))
    shared = len(cand)
    if shared < 1000:
        return {"status": "too_few_markers", "markers": shared}
    if shared > max_snps:                       # thin evenly across the genome, never a prefix
        step = shared / max_snps
        cand = [cand[int(i * step)] for i in range(max_snps)]
    obs = []
    for g, f in cand:
        f = [min(1 - EPS, max(EPS, x)) for x in f]
        obs.append((g, f, [1 - x for x in f]))
    q = _em(obs, k)
    rng = random.Random(3)
    boots = []
    for _ in range(bootstraps):
        sample = [obs[rng.randrange(len(obs))] for _ in range(len(obs))]
        boots.append(_em(sample, k, iters=60, tol=1e-5, init=q))

    def ci(i):
        v = sorted(b[i] for b in boots)
        return [round(v[0], 3), round(v[-1], 3)]

    items = [{"code": c, "name": p["names"][c], "description": p["descriptions"][c],
              "share": round(q[i], 4), "range": ci(i), "references": p["sizes"].get(c)}
             for i, c in enumerate(groups)]
    items.sort(key=lambda x: -x["share"])
    return {"status": "ok", "markers": len(obs), "shared": shared, "panel": len(p["snps"]),
            "components": items, "validation": p.get("validation", {}), "built": p.get("built"),
            "model": p.get("_meta", {}).get("model", "")}
