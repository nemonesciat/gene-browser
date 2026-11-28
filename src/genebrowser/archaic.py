"""Archaic (Neanderthal / Denisovan) alleles: how many you carry compared with typical people.

Panel: tag SNPs inside introgressed segments found by Sprime (Browning et al. 2018, Cell 173:53;
results on Mendeley Data, doi:10.17632/y7hyt83vxr.1, CC BY 4.0), with the archaic allele's
frequency in each 1000 Genomes continental group. Built by scripts/build_archaic.py.

What the number means: a count of archaic-matching alleles at the tag SNPs your chip tested,
placed on the distribution expected for a typical member of each group (from allele frequencies,
assuming Hardy-Weinberg). Tags in the same introgressed segment are inherited together, so they
are grouped into blocks and treated as fully linked within a block, which gives a deliberately
wide (conservative) spread.

The "approximate share of your genome" is a scaled estimate, not a measurement: your count
relative to the group average, times that group's published average archaic share.
"""

from __future__ import annotations

import json
import math
from functools import lru_cache
from importlib import resources

BLOCK_BP = 100_000
MIN_EXPECTED = 10  # below this, scaling a count to a genome share is meaningless
# Approximate published averages (% of genome). Neanderthal: Prüfer et al. 2017 Science,
# Chen et al. 2020 Cell (Africans ~0.3-0.5% from back-migration). Denisovan: Sankararaman et al. 2016.
TYPICAL = {
    "N": {"EUR": 1.8, "EAS": 2.1, "SAS": 1.9, "AMR": 1.7, "AFR": 0.4},
    "D": {"EUR": 0.02, "EAS": 0.1, "SAS": 0.1, "AMR": 0.06, "AFR": 0.0},
}
GROUP_NAMES = {"AFR": "African", "EUR": "European", "EAS": "East Asian", "SAS": "South Asian", "AMR": "Latin American"}
CITATION = ("Introgressed segments: Browning et al. 2018, Cell 173:53 (Sprime; Mendeley Data "
            "doi:10.17632/y7hyt83vxr.1, CC BY 4.0). Frequencies: 1000 Genomes phase 3.")


@lru_cache(maxsize=1)
def panel() -> dict | None:
    try:
        return json.loads(resources.files("genebrowser.data").joinpath("archaic_panel.json").read_text(encoding="utf-8"))
    except (FileNotFoundError, OSError):
        return None


def _phi(z: float) -> float:
    return 0.5 * (1 + math.erf(z / math.sqrt(2)))


def compute(genome, gwas_by_rsid: dict[str, list[str]] | None = None) -> dict | None:
    p = panel()
    if not p:
        return None
    sites = p["sites"]
    groups = list(GROUP_NAMES)
    out = {}
    carried = []
    for kind in ("N", "D"):
        count = tested = 0
        # per block: user count and, per group, summed mean and summed sd (full LD within block)
        blocks: dict[tuple, dict] = {}
        for rs, chrom, pos, arch, other, k, found_in, freqs in sites:
            if k != kind:
                continue
            c = genome.get(rs)
            if c is None or not c.is_snv or len(c.alleles) != 2 or not set(c.alleles) <= {arch, other}:
                continue
            n = c.alleles.count(arch)
            tested += 1
            count += n
            b = blocks.setdefault((chrom, pos // BLOCK_BP), {g: [0.0, 0.0] for g in groups})
            for g in groups:
                f = freqs.get(g, 0.0)
                b[g][0] += 2 * f
                b[g][1] += math.sqrt(2 * f * (1 - f))
            if n and gwas_by_rsid and rs in gwas_by_rsid:
                carried.append({"rsid": rs, "kind": kind, "copies": n, "traits": gwas_by_rsid[rs][:4],
                                "found_in": found_in})
        if not tested:
            continue
        comp = {}
        for g in groups:
            mean = sum(b[g][0] for b in blocks.values())
            sd = math.sqrt(sum(b[g][1] ** 2 for b in blocks.values())) or 1.0
            z = (count - mean) / sd
            comp[g] = {"expected": round(mean, 1), "sd": round(sd, 1), "z": round(z, 2),
                       "percentile": round(100 * _phi(z), 1),
                       "approx_percent": round(TYPICAL[kind][g] * count / mean, 2) if mean >= MIN_EXPECTED else None}
        out[kind] = {"count": count, "tested": tested, "blocks": len(blocks), "groups": comp}
    if not out:
        return None
    return {"results": out, "group_names": GROUP_NAMES, "typical": TYPICAL, "carried_gwas": carried[:60],
            "citation": CITATION, "built": p.get("_meta", {}).get("built")}
