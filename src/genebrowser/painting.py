"""Chromosome painting: which world region each stretch of your DNA most resembles.

Method: the chromosome is cut into windows of WINDOW markers. For each window and each region,
the genotypes are scored under that region's allele frequencies assuming Hardy-Weinberg
proportions, and the scores are turned into probabilities with an equal prior. A window is
labelled only when its best region clears MIN_POST; otherwise it is left unlabelled.

Two honest limits, both shown on the page:

  * Consumer files are unphased, so a window gets one label for both copies. A window that is
    European on one copy and East Asian on the other is reported as whichever fits better, not
    as one of each. Real chromosome painting uses phased haplotypes.
  * Neighbouring regions inside one continent are far too similar to separate window by window,
    so painting runs at the macro-region level (Europe, East Asia, Sub-Saharan Africa, ...).
    scripts/build_regions.py measures how often a held-out reference person's windows land in
    their own macro region, and that figure is carried in the panel and shown with the result.
"""

from __future__ import annotations

import math

from .genomeref import LENGTHS
from .regions import MACRO_NAMES, REGIONS, panel

# Window size is a trade-off measured on this user's file and on held-out reference people:
# 50 markers leaves three quarters of windows below the confidence bar, while 150 labels about
# three quarters of them with a median confidence of 0.95. Resolution is roughly 40 Mb, which is
# why the page calls this a broad sketch.
WINDOW = 150       # markers per window
MIN_MARKERS = 75   # a short trailing window is merged into the one before it
MIN_POST = 0.80    # below this the window is left unlabelled
EPS = 0.002


def _macro_frequencies(p: dict) -> tuple[list[str], list[list[float]]]:
    """Average each macro region's member regions, weighted by how many people they hold."""
    regions = p["regions"]
    sizes = p.get("sizes", {})
    macros = [m for m in MACRO_NAMES if any(REGIONS[c][1] == m for c in regions)]
    cols: list[list[int]] = []
    weights: list[list[float]] = []
    for m in macros:
        idx = [i for i, c in enumerate(regions) if REGIONS[c][1] == m]
        cols.append(idx)
        w = [float(sizes.get(regions[i], 1)) for i in idx]
        total = sum(w) or 1.0
        weights.append([x / total for x in w])
    out = []
    for row in p["freqs"]:
        out.append([min(1 - EPS, max(EPS, sum(row[i] * w for i, w in zip(idx, ws))))
                    for idx, ws in zip(cols, weights)])
    return macros, out


def paint(genome) -> dict | None:
    p = panel()
    if not p:
        return None
    macros, freqs = _macro_frequencies(p)
    by_chrom: dict[str, list[tuple[int, int, list[float]]]] = {}
    for (rs, chrom, pos, a1, a2, _score), f in zip(p["snps"], freqs):
        if chrom not in LENGTHS or not chrom.isdigit():
            continue
        c = genome.get(rs)
        if c is None or not c.is_snv or len(c.alleles) != 2 or not set(c.alleles) <= {a1, a2}:
            continue
        by_chrom.setdefault(chrom, []).append((pos, c.alleles.count(a1), f))

    segments = []
    used = 0
    for chrom in sorted(by_chrom, key=int):
        rows = sorted(by_chrom[chrom])
        used += len(rows)
        starts = list(range(0, len(rows), WINDOW))
        if len(starts) > 1 and len(rows) - starts[-1] < MIN_MARKERS:
            starts.pop()
        for n, i in enumerate(starts):
            chunk = rows[i:i + WINDOW] if n < len(starts) - 1 else rows[i:]
            if len(chunk) < MIN_MARKERS:
                continue
            ll = [0.0] * len(macros)
            for _pos, g, f in chunk:
                for k in range(len(macros)):
                    fk = f[k]
                    ll[k] += (math.log(fk) * 2 if g == 2 else
                              math.log(1 - fk) * 2 if g == 0 else
                              math.log(2 * fk * (1 - fk)))
            top = max(ll)
            exp = [math.exp(x - top) for x in ll]
            total = sum(exp)
            post = [x / total for x in exp]
            best = max(range(len(macros)), key=lambda k: post[k])
            segments.append({
                "chrom": chrom, "start": chunk[0][0], "end": chunk[-1][0], "markers": len(chunk),
                "region": macros[best] if post[best] >= MIN_POST else None,
                "confidence": round(post[best], 3),
                "runner_up": macros[sorted(range(len(macros)), key=lambda k: -post[k])[1]],
            })
    if not segments:
        return None
    totals: dict[str, int] = {}
    for s in segments:
        if s["region"]:
            totals[s["region"]] = totals.get(s["region"], 0) + 1
    labelled = sum(totals.values())
    return {
        "segments": segments,
        "macros": macros,
        "macro_names": MACRO_NAMES,
        "window": WINDOW,
        "min_confidence": MIN_POST,
        "markers": used,
        "share": {m: round(n / labelled, 4) for m, n in sorted(totals.items(), key=lambda kv: -kv[1])} if labelled else {},
        "unlabelled": len(segments) - labelled,
        "lengths": {ch: LENGTHS[ch] for ch in sorted(by_chrom, key=int)},
        "validation": (p.get("validation") or {}).get("painting"),
    }
