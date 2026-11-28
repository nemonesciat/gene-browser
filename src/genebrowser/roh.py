"""Runs of homozygosity (ROH): long stretches where both copies of your DNA are identical.

Method: the sliding-window scan of PLINK 1.9 ``--homozyg`` with its default settings, the most
widely used approach for SNP-array data (Purcell et al. 2007; Chang et al. 2015):

  * windows of 50 SNPs slide along each autosome; a window is "homozygous" if it has at most
    1 heterozygous and 5 missing calls;
  * a SNP is inside a run if at least 5% of the windows covering it are homozygous;
  * runs are split at gaps over 1 Mb and kept if they span at least 1 Mb, contain at least
    100 SNPs and average at most one SNP per 50 kb.

Interpretation (Ceballos et al. 2018, Nat Rev Genet 19:220; McQuillan et al. 2008, AJHG 83:359):
short runs (1-4 Mb) are pieces of very old shared ancestry that every population carries, more
so in historically small or isolated ones. Long runs (over ~8-10 Mb) come from a recent common
ancestor of your two parents, because recombination hasn't had time to break them up.
"""

from __future__ import annotations

from .genomeref import LENGTHS

WINDOW = 50
MAX_HET = 1
MAX_MISS = 5
HIT = 0.05
MIN_KB = 1000
MIN_SNPS = 100
MAX_KB_PER_SNP = 50
MAX_GAP_KB = 1000

CLASSES = [(1, 2), (2, 4), (4, 8), (8, 16), (16, None)]  # Mb
# Expected share of the autosomes in ROH for the child of related parents (F = coefficient of
# inbreeding). Real values scatter widely around these (Mendelian sampling).
REFERENCE_F = [
    ("Second cousins", 1 / 64),
    ("First cousins once removed", 1 / 32),
    ("First cousins", 1 / 16),
    ("Double first cousins / half-siblings", 1 / 8),
]


def _state(c) -> int:
    """0 homozygous, 1 heterozygous, 2 missing."""
    if c is None or not c.is_snv or len(c.alleles) != 2:
        return 2
    return 0 if c.alleles[0] == c.alleles[1] else 1


def _scan_chrom(pos: list[int], state: list[int]) -> list[tuple[int, int]]:
    n = len(pos)
    if n < WINDOW:
        return []
    het = [0] * (n + 1)
    miss = [0] * (n + 1)
    for i, s in enumerate(state):
        het[i + 1] = het[i] + (s == 1)
        miss[i + 1] = miss[i] + (s == 2)
    nwin = n - WINDOW + 1
    homwin = [0] * (nwin + 1)  # prefix count of homozygous windows
    for w in range(nwin):
        ok = het[w + WINDOW] - het[w] <= MAX_HET and miss[w + WINDOW] - miss[w] <= MAX_MISS
        homwin[w + 1] = homwin[w] + ok
    inside = []
    for i in range(n):
        lo, hi = max(0, i - WINDOW + 1), min(i, nwin - 1)
        covering = hi - lo + 1
        inside.append(covering > 0 and (homwin[hi + 1] - homwin[lo]) / covering >= HIT)
    runs = []
    i = 0
    while i < n:
        if not inside[i]:
            i += 1
            continue
        j = i
        while j + 1 < n and inside[j + 1] and pos[j + 1] - pos[j] <= MAX_GAP_KB * 1000:
            j += 1
        runs.append((i, j))
        i = j + 1
    return runs


def detect(genome) -> dict:
    by_chrom: dict[str, list] = {}
    for c in genome.calls.values():
        if c.chrom in LENGTHS and c.chrom.isdigit() and c.pos > 0:
            by_chrom.setdefault(c.chrom, []).append(c)
    segments = []
    covered = 0
    for ch in sorted(by_chrom, key=int):
        calls = sorted(by_chrom[ch], key=lambda c: c.pos)
        pos = [c.pos for c in calls]
        state = [_state(c) for c in calls]
        covered += pos[-1] - pos[0]
        for i, j in _scan_chrom(pos, state):
            called = [k for k in range(i, j + 1) if state[k] != 2]
            while called and state[called[0]] == 1:  # a run starts and ends on homozygous calls
                called.pop(0)
            while called and state[called[-1]] == 1:
                called.pop()
            if not called:
                continue
            a, b = pos[called[0]], pos[called[-1]]
            kb = (b - a) / 1000
            nsnp = len(called)
            if kb >= MIN_KB and nsnp >= MIN_SNPS and kb / nsnp <= MAX_KB_PER_SNP:
                segments.append({"chrom": ch, "start": a, "end": b, "mb": round(kb / 1000, 2), "snps": nsnp})
    total = sum(s["mb"] for s in segments)
    classes = []
    for lo, hi in CLASSES:
        sel = [s for s in segments if s["mb"] >= lo and (hi is None or s["mb"] < hi)]
        classes.append({"lo": lo, "hi": hi, "count": len(sel), "mb": round(sum(s["mb"] for s in sel), 1)})
    long_mb = sum(s["mb"] for s in segments if s["mb"] >= 8)
    genome_mb = covered / 1e6
    return {
        "segments": segments,
        "total_mb": round(total, 1),
        "count": len(segments),
        "long_mb": round(long_mb, 1),
        "froh": round(total / genome_mb, 4) if genome_mb else 0.0,
        "froh_long": round(long_mb / genome_mb, 4) if genome_mb else 0.0,
        "genome_mb": round(genome_mb),
        "classes": classes,
        "reference": [{"label": lbl, "f": f, "mb": round(f * genome_mb)} for lbl, f in REFERENCE_F],
        "lengths": {ch: LENGTHS[ch] for ch in sorted(by_chrom, key=int)},
        "settings": {"window": WINDOW, "max_het": MAX_HET, "max_missing": MAX_MISS, "min_kb": MIN_KB,
                     "min_snps": MIN_SNPS, "max_kb_per_snp": MAX_KB_PER_SNP, "max_gap_kb": MAX_GAP_KB},
    }
