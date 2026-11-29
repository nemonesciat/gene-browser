"""Compare two DNA files to see whether, and how, two people are related.

Both files stay on this computer. The second file is read into memory, compared, and dropped:
it is never written to disk and never sent anywhere.

Method, chosen because consumer files are unphased and come from different chip versions:

  * **Kinship** uses the KING-robust estimator (Manichaikul et al. 2010, Bioinformatics 26:2867),
    which needs neither phased haplotypes nor allele frequencies, and does not assume the two
    people come from the same population:

        kinship = (both-heterozygous − 2 × opposite-homozygous) / (het in A + het in B)

    Its published cut-offs give the degree of relationship: about 0.25 for a parent or child,
    0.125 for a grandparent or half-sibling, 0.0625 for a first cousin.

  * **Shared stretches** are found without phasing too, by looking for long runs containing no
    *opposite homozygote* — a marker where one person is AA and the other BB. Two people who
    inherited a stretch from a common ancestor cannot disagree that way, so a long run free of
    such markers marks shared DNA. Runs that also contain no half-matches (one heterozygous,
    one homozygous) mark stretches shared on **both** copies, which siblings have and a parent
    and child essentially never do. That difference is what separates them, since their kinship
    is identical.

Two honest limits, both shown on the page:

  * Stretches are measured in millions of bases, not centimorgans. Companies quote cM because
    recombination varies along the genome; without a genetic map these lengths are not directly
    comparable to a company's "shared cM" figure.
  * Beyond about third degree, real relatives and unrelated people overlap, so this reports a
    range of possible relationships rather than naming one.
"""

from __future__ import annotations

from .genomeref import LENGTHS

MIN_SHARED_MARKERS = 5_000
MIN_SEGMENT_MB = 7.0
MIN_SEGMENT_MARKERS = 200
MIN_FULL_MATCH_MB = 7.0

# KING-robust thresholds (Manichaikul et al. 2010, Table 1).
DEGREES = [
    (0.354, "identical", "The same person, or identical twins"),
    (0.177, "first", "Parent and child, or full siblings"),
    (0.0884, "second", "Grandparent, aunt or uncle, nephew or niece, or half-sibling"),
    (0.0442, "third", "First cousins, or great-grandparent and great-grandchild"),
    (0.0221, "fourth", "First cousins once removed, or second cousins"),
]


def _state(a: str, b: str) -> int:
    """0 same genotype, 1 half match, 2 opposite homozygote, -1 unusable."""
    if len(a) != 2 or len(b) != 2:
        return -1
    sa, sb = set(a), set(b)
    if not (sa | sb) <= {"A", "C", "G", "T"}:
        return -1
    if sorted(a) == sorted(b):
        return 0
    if sa & sb:
        return 1
    return 2


def compare(a, b) -> dict:
    het_a = het_b = both_het = opposite = shared = 0
    by_chrom: dict[str, list[tuple[int, int]]] = {}
    for rsid, ca in a.calls.items():
        cb = b.get(rsid)
        if cb is None or not ca.is_snv or not cb.is_snv:
            continue
        st = _state(ca.alleles, cb.alleles)
        if st < 0:
            continue
        shared += 1
        a_het = ca.alleles[0] != ca.alleles[1]
        b_het = cb.alleles[0] != cb.alleles[1]
        het_a += a_het
        het_b += b_het
        both_het += a_het and b_het
        opposite += st == 2
        if ca.chrom.isdigit() and ca.chrom in LENGTHS and ca.pos > 0:
            by_chrom.setdefault(ca.chrom, []).append((ca.pos, st))

    if shared < MIN_SHARED_MARKERS:
        return {"status": "too_few_markers", "shared_markers": shared,
                "needed": MIN_SHARED_MARKERS}

    denominator = het_a + het_b
    kinship = (both_het - 2 * opposite) / denominator if denominator else 0.0
    ibs0 = opposite / shared

    segments, full_segments = [], []
    for chrom, rows in by_chrom.items():
        rows.sort()
        segments += _runs(chrom, rows, lambda st: st == 2, MIN_SEGMENT_MB, MIN_SEGMENT_MARKERS)
        full_segments += _runs(chrom, rows, lambda st: st != 0, MIN_FULL_MATCH_MB, MIN_SEGMENT_MARKERS)
    shared_mb = round(sum(s["mb"] for s in segments), 1)
    full_mb = round(sum(s["mb"] for s in full_segments), 1)
    covered_mb = sum((rows[-1][0] - rows[0][0]) / 1e6 for rows in by_chrom.values()) or 1.0

    degree, headline = "unrelated", "No sign of a recent shared ancestor"
    for cut, name, text in DEGREES:
        if kinship > cut:
            degree, headline = name, text
            break
    # Parent/child and full siblings have the same kinship; only sharing on both copies separates them.
    if degree == "first":
        if full_mb / covered_mb >= 0.10:
            headline = "Full siblings"
        elif full_mb / covered_mb <= 0.02:
            headline = "Parent and child"
        else:
            headline = "Parent and child, or full siblings"
    return {
        "status": "ok",
        "shared_markers": shared,
        "kinship": round(kinship, 4),
        "ibs0": round(ibs0, 5),
        "degree": degree,
        "headline": headline,
        "shared_mb": shared_mb,
        "shared_percent": round(100 * shared_mb / covered_mb, 1),
        "full_match_mb": full_mb,
        "full_match_percent": round(100 * full_mb / covered_mb, 1),
        "segments": sorted(segments, key=lambda s: (int(s["chrom"]), s["start"])),
        "full_segments": sorted(full_segments, key=lambda s: (int(s["chrom"]), s["start"])),
        "lengths": {ch: LENGTHS[ch] for ch in sorted(by_chrom, key=int)},
        "covered_mb": round(covered_mb),
        "thresholds": {"min_segment_mb": MIN_SEGMENT_MB},
    }


def _runs(chrom: str, rows: list[tuple[int, int]], breaks, min_mb: float, min_markers: int):
    """Maximal runs of markers containing no marker for which breaks(state) is true."""
    out, start, last, count = [], None, 0, 0
    for pos, st in rows:
        if breaks(st):
            if start is not None:
                out.append((start, last, count))
            start, count = None, 0
            continue
        if start is None:
            start = pos
        last = pos
        count += 1
    if start is not None:
        out.append((start, last, count))
    return [{"chrom": chrom, "start": s, "end": e, "mb": round((e - s) / 1e6, 2), "markers": n}
            for s, e, n in out if (e - s) / 1e6 >= min_mb and n >= min_markers]
