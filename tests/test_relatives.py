"""Simulated families: inherit haplotypes with recombination, then check what compare() says."""
import random

from genebrowser import relatives
from genebrowser.genome import Call, Genome

CHROMS = {"1": 249_250_621, "2": 243_199_373, "3": 198_022_430}
PER_CHROM = 7_000
SWITCH_PER_BASE = 1e-8           # about one crossover per 100 Mb
BASES = ("A", "G")


def markers(seed=1):
    rnd = random.Random(seed)
    out = []
    for chrom, length in CHROMS.items():
        step = length // PER_CHROM
        for i in range(PER_CHROM):
            out.append((f"rs{chrom}_{i}", chrom, 1_000_000 + i * step, rnd.uniform(0.15, 0.85)))
    return out


def founder(ms, rnd):
    """Two independent haplotypes drawn from the allele frequencies."""
    return [[1 if rnd.random() < f else 0 for (_r, _c, _p, f) in ms] for _ in range(2)]


def transmit(parent, ms, rnd):
    """One gamete: walk the parent's two haplotypes, switching at crossovers."""
    out, which, prev_chrom, prev_pos = [], rnd.randrange(2), None, 0
    for i, (_rs, chrom, pos, _f) in enumerate(ms):
        if chrom != prev_chrom:
            which, prev_chrom = rnd.randrange(2), chrom        # chromosomes assort independently
        elif rnd.random() < (pos - prev_pos) * SWITCH_PER_BASE:
            which = 1 - which
        prev_pos = pos
        out.append(parent[which][i])
    return out


def genome_of(haps, ms):
    g = Genome(source_format="test")
    for i, (rs, chrom, pos, _f) in enumerate(ms):
        g.add(Call(rs, chrom, pos, BASES[haps[0][i]] + BASES[haps[1][i]]))
    return g


def family(seed=7):
    rnd = random.Random(seed)
    ms = markers()
    dad, mum = founder(ms, rnd), founder(ms, rnd)
    kid1 = [transmit(dad, ms, rnd), transmit(mum, ms, rnd)]
    kid2 = [transmit(dad, ms, rnd), transmit(mum, ms, rnd)]
    stranger = founder(ms, rnd)
    return {name: genome_of(h, ms) for name, h in
            (("dad", dad), ("mum", mum), ("kid1", kid1), ("kid2", kid2), ("stranger", stranger))}


FAM = family()


def test_parent_and_child():
    r = relatives.compare(FAM["dad"], FAM["kid1"])
    assert r["degree"] == "first"
    assert 0.20 <= r["kinship"] <= 0.30
    assert r["ibs0"] < 0.001                       # a parent and child cannot disagree AA vs GG
    assert r["headline"] == "Parent and child"
    assert r["shared_percent"] > 80                # one copy matches all the way along


def test_full_siblings_are_told_apart_from_parent_and_child():
    r = relatives.compare(FAM["kid1"], FAM["kid2"])
    assert r["degree"] == "first"
    assert 0.18 <= r["kinship"] <= 0.32
    assert r["headline"] == "Full siblings"
    assert r["full_match_percent"] > 10            # stretches shared on both copies
    assert r["ibs0"] > 0.002


def test_unrelated_people_show_nothing():
    r = relatives.compare(FAM["dad"], FAM["stranger"])
    assert r["degree"] == "unrelated"
    assert abs(r["kinship"]) < 0.03
    assert r["full_match_percent"] < 2


def test_parents_of_the_same_children_are_not_related_to_each_other():
    r = relatives.compare(FAM["dad"], FAM["mum"])
    assert r["degree"] == "unrelated"


def test_same_file_twice_reads_as_identical():
    r = relatives.compare(FAM["kid1"], FAM["kid1"])
    assert r["degree"] == "identical"
    assert r["kinship"] > 0.45


def test_grandparent_is_second_degree():
    rnd = random.Random(11)
    ms = markers()
    gp, gm = founder(ms, rnd), founder(ms, rnd)
    parent = [transmit(gp, ms, rnd), transmit(gm, ms, rnd)]
    outsider = founder(ms, rnd)
    child = [transmit(parent, ms, rnd), transmit(outsider, ms, rnd)]
    r = relatives.compare(genome_of(gp, ms), genome_of(child, ms))
    assert r["degree"] == "second"
    assert 0.08 <= r["kinship"] <= 0.18


def test_too_few_shared_markers_is_reported_not_guessed():
    small = Genome(source_format="test")
    small.add(Call("rs1_1", "1", 1_000_000, "AA"))
    r = relatives.compare(FAM["dad"], small)
    assert r["status"] == "too_few_markers" and r["shared_markers"] < relatives.MIN_SHARED_MARKERS
