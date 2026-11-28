import random

from genebrowser import roh
from genebrowser.genome import Call, Genome


def make(hom_ranges, n=6000, spacing=5000, chrom="1", seed=1):
    """n SNPs every `spacing` bp; heterozygous ~35% of the time except inside hom_ranges."""
    rnd = random.Random(seed)
    g = Genome(source_format="test")
    for i in range(n):
        pos = 1_000_000 + i * spacing
        hom = any(a <= pos <= b for a, b in hom_ranges)
        gt = "AA" if hom or rnd.random() > 0.35 else "AG"
        g.add(Call(f"rs{chrom}_{i}", chrom, pos, gt))
    return g


def test_detects_long_run():
    g = make([(5_000_000, 17_000_000)])  # 12 Mb run
    r = roh.detect(g)
    long = [s for s in r["segments"] if s["mb"] >= 8]
    assert len(long) == 1
    assert 11 <= long[0]["mb"] <= 12.5
    assert abs(r["long_mb"] - long[0]["mb"]) < 0.1
    assert r["classes"][3]["count"] == 1  # 8-16 Mb class


def test_outbred_has_no_runs():
    r = roh.detect(make([]))
    assert r["count"] == 0 and r["froh"] == 0


def test_single_het_tolerated_and_sparse_runs_rejected():
    g = make([(5_000_000, 8_000_000)])
    g.add(Call("rs_het", "1", 6_500_001, "AG"))  # one het inside the run
    assert any(s["mb"] >= 2.5 for s in roh.detect(g)["segments"])
    sparse = make([(1_000_000, 30_000_000)], n=300, spacing=100_000)  # 1 SNP / 100 kb
    assert roh.detect(sparse)["count"] == 0
