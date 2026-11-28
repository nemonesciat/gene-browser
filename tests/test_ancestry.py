import random

from genebrowser import ancestry, lineage_geo
from genebrowser.genome import Call, Genome

GROUPS = ["AFR", "EUR", "EAS", "SAS", "NAT"]


def fake_refs(n=1500, seed=3):
    rng = random.Random(seed)
    snps = []
    for i in range(n):
        group = {g: min(0.98, max(0.02, rng.random())) for g in GROUPS}
        pop = {"YRI": group["AFR"], "CEU": group["EUR"], "CHB": group["EAS"], "GIH": group["SAS"], "NAT": group["NAT"]}
        snps.append({"rsid": f"rs{i}", "chrom": "1", "pos": i * 1000, "ref": "C", "alt": "T",
                     "group": group, "pop": pop})
    return {"snps": snps, "built": "test", "n": n}


def simulate(refs, mix, seed=5):
    rng = random.Random(seed)
    g = Genome("test")
    for s in refs["snps"]:
        p = sum(mix[k] * s["group"][k] for k in mix)
        alt = sum(rng.random() < p for _ in range(2))
        g.add(Call(s["rsid"], "1", s["pos"], "C" * (2 - alt) + "T" * alt))
    return g


def test_recovers_known_mixture(monkeypatch):
    refs = fake_refs()
    monkeypatch.setattr(ancestry, "references", lambda: refs)
    monkeypatch.setattr(ancestry, "POP_INFO", {**ancestry.POP_INFO})
    truth = {"AFR": 0.0, "EUR": 0.7, "EAS": 0.0, "SAS": 0.0, "NAT": 0.3}
    res = ancestry.estimate(simulate(refs, truth), bootstraps=5)
    got = {c["code"]: c["share"] for c in res["continental"]}
    assert abs(got["EUR"] - 0.7) < 0.06 and abs(got["NAT"] - 0.3) < 0.06
    assert all(got[k] < 0.05 for k in ("AFR", "EAS", "SAS"))


def test_too_few_markers(monkeypatch):
    refs = fake_refs(n=50)
    monkeypatch.setattr(ancestry, "references", lambda: refs)
    res = ancestry.estimate(simulate(refs, {"EUR": 1.0}))
    assert res["status"] == "too_few_markers"


def test_allele_mismatch_skipped(monkeypatch):
    refs = fake_refs(n=300)
    monkeypatch.setattr(ancestry, "references", lambda: refs)
    g = Genome("test")
    for s in refs["snps"]:
        g.add(Call(s["rsid"], "1", s["pos"], "AG"))  # alleles not in the panel
    assert ancestry.estimate(g)["markers"] == 0


def test_lineage_paths_do_not_prefix_match_combined_clades():
    pts = lineage_geo.path("mt", ["L1'2'3'4'5'6", "L2'3'4'5'6", "L3", "N", "R", "H"])
    regions = [p["branch"] for p in pts]
    assert "L2" not in regions and regions[0] == "L1'2'3'4'5'6" and regions[-1] == "H"


def test_bootstrap_ranges_contain_estimates(monkeypatch):
    refs = fake_refs(n=800, seed=11)
    monkeypatch.setattr(ancestry, "references", lambda: refs)
    res = ancestry.estimate(simulate(refs, {"EUR": 0.9, "AFR": 0.06, "SAS": 0.04}, seed=2), bootstraps=8)
    for c in res["continental"]:
        lo, hi = c["ci90"]
        assert lo - 0.01 <= c["share"] <= hi + 0.01, c
