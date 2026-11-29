import random

from genebrowser import regions
from genebrowser.genome import Call, Genome


def fake_panel(n=3000, seed=5):
    rnd = random.Random(seed)
    codes = ["CEE", "NWE", "WAF"]
    snps, freqs = [], []
    for i in range(n):
        base = rnd.uniform(0.1, 0.9)
        f = [min(0.98, max(0.02, base + rnd.gauss(0, 0.15))) for _ in codes]
        snps.append([f"rs{i}", "1", i * 1000, "A", "G", 1.0])
        freqs.append(f)
    return {"regions": codes, "snps": snps, "freqs": freqs, "sizes": {c: 20 for c in codes}}


def person(panel, mix, seed=9):
    rnd = random.Random(seed)
    g = Genome(source_format="test")
    for (rs, ch, pos, a1, a2, _s), f in zip(panel["snps"], panel["freqs"]):
        alleles = ""
        for _ in range(2):
            src = rnd.choices(range(len(mix)), weights=mix)[0]
            alleles += a1 if rnd.random() < f[src] else a2
        g.add(Call(rs, ch, pos, alleles))
    return g


def test_recovers_mixture(monkeypatch):
    p = fake_panel()
    monkeypatch.setattr(regions, "panel", lambda: p)
    r = regions.estimate(person(p, [0.6, 0.4, 0.0]), bootstraps=3)
    share = {x["code"]: x["share"] for x in r["regions"]}
    assert r["status"] == "ok"
    assert abs(share["CEE"] - 0.6) < 0.1 and abs(share["NWE"] - 0.4) < 0.1 and share["WAF"] < 0.05
    eur = next(m for m in r["macro"] if m["code"] == "EUR")
    assert eur["share"] > 0.93


def test_too_few_markers(monkeypatch):
    p = fake_panel(n=500)
    monkeypatch.setattr(regions, "panel", lambda: p)
    assert regions.estimate(person(p, [1, 0, 0]))["status"] == "too_few_markers"


def test_every_region_has_a_macro_group():
    assert all(v[1] in regions.MACRO_NAMES for v in regions.REGIONS.values())
