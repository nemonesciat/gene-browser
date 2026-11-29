import random

from genebrowser import ancient
from genebrowser.genome import Call, Genome

CODES = ["HG", "ANF", "STEPPE"]


def fake_panel(n=4000, seed=2):
    rnd = random.Random(seed)
    snps, freqs = [], []
    for i in range(n):
        base = rnd.uniform(0.1, 0.9)
        f = [min(0.97, max(0.03, base + rnd.gauss(0, 0.22))) for _ in CODES]
        snps.append([f"rs{i}", "1", 1_000 + i * 1_000, "A", "G"])
        freqs.append(f)
    return {"groups": CODES, "snps": snps, "freqs": freqs,
            "names": {c: c for c in CODES}, "descriptions": {c: "" for c in CODES},
            "sizes": dict.fromkeys(CODES, 40), "validation": {"Sardinian": {"ANF": 0.6}},
            "built": "2026-01-01", "_meta": {"model": "test"}}


def person(p, mix, seed=4):
    rnd = random.Random(seed)
    g = Genome(source_format="test")
    for (rs, ch, pos, a1, a2), f in zip(p["snps"], p["freqs"]):
        alleles = "".join(a1 if rnd.random() < f[rnd.choices(range(len(mix)), weights=mix)[0]] else a2
                          for _ in range(2))
        g.add(Call(rs, ch, pos, alleles))
    return g


def test_recovers_a_known_mixture(monkeypatch):
    p = fake_panel()
    monkeypatch.setattr(ancient, "panel", lambda: p)
    r = ancient.estimate(person(p, [0.2, 0.3, 0.5]), bootstraps=2)
    share = {c["code"]: c["share"] for c in r["components"]}
    assert r["status"] == "ok"
    assert abs(share["STEPPE"] - 0.5) < 0.12
    assert abs(share["ANF"] - 0.3) < 0.12
    assert abs(share["HG"] - 0.2) < 0.12


def test_components_come_back_largest_first(monkeypatch):
    p = fake_panel()
    monkeypatch.setattr(ancient, "panel", lambda: p)
    r = ancient.estimate(person(p, [0.1, 0.1, 0.8]), bootstraps=2)
    shares = [c["share"] for c in r["components"]]
    assert shares == sorted(shares, reverse=True)
    assert r["components"][0]["code"] == "STEPPE"


def test_ranges_bracket_the_estimate(monkeypatch):
    p = fake_panel()
    monkeypatch.setattr(ancient, "panel", lambda: p)
    for c in ancient.estimate(person(p, [0.3, 0.3, 0.4]), bootstraps=4)["components"]:
        assert c["range"][0] - 0.05 <= c["share"] <= c["range"][1] + 0.05


def test_too_few_markers_is_reported(monkeypatch):
    p = fake_panel(n=200)
    monkeypatch.setattr(ancient, "panel", lambda: p)
    assert ancient.estimate(person(p, [1, 0, 0]))["status"] == "too_few_markers"


def test_missing_panel_returns_nothing(monkeypatch):
    monkeypatch.setattr(ancient, "panel", lambda: None)
    assert ancient.estimate(Genome(source_format="test")) is None


def test_validation_table_is_carried_through(monkeypatch):
    """The page shows how the model scores on groups whose published answer is known."""
    p = fake_panel()
    monkeypatch.setattr(ancient, "panel", lambda: p)
    assert ancient.estimate(person(p, [1, 1, 1]), bootstraps=2)["validation"]["Sardinian"]["ANF"] == 0.6
