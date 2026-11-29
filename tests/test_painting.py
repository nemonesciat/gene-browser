import random

from genebrowser import painting, regions
from genebrowser.genome import Call, Genome

# Two regions that sit in different macro groups, so painting must separate them.
CODES = ["NWE", "EAS"]


def fake_panel(n=painting.WINDOW * 12, seed=4):
    rnd = random.Random(seed)
    snps, freqs = [], []
    for i in range(n):
        # strongly differentiated markers, spread along chromosome 1
        a = rnd.uniform(0.05, 0.25)
        b = rnd.uniform(0.75, 0.95)
        if rnd.random() < 0.5:
            a, b = b, a
        snps.append([f"rs{i}", "1", 1_000_000 + i * 50_000, "A", "G", 1.0])
        freqs.append([a, b])
    return {"regions": CODES, "snps": snps, "freqs": freqs, "sizes": dict.fromkeys(CODES, 30),
            "validation": {"painting": {"macro_correct": 0.9}}}


def person(p, region_of_window, seed=7):
    """Build a genome whose windows come from the region that region_of_window() names."""
    rnd = random.Random(seed)
    g = Genome(source_format="test")
    for w, ((rs, ch, pos, a1, a2, _s), f) in enumerate(zip(p["snps"], p["freqs"])):
        src = CODES.index(region_of_window(w))
        alleles = "".join(a1 if rnd.random() < f[src] else a2 for _ in range(2))
        g.add(Call(rs, ch, pos, alleles))
    return g


def test_paints_a_switch_between_regions(monkeypatch):
    p = fake_panel()
    monkeypatch.setattr(regions, "panel", lambda: p)
    monkeypatch.setattr(painting, "panel", lambda: p)
    half = len(p["snps"]) // 2
    r = painting.paint(person(p, lambda w: "NWE" if w < half else "EAS"))
    labels = [s["region"] for s in r["segments"]]
    assert len(labels) >= 8
    first, second = labels[: len(labels) // 2], labels[len(labels) // 2:]
    assert first.count("EUR") >= len(first) - 1
    assert second.count("EAS") >= len(second) - 1


def test_uniform_person_is_painted_one_region(monkeypatch):
    p = fake_panel()
    monkeypatch.setattr(regions, "panel", lambda: p)
    monkeypatch.setattr(painting, "panel", lambda: p)
    r = painting.paint(person(p, lambda w: "NWE"))
    assert r["share"].get("EUR", 0) > 0.9
    assert r["validation"] == {"macro_correct": 0.9}


def test_short_window_is_not_reported(monkeypatch):
    p = fake_panel(n=painting.WINDOW + 5)
    monkeypatch.setattr(regions, "panel", lambda: p)
    monkeypatch.setattr(painting, "panel", lambda: p)
    r = painting.paint(person(p, lambda w: "NWE"))
    assert len(r["segments"]) == 1  # the 5 extra markers merge into the first window
