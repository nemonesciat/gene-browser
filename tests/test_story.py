import json

import pytest

from genebrowser import ancestry, history, lineage, lineage_ages

GROUPS = {"AFR": ["YRI", "LWK", "GWD", "MSL", "ESN"], "EUR": ["CEU", "TSI", "FIN", "GBR", "IBS"],
          "EAS": ["CHB", "JPT", "CHS", "CDX", "KHV"], "SAS": ["GIH", "PJL", "BEB", "STU", "ITU"]}


def adaptive_freq(rsid):
    p = ancestry.panel()
    idx = {k: i for i, k in enumerate(p["pops"])}
    st = next(s for s in history.SELECTION if s["rsid"] == rsid)
    row = next(r for r in p["curated"] if r[0] == rsid)
    _rs, _c, _pos, _ref, alt, freqs = row
    f = {k: freqs[idx[k]] if st["allele"] == alt else 1 - freqs[idx[k]] for k in idx}
    return {g: sum(f[k] for k in m) / len(m) for g, m in GROUPS.items()}


@pytest.mark.parametrize("rsid,high,low", [
    ("rs4988235", "EUR", "EAS"),   # lactase persistence: Europe, not East Asia
    ("rs1426654", "EUR", "AFR"),   # SLC24A5 light allele
    ("rs3827760", "EAS", "EUR"),   # EDAR 370A
    ("rs2814778", "AFR", "EUR"),   # Duffy-null
    ("rs334", "AFR", "EUR"),       # HbS
    ("rs73885319", "AFR", "EAS"),  # APOL1 G1
    ("rs671", "EAS", "EUR"),       # ALDH2 flush
    ("rs17822931", "EAS", "AFR"),  # dry earwax
    ("rs12913832", "EUR", "AFR"),  # blue eyes
])
def test_selection_story_claims_match_the_data(rsid, high, low):
    f = adaptive_freq(rsid)
    assert f[high] > f[low] + 0.05, (rsid, f)


def test_history_events_are_well_formed():
    for ev in history.EVENTS:
        assert ev["start"] >= ev["end"] > 0 and ev["source"] and ev["text"]
        for lat, lon in ev.get("route", []):
            assert -90 <= lat <= 90 and -180 <= lon <= 180
    for st in history.SELECTION:
        assert st["allele"] in "ACGT" and st["source"]


def _tree(nid, formed, tmrca, children=()):
    return {"id": nid, "formed": formed, "tmrca": tmrca, "formedlowage": formed, "formedhighage": formed,
            "tmrcalowage": tmrca, "tmrcahighage": tmrca, "snps": "", "children": list(children)}


@pytest.fixture
def fake_trees(monkeypatch, tmp_path):
    y = _tree("root", 0, 236000, [_tree("A0-T", 236000, 161000, [_tree("CT", 88000, 68500, [
        _tree("E", 68500, 50000),
        _tree("F", 66000, 48800, [_tree("K", 47200, 45400, [_tree("O", 45400, 30000),
            _tree("R", 0, 28200, [_tree("R1a", 22800, 18200, [_tree("R-L1029", 3100, 2100)])])])])])])])
    mt = _tree("L", "n/a", "n/a", [_tree("L0", "n/a", "n/a"), _tree("L3", "n/a", "n/a", [
        _tree("M", "n/a", "n/a"), _tree("N", "n/a", "n/a", [_tree("R", "n/a", "n/a", [_tree("H", 18900, 12400)])])])])
    (tmp_path / "yfull_ytree.json").write_text(json.dumps(y))
    (tmp_path / "yfull_mtree.json").write_text(json.dumps(mt))
    monkeypatch.setattr(lineage, "data_dir", lambda: tmp_path)
    lineage_ages._index.cache_clear()
    yield
    lineage_ages._index.cache_clear()


def test_y_timeline_and_relatives(fake_trees):
    call = {"status": "ok", "short_name": "R-L1029", "major": "R", "defining_snps": []}
    tl = lineage_ages.timeline("y", call)
    ids = [s["id"] for s in tl["steps"]]
    assert ids[0] == "A0-T" and ids[-1] == "R-L1029"
    r_step = next(s for s in tl["steps"] if s["id"] == "R")
    assert r_step["source"] == "interpolated" and 22800 < r_step["years"] < 47200
    rel = {r["branch"]: r for r in lineage_ages.relatives("y", call)}
    assert rel["O"]["shared_node"] == "K" and rel["O"]["years"] == 45400
    assert rel["E"]["shared_node"] == "CT" and rel["E"]["years"] == 68500


def test_mt_deep_nodes_use_literature_ranges(fake_trees):
    call = {"status": "ok", "haplogroup": "H6a1b2"}  # walks up to H
    tl = lineage_ages.timeline("mt", call)
    l3 = next(s for s in tl["steps"] if s["id"] == "L3")
    assert l3["source"] == "literature" and l3["range"] == [60_000, 75_000]
    rel = {r["branch"]: r for r in lineage_ages.relatives("mt", call)}
    assert rel["M"]["shared_node"] == "L3" and rel["M"]["source"] == "literature"


def test_overlays_well_formed():
    from genebrowser import overlays
    d = overlays.dataset()
    for a in d["archaic"]:
        assert 0 <= a["neanderthal"][0] <= a["neanderthal"][1] < 5 and 0 <= a["denisovan"][0] <= a["denisovan"][1] <= 6
    # Papuans/Australians carry far more Denisovan DNA than Europeans; Africans the least Neanderthal DNA.
    by = {a["region"]: a for a in d["archaic"]}
    assert by["Papua New Guinea & Australia"]["denisovan"][0] > by["Europe"]["denisovan"][1]
    assert by["Sub-Saharan Africa"]["neanderthal"][1] < by["Europe"]["neanderthal"][0]
    for g in d["ancient"] + d["archaic_sites"] + d["land"] + d["languages"]:
        assert -90 <= g["lat"] <= 90 and -180 <= g["lon"] <= 180
    assert all(g["source"] for g in d["ancient"] + d["archaic_sites"])
