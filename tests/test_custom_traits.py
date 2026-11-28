import json
import urllib.error

import pytest
from test_server import call, server  # noqa: F401 - pytest fixture reuse

from genebrowser import curated, demo


def form(**kw):
    base = {"title": "Test trait", "rsid": "rs4988235", "allele": "a", "category": "metabolism",
            "evidence": "C", "labels": {"0": "none", "1": "", "2": "both"}, "notable": [2]}
    base.update(kw)
    return base


def test_build_validates_input():
    raw = curated.build_custom_trait(form())
    assert raw["rule"]["allele"] == "A" and raw["rule"]["outcomes"][2]["flag"] == "notable"
    assert raw["rule"]["outcomes"][1]["label"] == "One copy of A"
    for bad in ({"rsid": "4988235"}, {"allele": "X"}, {"title": ""}):
        with pytest.raises(ValueError):
            curated.build_custom_trait(form(**bad))


def test_save_load_delete_roundtrip():
    raw = curated.build_custom_trait(form())
    curated.save_custom_trait(raw)
    t = next(t for t in curated.load_traits() if t.id == raw["id"])
    assert t.source == "custom"
    assert curated.delete_user_trait(raw["id"])
    assert raw["id"] not in {t.id for t in curated.load_traits()}


def test_pack_import_rules():
    good = "- id: pack_trait_one\n  title: One\n  category: other\n  evidence: D\n  description: x\n" \
           "  rule: {type: genotype, rsid: rs1, outcomes: {AA: {label: a}}}\n"
    assert curated.import_trait_pack("friends.yaml", good) == 1
    assert any(t.source == "pack:friends" for t in curated.load_traits())
    with pytest.raises(ValueError):  # clashes with a built-in id
        curated.import_trait_pack("x.yaml", good.replace("pack_trait_one", "lactase_persistence"))
    with pytest.raises(ValueError):  # haplotype handlers run code: not allowed in packs
        curated.import_trait_pack("x.yaml", good.replace("type: genotype, rsid: rs1", "type: haplotype, handler: apoe"))


def test_broken_user_file_does_not_break_app():
    (curated.user_traits_dir() / "broken.yaml").write_text("- id: x\n  title: missing fields\n", encoding="utf-8")
    assert len(curated.load_traits()) > 40


def test_api_save_and_list(server):  # noqa: F811
    base, _ = server
    call(base, "/api/load", data=demo.generate().encode(), headers={"X-Filename": "d.txt"})
    r = call(base, "/api/custom/save", data=json.dumps(form()).encode())
    assert r["ok"]
    traits = call(base, "/api/traits")["traits"]
    mine = next(t for t in traits if t["id"] == r["id"])
    assert mine["source"] == "custom" and mine["status"] == "called"
    with pytest.raises(urllib.error.HTTPError) as e:
        call(base, "/api/custom/save", data=json.dumps(form(rsid="nope")).encode())
    assert e.value.code == 422
