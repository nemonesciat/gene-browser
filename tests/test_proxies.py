from genebrowser.curated import evaluate, load_traits
from genebrowser.genome import Call, Genome
from genebrowser.proxies import ProxyGenome

TABLE = {
    "rs9923231": {"chrom": "16", "pos": 31107689, "proxies": [
        {"rsid": "rsPAL", "pairing": {"C": "A", "T": "T"}, "palindromic": True,
         "stats": {"EUR": {"r2": 0.5, "concordance": 0.8}}},  # below threshold: ignored
        {"rsid": "rs9934438", "pairing": {"C": "G", "T": "A"}, "palindromic": False,
         "stats": {"EUR": {"r2": 1.0, "concordance": 1.0}, "AFR": {"r2": 1.0, "concordance": 1.0}}},
    ]},
}


def genome(**calls):
    g = Genome("test")
    for i, (rs, a) in enumerate(calls.items()):
        g.add(Call(rs, "16", 1000 + i, a))
    return g


def test_direct_call_wins():
    pg = ProxyGenome(genome(rs9923231="CT", rs9934438="GG"), TABLE)
    assert pg.get("rs9923231").alleles == "CT" and not pg.used


def test_proxy_translates_alleles():
    pg = ProxyGenome(genome(rsPAL="AT", rs9934438="AG"), TABLE)
    c = pg.get("rs9923231")
    assert c.genotype == "CT" and pg.used["rs9923231"]["proxy"] == "rs9934438"


def test_mismatched_proxy_alleles_are_not_guessed():
    pg = ProxyGenome(genome(rs9934438="CT"), TABLE)
    assert pg.get("rs9923231") is None and not pg.used


def test_trait_result_records_proxy(monkeypatch):
    import genebrowser.proxies as px
    monkeypatch.setattr(px, "proxy_table", lambda: TABLE)
    t = next(t for t in load_traits() if t.id == "vkorc1_warfarin")
    r = evaluate(t, genome(rs9934438="AA"))
    assert r.status == "called" and r.label.startswith("High warfarin sensitivity")
    assert r.proxies["rs9923231"]["inferred"] == "TT"
