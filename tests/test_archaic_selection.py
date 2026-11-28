import gzip

from genebrowser import archaic, store
from genebrowser.genome import Call, Genome
from genebrowser.sources import selection

FREQS = {"AFR": 0.0, "EUR": 0.1, "EAS": 0.1, "SAS": 0.1, "AMR": 0.1}


def genome(rows):
    g = Genome(source_format="test")
    for rs, chrom, pos, gt in rows:
        g.add(Call(rs, chrom, pos, gt))
    return g


def test_archaic_count_and_percentile(monkeypatch):
    sites = [[f"rs{i}", "1", i * 1_000_000, "A", "G", "N", ["CEU"], FREQS] for i in range(1, 61)]
    monkeypatch.setattr(archaic, "panel", lambda: {"sites": sites, "_meta": {}})
    many = archaic.compute(genome([(s[0], "1", s[2], "AG") for s in sites]))
    few = archaic.compute(genome([(s[0], "1", s[2], "GG") for s in sites]))
    n_many, n_few = many["results"]["N"], few["results"]["N"]
    assert n_many["count"] == 60 and n_few["count"] == 0
    assert n_many["groups"]["EUR"]["expected"] == 12.0
    assert n_many["groups"]["EUR"]["percentile"] > 99 > n_few["groups"]["EUR"]["percentile"]
    assert n_many["groups"]["EUR"]["approx_percent"] > archaic.TYPICAL["N"]["EUR"]
    assert "D" not in many["results"]


def test_linked_tags_widen_spread(monkeypatch):
    spread = [[f"rs{i}", "1", i * 1_000_000, "A", "G", "N", [], FREQS] for i in range(1, 11)]
    linked = [[f"rs{i}", "1", 5_000_000 + i, "A", "G", "N", [], FREQS] for i in range(1, 11)]
    g = genome([(f"rs{i}", "1", 0, "GG") for i in range(1, 11)])
    monkeypatch.setattr(archaic, "panel", lambda: {"sites": spread})
    sd_spread = archaic.compute(g)["results"]["N"]["groups"]["EUR"]["sd"]
    monkeypatch.setattr(archaic, "panel", lambda: {"sites": linked})
    sd_linked = archaic.compute(g)["results"]["N"]["groups"]["EUR"]["sd"]
    assert sd_linked > sd_spread


def test_selection_import_and_signals(tmp_path, monkeypatch):
    monkeypatch.setenv("GENEBROWSER_HOME", str(tmp_path))
    f = tmp_path / "sds.tab.gz"
    with gzip.open(f, "wt") as fh:
        fh.write("ID\tCHR\tPOS\tAA\tDA\tDAF\tSDS\n")
        fh.write("rs10\t2\t136608646\tG\tA\t0.7\t9.5\n")   # strongest, derived rose
        fh.write("rs11\t2\t136700000\tG\tA\t0.6\t8.0\n")   # same 1 Mb region: clumped away
        fh.write("rs12\t15\t28365618\tC\tT\t0.2\t-4.0\n")  # ancestral rose
        fh.write("rs13\t3\t1000\tC\tT\t0.5\t1.0\n")        # below threshold
    con = store.connect()
    assert selection.import_file(f, con) == 3
    g = genome([("rs10", "2", 136608646, "AG"), ("rs11", "2", 136700000, "AA"), ("rs12", "15", 28365618, "CC")])
    sig = selection.signals(con, g)
    assert [s["rsid"] for s in sig] == ["rs10", "rs12"]
    assert sig[0]["rising"] == "A" and sig[0]["copies"] == 1
    assert sig[1]["rising"] == "C" and sig[1]["copies"] == 2 and sig[1]["rising_freq"] == 0.8
