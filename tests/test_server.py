"""Exercise the local web API end to end on a random port."""

import json
import threading
import urllib.error
import urllib.request
from http.server import ThreadingHTTPServer

import pytest

from genebrowser import demo
from genebrowser.server import App, make_handler


@pytest.fixture
def server():
    app = App()
    port_ref = [0]
    httpd = ThreadingHTTPServer(("127.0.0.1", 0), make_handler(app, port_ref))
    port_ref[0] = httpd.server_address[1]
    t = threading.Thread(target=httpd.serve_forever, daemon=True)
    t.start()
    yield f"http://127.0.0.1:{port_ref[0]}", app
    httpd.shutdown()
    httpd.server_close()


def call(base, path, data=None, headers=None):
    req = urllib.request.Request(base + path, data=data, headers=headers or {},
                                 method="POST" if data is not None else "GET")
    with urllib.request.urlopen(req) as r:
        body = r.read()
        return json.loads(body) if r.headers.get_content_type() == "application/json" else body


def test_static_and_status(server):
    base, _ = server
    assert b"Gene Browser" in call(base, "/")
    assert b"function route" in call(base, "/app.js")
    assert call(base, "/api/status")["loaded"] is False


def test_requires_genome(server):
    base, _ = server
    with pytest.raises(urllib.error.HTTPError) as e:
        call(base, "/api/summary")
    assert e.value.code == 409


def test_upload_and_views(server):
    base, _app = server
    r = call(base, "/api/load", data=demo.generate().encode(), headers={"X-Filename": "demo.txt"})
    assert r["ok"] and r["markers"] > 3000
    s = call(base, "/api/summary")
    assert s["trait_counts"]["called"] > 15 and s["trait_counts"]["hidden_sensitive"] == 1
    assert len(s["chromosomes"]) == 25
    g = call(base, "/api/genome")
    assert sum(len(c["findings"]) for c in g["chromosomes"]) > 20
    c = call(base, "/api/chromosome/2?start=136000000&end=137000000&bins=50")
    assert any(f["rsid"] == "rs4988235" for f in c["findings"]) and len(c["bins"]) == 50
    m = call(base, "/api/markers?chrom=2&start=136000000&end=137000000")
    assert any(row["rsid"] == "rs4988235" for row in m["rows"])
    snp = call(base, "/api/snp/rs4988235")
    assert snp["call"]["genotype"] == "AG" and snp["traits"][0]["id"] == "lactase_persistence"
    genes = call(base, "/api/genes")
    assert any(x["gene"] == "LCT" for x in genes)
    assert call(base, "/api/gene/lct")["gene"] == "LCT"
    assert call(base, "/api/clinvar") is None  # no database installed in tests
    assert b"Not medical advice" in call(base, "/api/report.html")

    call(base, "/api/sensitive", data=json.dumps({"include": True}).encode())
    assert any(t["id"] == "apoe" for t in call(base, "/api/traits")["traits"])


def test_rejects_foreign_host_and_origin(server):
    base, _ = server
    with pytest.raises(urllib.error.HTTPError) as e:
        call(base, "/api/status", headers={"Host": "evil.example:80"})
    assert e.value.code == 403
    with pytest.raises(urllib.error.HTTPError) as e:
        call(base, "/api/demo", data=b"", headers={"Origin": "https://evil.example"})
    assert e.value.code == 403


def test_bad_file(server):
    base, _ = server
    with pytest.raises(urllib.error.HTTPError) as e:
        call(base, "/api/load", data=b"hello world\n", headers={"X-Filename": "x.txt"})
    assert e.value.code == 422


def test_pseudoautosomal_markers_drawn_on_x():
    from genebrowser.genome import Call, Genome
    from genebrowser.server import Session

    g = Genome("ancestrydna")
    g.add(Call("rs1", "X", 1_000_000, "AA"))
    g.add(Call("rs2", "XY", 2_000_000, "AG"))  # Ancestry chromosome code 25
    s = Session(g, "t")
    assert [c.rsid for c in s.by_chrom["X"]] == ["rs1", "rs2"]
    assert "XY" not in s.by_chrom


def test_origins_endpoint(server):
    base, _ = server
    call(base, "/api/load", data=demo.generate().encode(), headers={"X-Filename": "demo.txt"})
    d = call(base, "/api/origins")
    assert {"estimate", "sites", "paths", "variants", "resources"} <= set(d)
    assert len(d["sites"]) == 26 and d["resources"]
    assert any(v["trait_id"] == "lactase_persistence" for v in d["variants"])


def test_story_endpoint(server):
    base, _ = server
    call(base, "/api/load", data=demo.generate().encode(), headers={"X-Filename": "demo.txt"})
    d = call(base, "/api/story")
    assert {"timelines", "relatives", "history", "stories"} <= set(d)
    assert len(d["history"]["events"]) >= 15 and len(d["stories"]) >= 8


def test_appearance_endpoint(server):
    base, _ = server
    call(base, "/api/load", data=demo.generate().encode(), headers={"X-Filename": "demo.txt"})
    d = call(base, "/api/appearance")
    assert {"sections", "annotated", "mc1r", "gwas_installed"} <= set(d)
    # The curated notes do not need the GWAS Catalog, so they are present either way.
    assert len(d["annotated"]) >= 10
    assert d["mc1r"]["total"] == 9
    assert any(a["rsid"] == "rs1426654" and a["note"] for a in d["annotated"])


def test_skin_endpoint(server):
    base, _ = server
    call(base, "/api/load", data=demo.generate().encode(), headers={"X-Filename": "demo.txt"})
    d = call(base, "/api/skin")
    assert {"categories", "variants", "untyped", "typed"} <= set(d)
    assert d["installed"] is True and d["total"] == 36
    assert [c["id"] for c in d["categories"]] == ["very_pale", "pale", "intermediate",
                                                  "dark", "black"]
    # Neither a probability nor a composite score is ever served from this endpoint.
    assert not any(k in d for k in ("score", "scores", "prediction", "probability"))
    assert all(set(c) == {"id", "name"} for c in d["categories"])


def test_ancestry_group_mapping():
    from genebrowser.server import _ancestry_group as g
    assert g("European") == "EUR" and g("East Asian") == "EAS" and g("South East Asian") == "EAS"
    assert g("African American or Afro-Caribbean") == "AFR" and g("Sub-Saharan African") == "AFR"
    assert g("Hispanic or Latin American") == "AMR" and g("Native American") == "AMR"
    assert g("Greater Middle Eastern (Middle Eastern") == "MENA" and g("North African or Persian)") == "MENA"
    assert g("NR") == "OTHER"
