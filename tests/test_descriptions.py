from conftest import write

from genebrowser import store
from genebrowser.sources import efo

OBO = """format-version: 1.2

[Term]
id: MONDO:0002974
name: cervical cancer
def: "A carcinoma arising from the cervix." [MONDO:x]
synonym: "cancer of cervix" EXACT []

[Term]
id: EFO:0004340
name: body mass index
def: "An indicator of body density as determined by the relationship of body weight to body height." [NCIT:C16358]

[Term]
id: EFO:9999999
name: unused term
def: "Not referenced by the GWAS Catalog." []
"""

MAP = ("Disease trait\tEFO term\tEFO URI\tParent term\tParent URI\n"
       "Cervical cancer\tcervical cancer\thttp://purl.obolibrary.org/obo/MONDO_0002974\tCancer\tx\n"
       "BMI\tbody mass index\thttp://www.ebi.ac.uk/efo/EFO_0004340\tBody measurement\tx\n")


def test_import_keeps_only_mapped_terms(tmp_path):
    con = store.connect()
    n = efo.import_files(write(tmp_path, "efo.obo", OBO), write(tmp_path, "map.tsv", MAP), con)
    assert n == 2
    row = dict(con.execute("SELECT * FROM trait_info WHERE term='cervical cancer'").fetchone())
    assert row["efo_id"] == "MONDO:0002974" and row["definition"].startswith("A carcinoma")
    assert row["synonyms"] == "cancer of cervix"
    assert con.execute("SELECT COUNT(*) FROM trait_info WHERE efo_id='EFO:9999999'").fetchone()[0] == 0
