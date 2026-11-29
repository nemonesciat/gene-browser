from genebrowser import pgx
from genebrowser.genome import Call, Genome

# A toy gene in CPIC's shape: *1 is the reference (listed with the reference base everywhere),
# *2 is defined by an SNV at rs1, *3 by an SNV at rs2, *4 only by a deletion (invisible on arrays).
DATA = {
    "gene": "TOY",
    "locations": [
        {"id": 1, "dbsnpid": "rs1", "chromosomelocation": "g.100C>T"},
        {"id": 2, "dbsnpid": "rs2", "chromosomelocation": "g.200A>G"},
        {"id": 3, "dbsnpid": "rs3", "chromosomelocation": "g.300_301del"},
    ],
    "definitions": [
        {"id": 10, "name": "*1", "matchesreferencesequence": True, "structuralvariation": False},
        {"id": 20, "name": "*2", "matchesreferencesequence": False, "structuralvariation": False},
        {"id": 30, "name": "*3", "matchesreferencesequence": False, "structuralvariation": False},
        {"id": 40, "name": "*4", "matchesreferencesequence": False, "structuralvariation": False},
    ],
    "values": [
        {"alleledefinitionid": 10, "locationid": 1, "variantallele": "C"},
        {"alleledefinitionid": 10, "locationid": 2, "variantallele": "A"},
        {"alleledefinitionid": 10, "locationid": 3, "variantallele": "TC"},
        {"alleledefinitionid": 20, "locationid": 1, "variantallele": "T"},
        {"alleledefinitionid": 30, "locationid": 2, "variantallele": "G"},
        {"alleledefinitionid": 40, "locationid": 3, "variantallele": "delTC"},
    ],
    "functions": [{"name": "*1", "clinicalfunctionalstatus": "Normal function"},
                  {"name": "*2", "clinicalfunctionalstatus": "No function"}],
    "diplotypes": [{"diplotype": "*1/*1", "generesult": "Normal Metabolizer"},
                   {"diplotype": "*1/*2", "generesult": "Intermediate Metabolizer"},
                   {"diplotype": "*1/*4", "generesult": "Intermediate Metabolizer"}],
}


def genome(**gts):
    g = Genome(source_format="test")
    for i, (rs, gt) in enumerate(gts.items()):
        g.add(Call(rs, "1", 100 * (i + 1), gt))
    return g


def test_reference_call_not_confused_with_invisible_allele():
    r = pgx.call_gene(DATA, genome(rs1="CC", rs2="AA"))
    assert r["diplotypes"] == ["*1/*1"]
    assert r["phenotype"] == "Normal Metabolizer"
    assert r["assumes_untested_absent"]  # *1/*4 also fits, but needs an unseen deletion


def test_heterozygous_call():
    r = pgx.call_gene(DATA, genome(rs1="CT", rs2="AA"))
    assert r["diplotypes"] == ["*1/*2"]
    assert r["phenotype"] == "Intermediate Metabolizer"


def test_untested_positions_listed():
    r = pgx.call_gene(DATA, genome(rs1="CC"))
    assert "rs2" in r["untested"]
    assert r["phenotype"] == "Normal Metabolizer"


def test_no_data():
    assert pgx.call_gene(DATA, genome(rs9="AA"))["status"] == "no_data"


MT_DATA = {
    "gene": "MT-RNR1",
    "locations": [{"id": 1, "dbsnpid": None, "chromosomelocation": "m.1555A>G"}],
    "definitions": [{"id": 10, "name": "Reference", "matchesreferencesequence": True, "structuralvariation": False},
                    {"id": 20, "name": "m.1555A>G", "matchesreferencesequence": False, "structuralvariation": False}],
    "values": [{"alleledefinitionid": 10, "locationid": 1, "variantallele": "A"},
               {"alleledefinitionid": 20, "locationid": 1, "variantallele": "G"}],
    "functions": [{"name": "Reference", "clinicalfunctionalstatus": "normal risk"},
                  {"name": "m.1555A>G", "clinicalfunctionalstatus": "increased risk"}],
    "diplotypes": [],
}


def test_mitochondrial_genes_report_one_copy_not_a_pair():
    """MT DNA is haploid; pairing its alleles would print the same phenotype twice."""
    g = Genome(source_format="test")
    g.add(Call("rs267606617", "MT", 1555, "G"))     # a single-letter call, as MT data arrives
    r = pgx.call_gene(MT_DATA, g)
    assert r["diplotypes"] == ["m.1555A>G"]
    assert r["phenotype"] == "increased risk"


def test_cpic_position_without_an_rsid_is_matched_by_coordinate():
    """CPIC lists the two mitochondrial variants by position only, so they need the map."""
    assert pgx.MT_RSIDS["m.1555A>G"] == "rs267606617"
    g = Genome(source_format="test")
    g.add(Call("rs267606617", "MT", 1555, "A"))
    assert pgx.call_gene(MT_DATA, g)["phenotype"] == "normal risk"
