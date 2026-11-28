from genebrowser import carrier, risk, store
from genebrowser.analyze import ClinVarHit
from genebrowser.curated import TraitResult, load_traits


def db():
    con = store.connect()
    con.executemany("INSERT INTO disease_inheritance VALUES (?,?,?)", [
        ("OMIM:603903", "recessive", 0), ("OMIM:162200", "dominant", 1), ("OMIM:256000", "recessive", 0)])
    rows = [
        ("rs334", "11", 5248232, "T", "A", "HBB", "", "Pathogenic", "x", 2,
         "Malaria, susceptibility to|Hb SS disease", 1, 0.004, "ExAC", "|OMIM:603903"),
        ("rsNF1", "17", 1, "C", "T", "NF1", "", "Pathogenic", "x", 2,
         "Neurofibromatosis, type 1", 2, 0.01, "ExAC", "OMIM:162200"),
        ("rsMT", "MT", 1, "A", "G", "MT-ND5", "", "Pathogenic", "x", 2,
         "Leigh syndrome", 3, None, None, "OMIM:256000"),
    ]
    con.executemany("INSERT INTO clinvar (rsid, chrom, pos, ref, alt, gene, name, significance, "
                    "review_status, stars, phenotypes, variation_id, af, af_source, disease_ids) "
                    "VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)", rows)
    return con


def hit(rsid, gene, copies, alt):
    return ClinVarHit(rsid=rsid, gene=gene, name="", significance="Pathogenic", stars=2,
                      review_status="", phenotypes=[], genotype="", copies=copies,
                      variation_id=0, alt=alt, qc={"level": "plausible"})


def test_recessive_single_copy_is_carrier_named_after_disease():
    (f,) = carrier.classify([hit("rs334", "HBB", 1, "A")], db(), male=False)
    assert f.status == "carrier" and "Hb SS disease" in f.headline and "susceptibility" not in f.headline


def test_recessive_two_copies():
    (f,) = carrier.classify([hit("rs334", "HBB", 2, "A")], db(), male=False)
    assert f.status == "two_copies"


def test_dominant_mentions_incomplete_penetrance():
    (f,) = carrier.classify([hit("rsNF1", "NF1", 1, "T")], db(), male=False)
    assert f.status == "dominant" and "incomplete penetrance" in f.meaning


def test_mtdna_variant_is_mitochondrial_even_if_condition_also_recessive():
    (f,) = carrier.classify([hit("rsMT", "MT-ND5", 2, "G")], db(), male=True)
    assert f.status == "mitochondrial"


def test_odds_ratio_orientation_and_median():
    con = store.connect()
    con.executemany("INSERT INTO gwas VALUES (?,?,?,?,?,?,?,?,?,?,?)", [
        ("rs1", "T", "t2d", "type 2 diabetes", "", 1e-9, 1.4, "[1.3-1.5]", 0.3, "", ""),
        ("rs1", "A", "t2d", "type 2 diabetes", "", 1e-9, 1.3, "[1.2-1.4]", 0.3, "", ""),  # opposite strand
        ("rs1", "C", "t2d", "type 2 diabetes", "", 1e-9, 0.7, "[0.6-0.8]", 0.7, "", ""),  # other allele
        ("rs1", "T", "t2d", "type 2 diabetes", "", 1e-9, 0.2, "[0.1-0.3] unit increase", 0.3, "", ""),  # beta
    ])
    or_, n = risk.odds_ratio(con, "rs1", "T", "type 2 diabetes")
    assert n == 3 and abs(or_ - 1.4) < 1e-9  # median of 1.4, 1.3, 1/0.7


def test_attach_relative_odds():
    con = store.connect()
    con.execute("INSERT INTO gwas VALUES ('rs7903146','T','t2d','type 2 diabetes','',1e-9,1.5,'[1.4-1.6]',0.3,'','')")
    t = next(t for t in load_traits() if t.id == "type2_diabetes_tcf7l2")
    r = TraitResult(trait=t, status="called", genotypes={"rs7903146": "TT"})
    risk.attach([r], con)
    assert r.risk["copies"] == 2 and r.risk["relative_odds"] == 2.25
