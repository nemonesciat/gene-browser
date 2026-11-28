"""End-to-end: tiny fake public databases -> analysis -> HTML report."""

from click.testing import CliRunner
from conftest import write

from genebrowser import analyze, report, store
from genebrowser.cli import main
from genebrowser.parsers import load_genome
from genebrowser.sources import clinvar, gwas, pgs

CLINVAR_COLS = ["AlleleID", "Type", "Name", "GeneID", "GeneSymbol", "HGNC_ID",
                "ClinicalSignificance", "ClinSigSimple", "LastEvaluated", "RS# (dbSNP)",
                "nsv/esv (dbVar)", "RCVaccession", "PhenotypeIDS", "PhenotypeList", "Origin",
                "OriginSimple", "Assembly", "ChromosomeAccession", "Chromosome", "Start", "Stop",
                "ReferenceAllele", "AlternateAllele", "Cytogenetic", "ReviewStatus",
                "NumberSubmitters", "Guidelines", "TestedInGTR", "OtherIDs", "SubmitterCategories",
                "VariationID", "PositionVCF", "ReferenceAlleleVCF", "AlternateAlleleVCF"]


def clinvar_row(**kw):
    base = dict.fromkeys(CLINVAR_COLS, "-")
    base.update(kw)
    return "\t".join(str(base[c]) for c in CLINVAR_COLS)


def make_clinvar(tmp_path):
    rows = [
        clinvar_row(Name="F5 R534Q", GeneSymbol="F5", ClinicalSignificance="Pathogenic",
                    **{"RS# (dbSNP)": "6025"}, PhenotypeList="Thrombophilia", Assembly="GRCh37",
                    Chromosome="1", ReviewStatus="criteria provided, multiple submitters, no conflicts",
                    VariationID="642", PositionVCF="169519049", ReferenceAlleleVCF="C",
                    AlternateAlleleVCF="T"),
        clinvar_row(Name="CYP2C9*3", GeneSymbol="CYP2C9", ClinicalSignificance="drug response",
                    **{"RS# (dbSNP)": "1057910"}, PhenotypeList="warfarin response", Assembly="GRCh37",
                    Chromosome="10", ReviewStatus="reviewed by expert panel", VariationID="17",
                    PositionVCF="96741053", ReferenceAlleleVCF="A", AlternateAlleleVCF="C"),
        clinvar_row(Name="benign thing", ClinicalSignificance="Benign", **{"RS# (dbSNP)": "4680"},
                    Assembly="GRCh37", ReviewStatus="criteria provided, single submitter",
                    ReferenceAlleleVCF="G", AlternateAlleleVCF="A"),
        clinvar_row(Name="GRCh38 dup", ClinicalSignificance="Pathogenic", **{"RS# (dbSNP)": "6025"},
                    Assembly="GRCh38", ReviewStatus="practice guideline",
                    ReferenceAlleleVCF="C", AlternateAlleleVCF="T"),
    ]
    return write(tmp_path, "vs.txt", "\t".join(CLINVAR_COLS) + "\n" + "\n".join(rows) + "\n")


def make_synthetic_with_carrier(synthetic_file):
    text = synthetic_file.read_text().replace("rs6025\t1\t169519049\tCC", "rs6025\t1\t169519049\tCT")
    synthetic_file.write_text(text)
    return synthetic_file


GWAS = (
    "DISEASE/TRAIT\tMAPPED_TRAIT\tSTRONGEST SNP-RISK ALLELE\tSNPS\tP-VALUE\tOR or BETA\t"
    "95% CI (TEXT)\tMAPPED_GENE\tPUBMEDID\tRISK ALLELE FREQUENCY\tSTUDY\n"
    "Coffee consumption\tcoffee consumption\trs762551-A\trs762551\t2E-10\t0.05\t[0.03-0.07] unit increase\tCYP1A2\t1\t0.7\tx\n"
    "Type 2 diabetes\ttype 2 diabetes mellitus\trs7903146-T\trs7903146\t1E-50\t1.4\t[1.3-1.5]\tTCF7L2\t2\t0.3\tx\n"
    "Weak thing\tweak\trs4680-A\trs4680\t1E-3\t1.01\t\tCOMT\t3\t0.5\tx\n"
    "Unknown allele\tfoo\trs671-?\trs671\t1E-20\t2\t\tALDH2\t4\t\tx\n"
)

PGS = """###PGS CATALOG SCORING FILE
#pgs_id=PGS999999
#pgs_name=TEST_SCORE
#trait_reported=Test trait
#weight_type=beta
#genome_build=GRCh37
rsID\tchr_name\tchr_position\teffect_allele\tother_allele\teffect_weight\tallelefrequency_effect
rs4988235\t2\t136608646\tA\tG\t0.5\t0.5
rs1801133\t1\t11856378\tA\tG\t0.2\t0.4
rs9939609\t16\t53820527\tA\tT\t9.9\t0.4
rs7903146\t10\t114758349\tT\tC\t0.3\t0.3
rs0000001\t1\t1\tA\tG\t1.0\t0.1
"""


def test_full_pipeline(tmp_path, synthetic_file):
    con = store.connect()
    assert clinvar.import_file(make_clinvar(tmp_path), con) == 2
    assert gwas.import_file(write(tmp_path, "gwas.tsv", GWAS), con) == 2
    assert pgs.import_file(write(tmp_path, "pgs.txt", PGS), con) == "PGS999999"
    con.close()

    g = load_genome(make_synthetic_with_carrier(synthetic_file))
    a = analyze.run(g)

    # Benign and GRCh38 rows are excluded at import; CYP2C9*3 is imported but the
    # synthetic genome is AA (0 copies of C), so only the F5 carrier call matches.
    assert [(h.gene, h.copies) for h in a.clinvar] == [("F5", 1)]

    traits = {grp.trait for grp in a.gwas}
    assert traits == {"coffee consumption", "type 2 diabetes mellitus"}

    (score,) = a.pgs
    assert score.matched == 3 and score.total_variants == 5  # A/T palindrome skipped
    assert abs(score.raw_score - (0.5 * 1 + 0.2 * 1 + 0.3 * 1)) < 1e-9
    assert score.percentile is not None

    html = report.render_html(a, "synthetic")
    assert "Not medical advice" in html and "PGS999999" in html and "Thrombophilia" in html
    assert "<script src" not in html  # report must be self-contained / offline


def test_cli_analyze(synthetic_file, tmp_path):
    out = tmp_path / "r.html"
    res = CliRunner().invoke(main, ["analyze", str(synthetic_file), "-o", str(out), "--json",
                                    str(tmp_path / "r.json")])
    assert res.exit_code == 0, res.output
    assert out.exists() and (tmp_path / "r.json").exists()
    assert "not installed" in res.output


def test_cli_traits_and_info(synthetic_file):
    r = CliRunner().invoke(main, ["traits"])
    assert r.exit_code == 0 and "lactase_persistence" in r.output
    r = CliRunner().invoke(main, ["info", str(synthetic_file)])
    assert r.exit_code == 0 and "XY" in r.output
