"""Build the shipped skin-colour weighting from Walsh et al. 2017, Table 2.

Source
------
Walsh S, Chaitanya L, Breslin K, Muralidharan C, Bronikowska A, Pospiech E, Koller J,
Kovatsi L, Wollstein A, Branicki W, Liu F, Kayser M (2017). "Global skin colour prediction
from DNA." Human Genetics 136(7):847-863. doi:10.1007/s00439-017-1808-5
Published open access under CC BY; Table 2 is transcribed below.

What this is, and what it is not
--------------------------------
Table 2 prints the beta coefficients of the 36-SNP model for five skin colour categories,
each fitted as that category versus the rest. It does **not** print the intercepts, and
neither does the supplementary material that is publicly reachable. Without intercepts a
logistic model cannot produce a probability: the linear predictor floats on an unknown
offset. So this builds a weighting, not a predictor, and `genebrowser.skin` reports where
a genotype leans rather than how likely a category is. Anything claiming a percentage
here would be invented.

Twelve of the 180 published betas are perfect-separation artifacts - values from 11.8 to
23.2 attached to p-values above 0.99, which arise when an allele is simply absent from a
category in the training set. They are flagged `unstable` and left out of the sum, since
in a plain weighted score they would swamp every real coefficient. The threshold is safe
by a wide margin: no beta with p <= 0.9 exceeds 3.38 in absolute value.

Strand
------
The alleles below are as Table 2 prints them. Four of them are written on the opposite
strand to Ensembl's forward representation, so each one is checked against the forward
allele string for its rsID and the forward spelling is what gets shipped. A marker whose
allele matches neither strand fails the build rather than shipping a silent sign flip.

Usage: python scripts/build_skin_model.py
"""

import json
import sys
import time
from datetime import date
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from build_proxies import API, get_json

from genebrowser import ancestry

OUT = ROOT / "src" / "genebrowser" / "data" / "skin_model.json"
CATEGORIES = ["very_pale", "pale", "intermediate", "dark", "black"]
CATEGORY_NAMES = {"very_pale": "Very pale", "pale": "Pale", "intermediate": "Intermediate",
                  "dark": "Dark", "black": "Dark to black"}
UNSTABLE_BETA = 5.0    # above this, with a p-value this high, the fit has separated
UNSTABLE_P = 0.9
COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}
POP_PREFIX = "1000GENOMES:phase_3:"
MIN_SEGREGATING = 0.005   # an allele below this in every reference population is not the pair

# Three of the 36 sites are palindromic (C/G or A/T), where the published letter and its
# complement are both valid alleles and the strand cannot be recovered from the data. These
# are resolved from the Walsh lab's own converter for consumer array files
# (thewalsh.lab.iupui.edu/tools/hps-23andmelivingdnatemplate-convert.r), which scores
# forward-strand genotypes directly: its column named rs12913832_T, for instance, maps AA to
# two copies, so the name carries the assay strand while the arithmetic is forward. That
# converter agrees with the Ensembl-resolved allele at all 33 non-palindromic sites, which is
# what makes it trustworthy for the three it cannot be checked on.
PALINDROMIC_FORWARD = {"rs16891982": "C", "rs6119471": "G", "rs1545397": "T"}

# rank, rsID, allele the beta counts, gene, consequence, betas, p-values
# Columns in published order: Very Pale, Pale, Intermediate, Dark, Dark-Black.
TABLE2 = [
    ( 1, "rs1426654", "G", "SLC24A5", "missense",
     (15.5, 17.7, 1.2, 0.377, -2.36),
     (0.9942928, 0.993404, 2.77e-05, 0.319734, 0.0004942)),
    ( 2, "rs12203592", "T", "IRF4", "intronic",
     (-0.751, -0.216, 0.599, 0.992, 1.35),
     (1.58e-05, 0.0474, 7.14e-07, 0.1763, 0.3978746)),
    ( 3, "rs1805007", "T", "MC1R", "missense",
     (-1.35, -0.171, 0.747, -0.00943, 3.38),
     (4.51e-05, 0.381957, 0.0005226, 0.988182, 0.0676266)),
    ( 4, "rs1800414", "C", "OCA2", "missense",
     (-0.97, 0.31, -0.705, 0.0653, 23.2),
     (0.0585353, 0.509712, 0.0816092, 0.940198, 0.9965547)),
    ( 5, "rs16891982", "C", "SLC45A2", "missense",
     (0.0622, 0.693, 0.0497, -0.596, -0.987),
     (0.9162894, 0.022566, 0.8310418, 0.167571, 0.2208321)),
    ( 6, "rs1667394", "C", "HERC2", "intronic",
     (0.234, 0.789, -0.712, -0.373, 0.157),
     (0.511466, 1.51e-06, 6.69e-06, 0.439589, 0.868159)),
    ( 7, "rs1805008", "T", "MC1R", "missense",
     (-0.413, -0.576, 0.5, 17.8, 14.6),
     (0.2408292, 0.002058, 0.0089664, 0.996328, 0.994609)),
    ( 8, "rs1800407", "A", "OCA2", "missense",
     (-0.506, -0.437, 0.416, 1.44, 0.147),
     (0.1424749, 0.023029, 0.0317966, 0.058356, 0.9215988)),
    ( 9, "rs11547464", "A", "MC1R", "missense",
     (-1.01, 0.261, -0.113, 19.2, -1.26),
     (0.1458374, 0.543709, 0.7867291, 0.998487, 0.6761456)),
    (10, "rs885479", "T", "MC1R", "missense",
     (-0.267, -0.19, -0.14, -0.308, 0.0636),
     (0.5489678, 0.413344, 0.5139418, 0.56802, 0.9574336)),
    (11, "rs2228479", "A", "MC1R", "missense",
     (-0.492, -0.193, 0.232, 0.663, -0.725),
     (0.1144651, 0.247803, 0.1706836, 0.286954, 0.5266929)),
    (12, "rs1042602", "T", "TYR", "missense",
     (-0.26, -0.017, 0.0025, -0.229, 1.3),
     (0.1929436, 0.862792, 0.9796564, 0.5263, 0.0915205)),
    (13, "rs1805006", "A", "MC1R", "missense",
     (-1.07, -0.539, 1.54, 16.8, 11.8),
     (0.0761868, 0.265437, 0.043044, 0.998875, 0.9987211)),
    (14, "rs6059655", "A", "RALY", "intronic",
     (-0.56, -0.102, 0.29, 18.0, 1.9),
     (0.0544301, 0.570206, 0.1350065, 0.996243, 0.6150876)),
    (15, "rs2238289", "C", "HERC2", "intronic",
     (-0.302, -0.619, 0.548, -0.365, -0.617),
     (0.5552944, 0.01014, 0.0137588, 0.453662, 0.5492788)),
    (16, "rs8051733", "C", "DEF8", "intronic",
     (-0.0514, -0.275, 0.317, -0.0109, -0.759),
     (0.8332057, 0.019515, 0.0062002, 0.973421, 0.2163218)),
    (17, "rs1129038", "G", "HERC2", "UTR",
     (-0.0222, 0.537, -0.367, -1.33, 1.38),
     (0.9665727, 0.017675, 0.0784101, 0.010994, 0.285247)),
    (18, "rs1110400", "C", "MC1R", "missense",
     (0.528, -0.973, 0.983, 17.1, 13.2),
     (0.5208184, 0.021921, 0.0349447, 0.998621, 0.9981779)),
    (19, "rs1126809", "A", "TYR", "missense",
     (-1.09, 0.171, 0.0375, 0.0351, -1.06),
     (0.0009996, 0.323763, 0.8266796, 0.94582, 0.3860315)),
    (20, "rs12913832", "A", "HERC2", "intronic",
     (0.55, -0.0713, -0.0145, -0.0363, -1.35),
     (0.2901178, 0.731546, 0.9403802, 0.940461, 0.28026)),
    (21, "rs1393350", "T", "TYR", "intronic",
     (0.139, -0.276, 0.237, -0.746, 1.99),
     (0.6145368, 0.059699, 0.1099633, 0.089607, 0.1174444)),
    (22, "rs3212355", "A", "MC1R", "UTR",
     (17.1, 0.389, -0.235, -1.34, 0.269),
     (0.998324, 0.478824, 0.6234064, 0.063992, 0.8913592)),
    (23, "rs2378249", "C", "PIGU", "intronic",
     (-0.234, 0.0401, 0.0967, -0.0354, 0.127),
     (0.3312696, 0.760401, 0.4565752, 0.922082, 0.839637)),
    (24, "rs28777", "C", "SLC45A2", "intronic",
     (-0.351, 0.48, 0.215, -1.32, 0.248),
     (0.5680952, 0.15932, 0.3840998, 0.001628, 0.7438982)),
    (25, "rs12441727", "A", "OCA2", "intronic",
     (-0.515, 0.335, -0.0881, -0.81, -0.174),
     (0.1294029, 0.061498, 0.5922469, 0.036732, 0.8160609)),
    (26, "rs6119471", "C", "ASIP", "intronic",
     (-0.453, 1.09, 0.989, 0.807, -0.75),
     (0.6352219, 0.13888, 0.0180537, 0.078096, 0.373023)),
    (27, "rs2402130", "G", "SLC24A4", "intronic",
     (0.0652, 0.127, -0.0601, 0.393, -0.5),
     (0.7651712, 0.280665, 0.608181, 0.260224, 0.4372495)),
    (28, "rs17128291", "C", "SLC24A4", "intronic",
     (-0.319, 0.00118, 0.03, 0.152, 2.42),
     (0.1218117, 0.99181, 0.7983005, 0.755635, 0.1352896)),
    (29, "rs12896399", "T", "SLC24A4", "intergenic",
     (-0.0927, -0.0805, 0.0794, 0.272, -0.0266),
     (0.6156681, 0.397458, 0.4051686, 0.40895, 0.9688827)),
    (30, "rs6497292", "C", "HERC2", "intronic",
     (0.3, 0.169, -0.195, 0.749, -0.674),
     (0.585069, 0.511455, 0.3963796, 0.097886, 0.3594738)),
    (31, "rs1470608", "T", "OCA2", "intronic",
     (0.009, -0.248, 0.275, 0.861, -0.699),
     (0.9797841, 0.177785, 0.1103997, 0.042551, 0.3548479)),
    (32, "rs683", "G", "TYRP1", "intronic",
     (-0.0623, 0.0305, 0.0817, -0.401, -0.0245),
     (0.7246088, 0.738261, 0.3761086, 0.204862, 0.9725941)),
    (33, "rs12821256", "G", "KITLG", "intergenic",
     (0.0169, -0.289, 0.238, -0.519, 2.36),
     (0.955171, 0.066387, 0.1394087, 0.394784, 0.2742918)),
    (34, "rs1545397", "T", "OCA2", "intronic",
     (-0.185, 0.107, -0.122, -0.132, 0.0282),
     (0.5744969, 0.502868, 0.4187563, 0.743928, 0.9732721)),
    (35, "rs3114908", "A", "ANKRD11", "intronic",
     (-0.0648, -0.041, 0.109, -0.57, 0.199),
     (0.7409674, 0.689547, 0.2902776, 0.06615, 0.7600475)),
    (36, "rs10756819", "G", "BNC2", "intronic",
     (0.317, -0.0526, 0.0885, 0.0741, -0.789),
     (0.0850126, 0.565598, 0.3303634, 0.784686, 0.1844509)),
]


def site(rsid: str) -> tuple[set[str], dict[str, dict[str, float]]]:
    """The alleles that actually segregate here, and each population's frequencies.

    dbSNP's allele string is not usable for a strand check on its own: twenty of these
    thirty-six sites list three or four alleles, and rs3114908 lists all four, so every
    letter and its complement are "present" and a reversed allele can never be detected.
    The alleles observed in 1000 Genomes are the real pair, so they are what the published
    allele is reconciled against.

    The result is keyed by population rather than by allele on purpose. Ensembl lists an
    allele only in the populations where it was seen, so averaging over the populations that
    mention it counts only the places it is common: that read rs12913832's blue-eye allele
    at 82% worldwide. A population that reports the site but not this allele is a true zero.
    """
    data = get_json(f"{API}/variation/human/{rsid}?pops=1") or {}
    by_pop: dict[str, dict[str, float]] = {}
    for row in data.get("populations", []):
        name = str(row.get("population", ""))
        if not name.startswith(POP_PREFIX):
            continue
        code, a = name[len(POP_PREFIX):], row.get("allele")
        if a in COMPLEMENT and code in ancestry.POP_INFO:        # the 26 populations only
            by_pop.setdefault(code, {})[a] = float(row.get("frequency") or 0.0)
    peak: dict[str, float] = {}
    for per in by_pop.values():
        for a, f in per.items():
            peak[a] = max(peak.get(a, 0.0), f)
    return {a for a, f in peak.items() if f >= MIN_SEGREGATING}, by_pop


def mean_dosage(by_pop: dict[str, dict[str, float]], allele: str) -> tuple[float, int]:
    """Mean copies of ``allele`` per person across the reference populations."""
    if not by_pop:
        return 0.0, 0
    vals = [per.get(allele, 0.0) for per in by_pop.values()]
    return round(2 * sum(vals) / len(vals), 5), len(vals)


def main() -> None:
    variants, flips, failures = {}, [], []
    for rank, rsid, allele, gene, consequence, betas, ps in TABLE2:
        fwd, freqs = site(rsid)
        if not fwd:
            failures.append(f"{rsid}: Ensembl returned no alleles")
            continue
        pair = sorted(fwd)
        palindromic = len(pair) == 2 and COMPLEMENT[pair[0]] == pair[1]
        if palindromic:
            if rsid not in PALINDROMIC_FORWARD:
                failures.append(f"{rsid}: palindromic ({'/'.join(pair)}) with no resolution; "
                                "strand cannot be read off the alleles")
                continue
            resolved = PALINDROMIC_FORWARD[rsid]
            if resolved != allele:
                flips.append(f"{rsid}: {allele} -> {resolved} (palindromic)")
        elif allele in fwd:
            resolved = allele
        elif COMPLEMENT[allele] in fwd:
            resolved = COMPLEMENT[allele]
            flips.append(f"{rsid}: {allele} -> {resolved}")
        else:
            failures.append(f"{rsid}: published allele {allele} is on neither strand of "
                            f"{'/'.join(sorted(fwd))}")
            continue
        weights = {}
        for cat, b, p in zip(CATEGORIES, betas, ps, strict=True):
            weights[cat] = {"beta": b, "p": p,
                            "unstable": abs(b) > UNSTABLE_BETA and p > UNSTABLE_P}
        # The mean dosage of the counted allele across the 26 reference populations, which
        # gives the score a defined zero: carrying none of a common allele has to count as
        # below average, not as nothing. Without this, every contribution is >= 0 and a
        # category can read high purely because the opposing alleles contribute zero.
        dosage, n_pops = mean_dosage(freqs, resolved)
        variants[rsid] = {"rank": rank, "allele": resolved, "published_allele": allele,
                          "gene": gene, "consequence": consequence, "weights": weights,
                          # The forward allele pair, so a genotype read on the other strand can
                          # be recognised and complemented instead of silently counting zero.
                          "alleles": pair, "mean_dosage": dosage,
                          "populations": n_pops, "palindromic": palindromic}
        time.sleep(0.05)

    if failures:
        print("FAILED - the published allele could not be placed on the forward strand:")
        for f in failures:
            print("  " + f)
        raise SystemExit(1)

    n_unstable = sum(w["unstable"] for v in variants.values() for w in v["weights"].values())
    OUT.write_text(json.dumps({
        "_meta": {
            "source": "Walsh et al. 2017, Human Genetics 136:847-863, Table 2",
            "doi": "10.1007/s00439-017-1808-5",
            "licence": "CC BY",
            "built": date.today().isoformat(),
            "variants": len(variants),
            "unstable_weights": n_unstable,
            "note": ("Beta coefficients only; the paper does not publish the model "
                     "intercepts, so these weights cannot yield probabilities."),
        },
        "categories": CATEGORIES,
        "category_names": CATEGORY_NAMES,
        "variants": variants,
    }, indent=1, sort_keys=True), encoding="utf-8")
    print(f"wrote {OUT.relative_to(ROOT)}: {len(variants)} variants, "
          f"{n_unstable} unstable weights excluded from scoring")
    if flips:
        print(f"strand-corrected {len(flips)}: " + "; ".join(flips))


if __name__ == "__main__":
    main()
