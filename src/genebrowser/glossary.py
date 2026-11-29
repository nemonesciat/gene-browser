"""Short explanations of the words the app uses, with somewhere to read more.

Reading your own genome throws up a lot of vocabulary — star alleles, heterozygosity,
Yamnaya, Wielbark, intermediate metaboliser — and looking each one up means leaving what you
were doing. These entries are attached to the words themselves wherever they appear, so the
answer is a hover away and curiosity costs nothing.

Each entry is two or three sentences and a link or two. They are deliberately general:
summaries of what a term means, not statements about you. Archaeological cultures in
particular are material cultures — pottery, burial customs, tools — and the people who made
them were not a single genetic population, nor an ancestor of anyone in particular.

Nothing here is fetched from anywhere. The text ships with the app; the links are only
followed if you click one, and reveal nothing but the page you asked for.
"""

from __future__ import annotations

import re
from urllib.parse import quote

W = "https://en.wikipedia.org/wiki/"


def _wiki(title: str) -> list[list[str]]:
    return [["Wikipedia", W + title]]


# term: (explanation, links, other spellings that mean the same thing)
GENETICS: dict[str, tuple] = {
    "allele": (("One of the alternative letters that can appear at a position in DNA. You carry "
               "two alleles at most positions, one from each parent."), _wiki("Allele"), []),
    "heterozygous": (("Carrying two different alleles at a position — one letter from your mother, "
                     "a different one from your father."), _wiki("Zygosity"), ["heterozygote"]),
    "homozygous": ("Carrying the same allele twice, one from each parent.", _wiki("Zygosity"),
                   ["homozygote"]),
    "hemizygous": (("Carrying only one copy of a region, so there is no second copy to mask it. "
                   "Men are hemizygous for most of the X chromosome."), _wiki("Zygosity"), []),
    "heterozygosity": (("The share of tested positions where your two copies differ. It varies by "
                       "ancestry and is a useful check on whether a sample came from one person."),
                       _wiki("Zygosity"), []),
    "SNP": (("A single-nucleotide polymorphism: one position in the genome where people commonly "
            "differ by a single letter. Consumer chips test several hundred thousand of them."),
            _wiki("Single-nucleotide_polymorphism"), ["SNPs"]),
    "rsID": (("The public catalogue number of a variant, like rs4988235. Anyone can look the same "
             "rsID up in dbSNP, ClinVar or the GWAS Catalog."), _wiki("DbSNP"), []),
    "genotype": ("The pair of letters you carry at one position, such as AG.", _wiki("Genotype"), []),
    "haplotype": (("A run of nearby variants that tend to be inherited together, because the "
                  "shuffling between generations rarely cuts between them."), _wiki("Haplotype"), []),
    "haplogroup": (("A named branch of the mitochondrial or Y-chromosome tree. It labels one "
                   "single line of descent — your mother's mother's mother, or your father's "
                   "father's father — not your ancestry as a whole."), _wiki("Haplogroup"), []),
    "autosome": (("Any chromosome other than X and Y: numbers 1 to 22, carried in two copies by "
                 "everyone."), _wiki("Autosome"), ["autosomal", "autosomes"]),
    "mitochondrial DNA": (("A small separate genome inside the cell's energy factories, passed "
                          "from mother to child unchanged except for rare mutations. Everyone has "
                          "it; only mothers pass it on."), _wiki("Mitochondrial_DNA"), ["mtDNA"]),
    "recessive": (("An inheritance pattern where one working copy is enough, so a condition only "
                  "appears when both copies carry a variant."),
                  _wiki("Dominance_(genetics)"), []),
    "dominant": (("An inheritance pattern where one altered copy can be enough to cause a trait or "
                 "condition."), _wiki("Dominance_(genetics)"), []),
    "carrier": (("Someone with one copy of a recessive variant. Carriers are usually unaffected, "
                "but two carriers can have an affected child."),
                _wiki("Genetic_carrier"), []),
    "penetrance": (("How often people with a variant actually develop the associated condition. "
                   "Many variants found in healthy people have low penetrance."),
                   _wiki("Penetrance"), ["incomplete penetrance"]),
    "odds ratio": (("How much more likely an outcome is for people carrying a variant than for "
                   "those without it. An odds ratio of 1.2 is a 20% relative increase, which on a "
                   "small baseline risk is still a small change."), _wiki("Odds_ratio"), []),
    "p-value": (("How surprising a result would be if there were really no association. Genome-wide "
                "studies demand p below 5×10⁻⁸ because they test millions of positions."),
                _wiki("P-value"), []),
    "GWAS": (("A genome-wide association study: comparing hundreds of thousands of positions "
             "between many people to find variants statistically linked to a trait. It finds "
             "associations, not causes."), _wiki("Genome-wide_association_study"), []),
    "polygenic score": (("A single number adding up the small effects of many variants on one "
                        "trait. Useful for comparing groups, weak at predicting any one person, "
                        "and much less accurate outside the population it was built in."),
                        _wiki("Polygenic_score"), ["polygenic risk score", "PGS"]),
    "linkage disequilibrium": (("The tendency of nearby variants to travel together through the "
                               "generations. It is why a tested marker can stand in for an "
                               "untested one close by."), _wiki("Linkage_disequilibrium"), ["LD"]),
    "imputation": (("Filling in untested positions by matching your tested ones against reference "
                   "genomes. It is a statistical guess, accurate for common variants and poor for "
                   "rare ones."), _wiki("Imputation_(genetics)"), ["imputed"]),
    "minor allele frequency": (("How common the rarer of two letters is in a population. Chips are "
                               "accurate for common variants and unreliable for rare ones."),
                               _wiki("Minor_allele_frequency"), ["MAF"]),
    "effect allele": (("The letter a study measured the effect of. Reading a result the wrong way "
                      "round — crediting the other letter — reverses its meaning."), [], []),
    "forward strand": (("DNA has two complementary strands, so the same variant can be written as "
                       "A/G or T/C depending on which one a database used. Everything here is "
                       "written on the reference genome's forward strand."),
                       _wiki("Sense_(molecular_biology)"), ["strand"]),
    "GRCh37": (("A numbered version of the human reference genome, also called hg19. Consumer "
               "files use it, so positions here are GRCh37 positions; GRCh38 numbers them "
               "differently."), _wiki("Reference_genome"), ["hg19", "GRCh38", "genome build"]),
    "runs of homozygosity": (("Long stretches where both your copies are identical, because they "
                             "trace back to one shared ancestor. Everyone has short ones; long "
                             "ones point to recent shared ancestry between a person's parents."),
                             _wiki("Runs_of_homozygosity"), ["ROH"]),
    "centimorgan": (("A unit of genetic distance: a stretch over which the two parental copies are "
                    "shuffled in about 1 meiosis in 100, which in humans averages roughly a "
                    "million letters. Relative matching counts shared centimorgans."),
                    _wiki("Centimorgan"), ["centimorgans", "cM"]),
    "admixture": (("Ancestry from two or more previously separated populations mixing. Admixture "
                  "software estimates what proportions of reference populations best explain a "
                  "genome."), _wiki("Genetic_admixture"), ["admixed"]),
    "introgression": (("Genes entering one population from another by interbreeding — for example "
                      "the Neanderthal DNA carried by people outside Africa."),
                      _wiki("Genetic_introgression"), ["introgressed"]),
    "pseudo-haploid": (("A way of reading ancient DNA too degraded to call both copies: one letter "
                       "is drawn at random at each position. It is why ancient samples are "
                       "compared through allele frequencies rather than genotypes."), [], []),
    "pathogenic": (("ClinVar's label for a variant with enough evidence to be considered "
                   "disease-causing. The label describes the variant in people studied, not the "
                   "certainty of any one chip's reading of it."),
                   [["ClinVar", "https://www.ncbi.nlm.nih.gov/clinvar/docs/clinsig/"]],
                   ["likely pathogenic"]),
    "variant of uncertain significance": (("A variant seen in people with a condition, but without "
                                          "enough evidence to say whether it causes it. Most "
                                          "variants are in this state."),
                                          _wiki("Variant_of_uncertain_significance"), ["VUS"]),
    "false positive": (("A result the chip reported that is not really there. Rare variants are "
                       "the usual culprits: most very rare 'pathogenic' chip calls do not survive "
                       "a proper laboratory test."), [], []),
    "no-call": (("A position where the chip could not read a genotype, usually because the signal "
                "fell between its expected clusters."), [], ["no call", "no-calls"]),
}

PHARMACOGENETICS: dict[str, tuple] = {
    "pharmacogenetics": (("How inherited differences change the way a medicine is handled or how "
                         "well it works. The best-established use is dosing, not deciding whether "
                         "to take a drug."), _wiki("Pharmacogenomics"), ["pharmacogenomics"]),
    "star allele": (("The naming system for versions of a drug-handling gene: *1 is the reference, "
                    "and numbered alleles are defined by specific variants. Your two star alleles "
                    "together make a diplotype, like *1/*2."),
                    [["PharmVar", "https://www.pharmvar.org/"]], ["star alleles", "diplotype"]),
    "CPIC": (("The Clinical Pharmacogenetics Implementation Consortium, which publishes the "
             "allele definitions and prescribing guidance this page uses."),
             [["CPIC", "https://cpicpgx.org/guidelines/"]], []),
    "poor metaboliser": (("Little or no working enzyme. A normal dose of a drug that this enzyme "
                         "clears builds up; a prodrug that it activates may not work."),
                         _wiki("Pharmacogenomics"), ["poor metabolizer"]),
    "intermediate metaboliser": ("Reduced enzyme activity: between normal and poor.",
                                 _wiki("Pharmacogenomics"), ["intermediate metabolizer"]),
    "normal metaboliser": ("The activity most people have, and the one standard doses assume.",
                           _wiki("Pharmacogenomics"),
                           ["normal metabolizer", "extensive metaboliser", "extensive metabolizer"]),
    "rapid metaboliser": (("Higher than usual activity, so a drug is cleared or activated faster "
                          "than standard dosing expects."), _wiki("Pharmacogenomics"),
                          ["rapid metabolizer", "ultrarapid metaboliser", "ultrarapid metabolizer"]),
    "prodrug": (("A medicine given in an inactive form that the body must convert before it works. "
                "Codeine and clopidogrel are the familiar examples, which is why a poor "
                "metaboliser may get little effect."), _wiki("Prodrug"), []),
    "CYP2D6": (("A liver enzyme that handles a fifth to a quarter of common medicines, "
               "including codeine, tamoxifen and many antidepressants. Its gene is copied, "
               "deleted and fused with its neighbour so often that genotyping chips miss those "
               "rearrangements, and so cannot call it reliably."),
               [["CPIC", "https://cpicpgx.org/gene/cyp2d6/"]], []),
    "CYP2C19": (("A liver enzyme that activates clopidogrel and clears several antidepressants and "
                "proton-pump inhibitors."), [["CPIC", "https://cpicpgx.org/gene/cyp2c19/"]], []),
    "CYP2C9": ("A liver enzyme that clears warfarin, phenytoin and many anti-inflammatories.",
               [["CPIC", "https://cpicpgx.org/gene/cyp2c9/"]], []),
    "VKORC1": (("The target of warfarin. A common variant in its promoter means a lower dose is "
               "needed, and it is used alongside CYP2C9 in dosing algorithms."),
               [["CPIC", "https://cpicpgx.org/gene/vkorc1/"]], []),
    "DPYD": (("The enzyme that breaks down the chemotherapy drugs fluorouracil and capecitabine. "
             "Reduced activity can make a standard dose severely toxic, so testing before "
             "treatment is recommended in several countries."),
             [["CPIC", "https://cpicpgx.org/gene/dpyd/"]], []),
    "TPMT": (("An enzyme that clears thiopurine drugs used in leukaemia and autoimmune disease. "
             "Low activity means a standard dose can suppress the bone marrow."),
             [["CPIC", "https://cpicpgx.org/gene/tpmt/"]], []),
    "NUDT15": (("Another enzyme affecting thiopurine tolerance, especially important in people of "
               "East Asian ancestry."), [["CPIC", "https://cpicpgx.org/gene/nudt15/"]], []),
    "SLCO1B1": (("A transporter that carries statins into the liver. Reduced function raises blood "
                "levels of simvastatin and the risk of muscle pain."),
                [["CPIC", "https://cpicpgx.org/gene/slco1b1/"]], []),
    "UGT1A1": (("An enzyme that processes bilirubin and the chemotherapy drug irinotecan. The "
               "common reduced-activity version causes Gilbert's syndrome, a harmless mild "
               "jaundice."), [["CPIC", "https://cpicpgx.org/gene/ugt1a1/"]], []),
    "G6PD": (("An enzyme that protects red blood cells from oxidative stress. Deficiency, common "
             "around the Mediterranean, Africa and South Asia, can cause anaemia after certain "
             "drugs or fava beans."), _wiki("Glucose-6-phosphate_dehydrogenase_deficiency"), []),
    "HLA-B": (("An immune-system gene whose versions decide which molecules the body treats as "
              "foreign. Particular versions cause severe reactions to abacavir, allopurinol and "
              "carbamazepine."), _wiki("HLA-B"), ["HLA-B*57:01", "HLA-B*15:02", "HLA-B*58:01"]),
}

ARCHAEOLOGY: dict[str, tuple] = {
    "Mesolithic": (("The period between the end of the Ice Age and farming: roughly 11,000 to "
                   "6,000 years ago in Europe, and later in the north, where farming arrived "
                   "last. People hunted, fished and gathered."),
                   _wiki("Mesolithic"), ["Mesolithic hunter-gatherers"]),
    "Neolithic": (("The farming period, beginning in the Near East around 9500 BC and reaching "
                  "Europe between about 7000 and 4000 BC. Farming arrived largely with people "
                  "moving, not only ideas spreading."), _wiki("Neolithic"), []),
    "Chalcolithic": (("The Copper Age, between the Neolithic and the Bronze Age: roughly 4500 to "
                     "3000 BC in southeastern Europe, later elsewhere. Not every region is "
                     "given one."), _wiki("Chalcolithic"), ["Copper Age"]),
    "Bronze Age": (("Roughly 3300 to 1200 BC in Europe and the Near East. In Europe it opens with "
                   "large movements of people from the steppe."), _wiki("Bronze_Age"), []),
    "Iron Age": (("Roughly 800 BC to the Roman period in Europe, varying widely by region; "
                 "the Aegean and Near East count from about 1200 BC."),
                 _wiki("Iron_Age"), []),
    "hunter-gatherer": (("People who live by hunting, fishing and gathering rather than farming. "
                        "Europe's hunter-gatherers were not replaced so much as mixed into the "
                        "farming populations that followed."), _wiki("Hunter-gatherer"), []),
    "Western hunter-gatherer": (("The population living in Europe between the Ice Age and farming. "
                                "Several had the combination of dark skin and blue eyes, which is "
                                "how we know those traits were once common together."),
                                _wiki("Western_Hunter-Gatherer"), ["WHG"]),
    "Eastern hunter-gatherer": (("Hunter-gatherers of the Russian forest and steppe zone, one of "
                                "the two sources of the later steppe herders."),
                                _wiki("Eastern_Hunter-Gatherer"), ["EHG"]),
    "Caucasus hunter-gatherer": (("A population of the Caucasus that stayed largely separate "
                                 "through the Ice Age, and later contributed to the steppe "
                                 "herders."), _wiki("Caucasus_hunter-gatherer"), ["CHG"]),
    "Anatolian farmers": (("The first farmers of Anatolia, whose descendants carried farming into "
                          "Europe from about 7000 BC. Most of the farming ancestry of Europeans "
                          "traces to them."), _wiki("Early_European_Farmers"),
                          ["Anatolian Neolithic", "Early European Farmers", "EEF"]),
    "Yamnaya": (("Herders of the Pontic-Caspian steppe, roughly 3300 to 2600 BC, buried under "
                "mounds with wagons and ochre. Their descendants spread across Europe in the "
                "Bronze Age and carried the languages that became Indo-European."),
                _wiki("Yamnaya_culture"), ["Yamna"]),
    "Corded Ware": (("A culture across northern and central Europe from about 2900 BC, named for "
                    "its cord-impressed pottery. Its people carried a large share of steppe "
                    "ancestry."), _wiki("Corded_Ware_culture"), []),
    "Bell Beaker": (("A culture spread across western Europe from about 2800 BC, named for its "
                    "distinctive drinking vessels. It reached Britain around 2450 BC, and "
                    "within a few centuries about 90% of the ancestry of the Neolithic "
                    "population there had been replaced."), _wiki("Beaker_culture"), ["Beaker"]),
    "Linear Pottery culture": (("The first farming culture of central Europe, about 5500 to 4500 "
                               "BC, named for the incised lines on its pots. Known in the "
                               "literature as LBK, from the German Linearbandkeramik."),
                               _wiki("Linear_Pottery_culture"), ["LBK", "Linearbandkeramik"]),
    "Alföld Linear Pottery": (("The eastern Hungarian counterpart of the Linear Pottery culture, "
                              "about 5500 to 4500 BC, abbreviated AVK in the literature. Its "
                              "people farmed the Great Hungarian Plain."),
                              _wiki("Alföld_Linear_Pottery_culture"), ["AVK", "ALP"]),
    "Starčevo": (("One of the first farming cultures of southeastern Europe, about 6200 to 4500 BC, "
                 "spread across the Balkans and into the Carpathian Basin."),
                 _wiki("Starčevo_culture"), ["Starcevo"]),
    "Cardial": (("The earliest farming culture of the western Mediterranean, named for pottery "
                "impressed with cockle shells, spreading along the coast from about 5600 BC."),
                _wiki("Cardium_pottery"), ["Impressed Ware"]),
    "Vinča": (("A late Neolithic culture of the central Balkans, about 5400 to 4500 BC, with large "
              "settlements and some of the earliest copper working in Europe."),
              _wiki("Vinča_culture"), ["Vinca"]),
    "Cucuteni-Trypillia": (("A culture of present-day Romania, Moldova and Ukraine, about 5000 to "
                           "3000 BC. Its later phases built enormous settlements that were "
                           "burned down and rebuilt every few generations."), _wiki("Cucuteni–Trypillia_culture"),
                           ["Trypillia", "Tripolye"]),
    "Funnelbeaker": (("The first farming culture of southern Scandinavia and the north European "
                     "plain, about 4300 to 2800 BC, and the builders of many megalithic tombs."),
                     _wiki("Funnelbeaker_culture"), ["TRB"]),
    "Globular Amphora": (("A culture of central and eastern Europe, about 3400 to 2800 BC, just "
                         "before the steppe expansions."), _wiki("Globular_Amphora_culture"), []),
    "Unetice": (("An early Bronze Age culture of central Europe, about 2300 to 1600 BC, whose "
                "metalworking produced the Nebra sky disc."), _wiki("Únětice_culture"), ["Únětice"]),
    "Maykop": (("A Bronze Age culture of the north Caucasus, about 3700 to 3000 BC, rich in gold "
               "and in contact with both the steppe and the Near East."), _wiki("Maykop_culture"), []),
    "Natufian": (("People of the Levant around 12,500 to 9,500 BC who lived in settled villages "
                 "and harvested wild cereals before farming began — the step just before it."),
                 _wiki("Natufian_culture"), []),
    "Çatalhöyük": (("A very large Neolithic settlement in central Anatolia, about 7100 to 5700 BC, "
                   "whose houses were entered through the roof and whose dead were buried beneath "
                   "the floors."), _wiki("Çatalhöyük"), ["Catalhoyuk"]),
    "Scythians": (("Horse-riding nomads of the Eurasian steppe, roughly 700 to 300 BC, described "
                  "by Herodotus and known for their gold work and kurgan burials."),
                  _wiki("Scythians"), ["Scythian"]),
    "Sarmatians": (("Steppe nomads who followed the Scythians, roughly 500 BC to AD 400, reaching "
                   "the Danube and the edges of the Roman world."), _wiki("Sarmatians"),
                   ["Sarmatian"]),
    "Avars": (("A steppe people who ruled the Carpathian Basin from AD 567 until Charlemagne broke "
              "their power around AD 800. Ancient DNA shows their elite arrived from Inner Asia "
              "within a few generations."), _wiki("Pannonian_Avars"), ["Avar"]),
    "Wielbark": (("An Iron Age culture of northern Poland, roughly AD 1 to 400, associated in the "
                 "archaeological literature with the Goths before their movement south."),
                 _wiki("Wielbark_culture"), []),
    "Lombards": (("A Germanic people who moved from the middle Danube into Italy in AD 568. Their "
                 "cemeteries are among the best studied by ancient DNA."), _wiki("Lombards"),
                 ["Langobard", "Lombard"]),
    "Hallstatt": (("The earlier Iron Age culture of central Europe, about 800 to 450 BC, named "
                  "after a salt-mining site in Austria."), _wiki("Hallstatt_culture"), []),
    "La Tène": (("The later Iron Age culture of central and western Europe, about 450 BC to the "
                "Roman conquest, associated with the Celts and their curvilinear art."),
                _wiki("La_Tène_culture"), ["LaTene"]),
    "kurgan": (("A burial mound raised over a grave, typical of the steppe from the Bronze Age "
               "onwards."), _wiki("Kurgan"), []),
    "Ust'-Ishim": (("A man who lived in western Siberia about 45,000 years ago, whose genome is "
                   "among the oldest modern-human genomes sequenced. His Neanderthal segments "
                   "were still long, which dated the interbreeding."),
                   _wiki("Ust'-Ishim_man"), ["Ust-Ishim", "Ust'Ishim"]),
    "Neanderthal": (("A human population that lived across Europe and western Asia until about "
                    "40,000 years ago. People outside Africa carry 1-2% Neanderthal DNA from "
                    "interbreeding around 47,000 years ago, a date revised by two studies in "
                    "2024."), _wiki("Neanderthal"),
                    ["Neanderthals"]),
    "Denisovan": (("A human population known mainly from DNA rather than bones, identified at "
                  "Denisova Cave in Siberia. Their DNA survives most strongly in Papua New "
                  "Guinea, Aboriginal Australia and some Philippine Negrito groups, where it "
                  "reaches about 5%."), _wiki("Denisovan"), ["Denisovans"]),
}

# AADR group labels are built from a country, a period abbreviation and often a culture, e.g.
# "Hungary_MN_AVK" or "Russia_EBA_Yamnaya". Decoding them turns a code into a sentence.
PERIODS = {
    "UP": "Upper Palaeolithic", "EUP": "Early Upper Palaeolithic", "LUP": "Late Upper Palaeolithic",
    "Paleolithic": "Palaeolithic", "Palaeolithic": "Palaeolithic",
    "Meso": "Mesolithic", "M": "Mesolithic", "Mesolithic": "Mesolithic",
    "N": "Neolithic", "EN": "Early Neolithic", "MN": "Middle Neolithic", "LN": "Late Neolithic",
    "Neolithic": "Neolithic", "Chalcolithic": "Chalcolithic", "Bronze": "Bronze Age",
    "Iron": "Iron Age", "IUP": "Initial Upper Palaeolithic",
    "MLN": "Middle to Late Neolithic", "FN": "Final Neolithic",
    "C": "Chalcolithic", "ChL": "Chalcolithic", "EChL": "Early Chalcolithic",
    "LChL": "Late Chalcolithic", "Eneolithic": "Eneolithic (Copper Age)",
    "BA": "Bronze Age", "EBA": "Early Bronze Age", "MBA": "Middle Bronze Age",
    "LBA": "Late Bronze Age", "MLBA": "Middle to Late Bronze Age", "EMBA": "Early to Middle Bronze Age",
    "IA": "Iron Age", "EIA": "Early Iron Age", "MIA": "Middle Iron Age", "LIA": "Late Iron Age",
    "Medieval": "Medieval", "EMedieval": "Early Medieval", "LateMedieval": "Late Medieval",
    "Antiquity": "Classical antiquity", "Roman": "Roman period", "Hellenistic": "Hellenistic period",
    "HG": "hunter-gatherers", "Modern": "present-day", "Historic": "historical period",
}
# Suffixes AADR adds to a group name.
SUFFIXES = {
    "o": "an outlier: genetically unlike the rest of the group",
    "lc": "lower coverage: less of the genome was read",
    "contam": "flagged for possible contamination",
    "published": "as published, before AADR's own reprocessing",
    "noUDG": "a library prepared without the usual damage repair",
}
_SPLIT = re.compile(r"[_.]")
# AADR marks a second sample from the same person, or a second version of one, on the end.
_TAIL = re.compile(r"[-_](Dup|dup|alt|rel)\d*$")
_TAIL_MEANS = {"dup": "a duplicate: another sample from the same person",
               "alt": "an alternative version of the same sample's data",
               "rel": "closely related to another person in the set"}


def decode_group(label: str) -> dict | None:
    """Turn an AADR group label such as 'Hungary_MN_AVK' into readable parts."""
    if not label:
        return None
    text = label.strip()
    tails = []
    while (m := _TAIL.search(text)):
        tails.append(_TAIL_MEANS[m.group(1).lower()])
        text = text[: m.start()]
    parts = [p for p in _SPLIT.split(text) if p]
    if not parts:
        return None
    out = {"label": label, "place": parts[0].replace("-", " "), "period": "", "rest": [],
           "notes": tails}
    for p in parts[1:]:
        if p in PERIODS and not out["period"]:
            out["period"] = PERIODS[p]
        elif p in SUFFIXES:
            out["notes"].append(SUFFIXES[p])
        elif p.startswith("o") and len(p) > 1 and p[1:].isdigit():
            out["notes"].append(SUFFIXES["o"])
        else:
            out["rest"].append(p)
    # Does any part name a culture the glossary knows?
    for p in out["rest"] + parts:
        hit = lookup(p.replace("-", " "))
        if hit:
            out["culture"] = hit
            break
    return out


_CAMEL = re.compile(r"(?<=[a-z])(?=[A-Z])")


def _words(token: str) -> str:
    """'IronGates' reads as 'Iron Gates'; AADR runs such names together."""
    return _CAMEL.sub(" ", token.replace("-", " ")).strip()


def describe_group(label: str) -> dict | None:
    """A readable card for an ancient-sample label such as 'Georgia_KotiasKlde_Mesolithic'."""
    g = decode_group(label)
    if g is None:
        return None
    culture = " ".join(_words(p) for p in g["rest"])
    entry = g.get("culture")
    out = {"label": label, "place": _words(g["place"]), "period": g["period"],
           "culture": culture, "notes": g["notes"],
           "text": entry["text"] if entry else "",
           "links": entry["links"] if entry else []}
    if culture:
        query = f"{culture} {out['place']} archaeology"
        out["search"] = ("https://en.wikipedia.org/w/index.php?search="
                         + quote(query, safe=""))
    return out


def _entries() -> list[dict]:
    rows = []
    for kind, table in (("genetics", GENETICS), ("medicines", PHARMACOGENETICS),
                        ("people & periods", ARCHAEOLOGY)):
        for term, (text, links, also) in table.items():
            rows.append({"term": term, "kind": kind, "text": text,
                         "links": [list(x) for x in links], "also": list(also)})
    return rows


_BY_NAME: dict[str, dict] = {}


def lookup(word: str) -> dict | None:
    if not _BY_NAME:
        for e in _entries():
            for name in [e["term"], *e["also"]]:
                _BY_NAME.setdefault(name.lower(), e)
    return _BY_NAME.get((word or "").strip().lower())


def payload() -> dict:
    return {"entries": _entries(), "periods": PERIODS, "suffixes": SUFFIXES}
