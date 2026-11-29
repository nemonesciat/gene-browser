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
                              "about 5300 to 4900 BC, abbreviated AVK in the literature. Its "
                              "people farmed the Great Hungarian Plain."),
                              _wiki("Alföld_Linear_Pottery_culture"), ["AVK", "ALP"]),
    "Starčevo": (("One of the first farming cultures of southeastern Europe, about 6200 to 4500 BC, "
                 "spread across the Balkans and into the Carpathian Basin."),
                 _wiki("Starčevo_culture"), ["Starcevo"]),
    "Cardial": (("The earliest farming culture of the western Mediterranean, named for pottery "
                "impressed with cockle shells. It appears in the Adriatic by about 6400 BC "
                "and reaches Iberia around 5600 to 5400 BC, travelling by sea along the "
                "coast."),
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
    "Viking Age": (("Roughly AD 793 to 1066 in northern Europe, when Scandinavian seafarers "
                    "raided, traded and settled from Newfoundland to the Volga. Ancient DNA from "
                    "Viking-age graves shows crews of mixed and sometimes local origin."),
                   _wiki("Viking_Age"), ["Viking", "Vikings"]),
    "Anglo-Saxon": (("The people and period in Britain between the end of Roman rule and the "
                     "Norman conquest, roughly AD 450 to 1066. Ancient DNA points to substantial "
                     "migration from the North Sea coast of the continent, varying by region."),
                    _wiki("Anglo-Saxons"), ["Saxon", "Anglo Saxon"]),
    "Migration Period": (("Roughly AD 375 to 568 in Europe, when Goths, Vandals, Lombards and "
                          "others moved into and across the collapsing western Roman empire."),
                         _wiki("Migration_Period"), []),
    "Late Antiquity": (("The transition from the classical world to the medieval one, roughly AD "
                        "250 to 750."), _wiki("Late_antiquity"), []),
    "Imperial Rome": (("The Roman empire, 27 BC to the fifth century AD. Genomes from the city "
                       "itself show a population drawn from across the Mediterranean, especially "
                       "its eastern end."), _wiki("Roman_Empire"),
                      ["Imperial Roman", "ImperialRoman"]),
    "Punic": (("The Carthaginian world of the western Mediterranean, roughly 800 to 146 BC. Its "
               "cities were founded as Phoenician colonies from the Levant, but ancient DNA "
               "from Punic burials shows populations largely of local and wider "
               "Mediterranean ancestry: the culture spread much further than the people "
               "did."), _wiki("Punic_people"),
              ["Phoenician"]),
    "Sintashta": (("A Bronze Age culture of the southern Urals, about 2200 to 1900 BC, whose "
                   "graves hold the earliest known chariots. It is closely tied to the spread of "
                   "the Indo-Iranian languages."), _wiki("Sintashta_culture"), []),
    "Andronovo": (("A broad Bronze Age horizon across the Kazakh steppe and southern Siberia, "
                   "about 2000 to 1150 BC, which grew out of the Sintashta world."),
                  _wiki("Andronovo_culture"), []),
    "Srubnaya": (("The Timber-grave culture of the Volga and Don steppe, about 1900 to 1200 "
                  "BC, named for the wooden chambers in its burial mounds."),
                 _wiki("Srubnaya_culture"), ["Srubnaya-Alakulskaya"]),
    "Saka": (("Iranian-speaking steppe nomads of Central Asia, the eastern relatives of the "
              "Scythians, from roughly 900 BC into the early centuries AD. Saka states "
              "lasted far longer in the Tarim Basin."), _wiki("Saka"), []),
    "Sredny Stog": (("A culture of the Dnieper-Don steppe, about 4500 to 3500 BC, usually seen as "
                     "a forerunner of the Yamnaya. AADR spells it Serednii Stih."),
                    _wiki("Sredny_Stog_culture"), ["SeredniiStih", "Serednii Stih"]),
    "Samara culture": (("An Eneolithic culture of the middle Volga, about 5000 BC, among the "
                        "earliest in the region with herded livestock."),
                       _wiki("Samara_culture"), []),
    "Nuragic": (("The Bronze and Iron Age culture of Sardinia, about 1800 to 238 BC, named for "
                 "its thousands of stone towers. Sardinians retain more early-farmer ancestry "
                 "than any other present-day European population."),
                _wiki("Nuragic_civilization"), []),
    "Ertebølle": (("The last hunter-gatherers of southern Scandinavia, about 5300 to 3950 BC, "
                   "living on shellfish and fish in large coastal settlements while farming had "
                   "already reached central Europe."), _wiki("Ertebølle_culture"), ["Ertebolle"]),
    "Lengyel": (("A late Neolithic culture of central Europe, about 5000 to 4000 BC, known for "
                 "painted pottery and circular ditched enclosures."), _wiki("Lengyel_culture"), []),
    "Gumelnița": (("A Copper Age culture of the lower Danube, about 4700 to 3900 BC, part of the "
                   "same world as Varna."), _wiki("Gumelnița–Karanovo_culture"), ["Gumelnita"]),
    "Varna": (("A Copper Age cemetery on the Bulgarian coast, about 4600 to 4200 BC, holding the "
               "oldest known hoard of worked gold and some of the earliest clear evidence "
               "of social hierarchy."),
              _wiki("Varna_culture"), []),
    "Bodrogkeresztúr": (("A Copper Age culture of the Carpathian Basin, about 4000 to 3600 BC."),
                        _wiki("Bodrogkeresztúr_culture"), ["Bodrogkeresztur"]),
    "Trzciniec": (("A Bronze Age culture of Poland, western Ukraine and Belarus, roughly 1900 to 1200 "
                  "BC, with some datings starting it several centuries earlier."),
                  _wiki("Trzciniec_culture"), []),
    "Iron Gates": (("A gorge on the Danube between Serbia and Romania, where Mesolithic "
                    "fisher-gatherers lived in settlements like Lepenski Vir for thousands of "
                    "years, and met the first farmers without immediately being replaced."),
                   _wiki("Lepenski_Vir"), ["IronGates"]),
    "Pre-Pottery Neolithic": (("The first farming phase of the Near East, about 10,000 to 6500 BC, "
                               "before pottery was in use. Jericho and Göbekli Tepe belong to it."),
                              _wiki("Pre-Pottery_Neolithic"), ["PPN", "PPNA", "PPNB"]),
    "Latte": (("The stone-pillar house foundations of the Mariana Islands, from about AD 900, "
               "which give their name to the later period of Chamorro culture before European "
               "contact."), _wiki("Latte_stone"), []),
    "Chamorro": (("The Indigenous people of the Mariana Islands in the western Pacific, whose "
                  "ancestors arrived by sea around 1500 BC in one of the longest open-ocean "
                  "crossings of the ancient world."), _wiki("Chamorro_people"), ["Chamoru"]),
    "Old Bering Sea": (("A maritime culture of the Bering Strait from roughly 400 BC, at its height "
                        "between AD 400 and 900, whose ivory carving is among the finest in "
                        "the Arctic."),
                       _wiki("Old_Bering_Sea_culture"), ["OldBeringSea"]),
    "Tisza": (("A late Neolithic culture of the Great Hungarian Plain, about 5000 to 4500 BC, "
               "named after the river. Its people lived in long houses and tell settlements and "
               "made dark incised pottery."), _wiki("Tisza_culture"), []),
    "Khvalynsk": (("A Copper Age culture of the middle Volga, roughly 4900 to 3500 BC, whose "
                   "cemeteries hold some of the earliest copper and sacrificed livestock on the "
                   "steppe. Its people sit on the mixing cline that later produced the Yamnaya, "
                   "without being their direct source."),
                  _wiki("Khvalynsk_culture"), []),
    "Afanasievo": (("The earliest Bronze Age culture of South Siberia, in the Altai and Minusinsk "
                    "basin, about 3300 to 2500 BC. Its people are genetically close to the "
                    "Yamnaya of the far-western steppe, which makes it one of the longest "
                    "migrations known from ancient DNA."), _wiki("Afanasievo_culture"), []),
    "Okunevo": (("A culture of the Minusinsk Basin in South Siberia in the late third and early "
                 "second millennium BC, following the Afanasievo and known for its carved stone "
                 "stelae. Its ancestry is largely local Siberian with some western steppe "
                 "admixture, so it is a break with what came before rather than its "
                 "continuation."), _wiki("Okunev_culture"), ["Okunev"]),
    "Slavs": (("Speakers of Slavic languages, who spread across eastern, central and "
               "southeastern Europe from about the 6th century AD. A 2025 study of more than "
               "550 ancient genomes found a large ancestry shift between the 6th and 8th "
               "centuries, with how much the newcomers mixed with the people already there "
               "varying sharply from region to region."),
              _wiki("Early_Slavs"), ["Slav", "Slavic"]),
    "megalithic": (("Built of large stones: the chambered tombs and standing stones of Atlantic "
                    "Europe. The earliest known are in Brittany around 4700 BC, and radiocarbon "
                    "dating suggests the idea then spread along the coasts by sea within a few "
                    "centuries. Many tombs were reused for generations."),
                   _wiki("Megalith"), ["megalith"]),
    "Ceramic Age": (("The Caribbean period from about 500 BC, when pottery-making people from "
                     "northeastern South America settled the islands and largely replaced the "
                     "people already living there: of 201 ceramic-age individuals sequenced in "
                     "2020, only three carried any earlier island ancestry. AADR labels these "
                     "burials simply 'Ceramic'."),
                    _wiki("Saladoid"), ["Ceramic", "Saladoid"]),
    "Archaic Age": (("The Caribbean period before pottery, beginning about 6,000 years ago, when "
                     "the first settlers reached the islands. Ancient DNA shows they were a "
                     "distinct population, not the ancestors of the later Ceramic Age arrivals; "
                     "a community in western Cuba held on until Europeans came."),
                    _wiki("Archaic_Age_(Americas)"), ["PreCeramic"]),
    "Classic period": (("The height of Mesoamerican city-states, roughly AD 250 to 900; the Late "
                        "Classic runs from about AD 600. Teotihuacan and the Maya cities belong "
                        "to it."), _wiki("Mesoamerican_chronology"), ["LateClassic", "Classic"]),
    "Maya": (("The civilisation of southern Mexico and Central America, whose cities, writing and "
              "calendar reached their height between AD 250 and 900. Millions of Maya people live "
              "in the same region today."), _wiki("Maya_civilization"), []),
}

# Medicines named on the drug-gene page. Each says what the drug is for and which gene is
# relevant to it. Nothing here is advice about taking or changing anything.
DRUGS: dict[str, tuple] = {
    "clopidogrel": (("A blood-thinning drug given after a heart attack or a stent. It is a prodrug "
                     "that CYP2C19 must activate, so poor metabolisers get less protection from "
                     "it; the evidence is strongest after a stent or an acute attack."),
                    _wiki("Clopidogrel"), ["Plavix"]),
    "warfarin": (("An anticoagulant with a narrow margin between too little and too much. The dose "
                  "someone needs depends partly on CYP2C9 and VKORC1, and partly on diet, age and "
                  "other drugs."), _wiki("Warfarin"), []),
    "codeine": (("A painkiller that depends on CYP2D6 to be turned into morphine, which does "
                 "almost all the work. Poor metabolisers get little relief; ultrarapid "
                 "metabolisers make morphine fast enough to reach dangerous levels, which is why "
                 "codeine is no longer given to young children or to breastfeeding mothers."),
                _wiki("Codeine"), []),
    "tamoxifen": (("A drug used against hormone-receptor-positive breast cancer. CYP2D6 makes "
                   "endoxifen, its main active metabolite, though trials disagree about how much "
                   "CYP2D6 status changes the outcome."), _wiki("Tamoxifen"), []),
    "simvastatin": (("A cholesterol-lowering statin. Reduced SLCO1B1 function means less of it is "
                     "taken up into the liver, so more stays in the blood and the risk of muscle "
                     "pain rises."), _wiki("Simvastatin"), []),
    "thiopurines": (("Azathioprine, mercaptopurine and thioguanine: drugs used in leukaemia, "
                     "inflammatory bowel disease, other autoimmune conditions and after "
                     "transplants. TPMT and NUDT15 both limit how much of the active form builds "
                     "up inside cells, and low activity in either raises the risk of a dose "
                     "suppressing the bone marrow."), _wiki("Thiopurine"),
                    ["azathioprine", "mercaptopurine", "thioguanine"]),
    "tacrolimus": (("An immune-suppressing drug given after a transplant. People with a working "
                    "copy of CYP3A5 clear it faster and generally need a higher starting dose, "
                    "with blood levels measured to confirm."), _wiki("Tacrolimus"), []),
    "irinotecan": (("A chemotherapy drug whose active form, SN-38, is cleared by UGT1A1. Reduced "
                    "activity raises the risk of a low white cell count and diarrhoea, mainly at "
                    "higher doses."), _wiki("Irinotecan"), []),
    "fluorouracil": (("A chemotherapy drug, also given by mouth as capecitabine, broken down by "
                      "DPYD. Reduced activity can make a standard dose severely toxic, which is "
                      "why testing before treatment is now required in Europe."),
                     _wiki("Fluorouracil"), ["capecitabine", "fluoropyrimidines", "5-FU"]),
    "phenytoin": (("An anti-seizure drug cleared by CYP2C9. Separately, people carrying "
                   "HLA-B*15:02 have a raised risk of a severe blistering skin reaction to it."),
                  _wiki("Phenytoin"), []),
    "allopurinol": (("A drug for gout. Carrying HLA-B*58:01, which is most common in Han Chinese, "
                     "Thai and Korean populations, raises the risk of a severe skin reaction, "
                     "though that reaction stays rare."), _wiki("Allopurinol"), []),
    "abacavir": (("An HIV drug. People carrying HLA-B*57:01 have a greatly increased risk of a "
                  "dangerous hypersensitivity reaction — most carriers would not react, but "
                  "almost everyone who does is a carrier — so testing beforehand is standard and "
                  "carriers are given something else."), _wiki("Abacavir"), []),
    "carbamazepine": (("An anti-seizure and mood-stabilising drug. HLA-B*15:02, common in parts of "
                       "East and Southeast Asia, raises the risk of a severe skin reaction; "
                       "HLA-A*31:01 is the allele that matters in European and Japanese "
                       "populations."), _wiki("Carbamazepine"), []),
    "voriconazole": (("An antifungal drug cleared by CYP2C19. Poor metabolisers can reach levels "
                      "high enough to cause harm, and rapid ones levels too low to work."),
                     _wiki("Voriconazole"), []),
    "efavirenz": (("An HIV drug cleared by CYP2B6. Slow metabolisers reach higher levels and get "
                   "more of its effects on sleep and mood."), _wiki("Efavirenz"), []),
    "ondansetron": (("An anti-sickness drug given with chemotherapy and after surgery. Several "
                     "enzymes break it down, CYP2D6 among them, so only ultrarapid CYP2D6 "
                     "metabolisers are affected much: they clear it quickly and it may work less "
                     "well for them."), _wiki("Ondansetron"), []),
    "proton-pump inhibitor": (("Omeprazole, pantoprazole and relatives, used for reflux and "
                               "ulcers. CYP2C19 clears them, so poor metabolisers get more acid "
                               "suppression from a dose and rapid metabolisers less."),
                              _wiki("Proton-pump_inhibitor"), ["omeprazole", "pantoprazole"]),
    "SSRI": (("Selective serotonin reuptake inhibitors such as citalopram, escitalopram and "
              "sertraline, used for depression and anxiety. CYP2C19 is the main route for those "
              "three; CYP2D6 matters more for paroxetine and fluvoxamine."),
             _wiki("Selective_serotonin_reuptake_inhibitor"),
             ["citalopram", "escitalopram", "sertraline"]),
    "NSAID": (("Non-steroidal anti-inflammatory drugs such as ibuprofen, celecoxib and piroxicam. "
               "CYP2C9 clears several of them, and reduced activity raises exposure to some more "
               "than others."), _wiki("Nonsteroidal_anti-inflammatory_drug"),
              ["ibuprofen", "celecoxib", "piroxicam", "NSAIDs"]),
    "methadone": (("A long-acting opioid used for pain and for treating opioid dependence, broken "
                   "down in part by CYP2B6. No dosing rule follows from genotype."),
                  _wiki("Methadone"), []),
    "siponimod": (("A multiple-sclerosis drug cleared by CYP2C9. Its licence depends on the "
                   "patient's genotype: one combination is contraindicated outright and another "
                   "takes a lower dose."), _wiki("Siponimod"), []),
}

# Conditions that come up on the carrier, ClinVar and blood-type pages.
CONDITIONS: dict[str, tuple] = {
    "haemochromatosis": (("A condition in which the body absorbs too much iron, most often from "
                          "two copies of the HFE C282Y variant. Many people with two copies never "
                          "develop iron overload; where it does appear, it is treated simply by "
                          "giving blood."), _wiki("HFE_hereditary_haemochromatosis"),
                         ["hemochromatosis", "haemochromatosis type 1"]),
    "Gilbert's syndrome": (("A harmless cause of mild jaundice in roughly 3 to 7% of people, from "
                            "a lower-activity version of UGT1A1. Usually noticed only as a raised "
                            "bilirubin on a blood test. The common European variant is rare in "
                            "East Asia, where a different UGT1A1 variant does the same thing."),
                           _wiki("Gilbert's_syndrome"), ["Gilbert syndrome"]),
    "cystic fibrosis": (("A recessive condition affecting the lungs and digestion, caused by "
                         "variants in CFTR. At roughly 1 birth in 3,000 it is among the most "
                         "common serious recessive conditions in people of European ancestry."),
                        _wiki("Cystic_fibrosis"), []),
    "sickle cell": (("A recessive condition in which haemoglobin distorts red blood cells. One "
                     "copy gives strong protection against severe falciparum malaria, which kept "
                     "the variant common wherever malaria was — the textbook case of balancing "
                     "selection."), _wiki("Sickle_cell_disease"),
                    ["sickle cell disease", "sickle cell trait"]),
    "thalassaemia": (("Inherited conditions in which one of the haemoglobin chains is made in too "
                      "small an amount. Carriers are common around the Mediterranean, the Middle "
                      "East, parts of Africa, and South and Southeast Asia."),
                     _wiki("Thalassemia"), ["thalassemia"]),
    "Factor V Leiden": (("A common variant that makes blood somewhat more likely to clot. One copy "
                         "raises the lifetime risk of a vein clot three- to fivefold from a small "
                         "baseline, and most carriers never have one."), _wiki("Factor_V_Leiden"),
                        []),
    "alpha-1 antitrypsin deficiency": (("Caused by SERPINA1 variants inherited from both parents, "
                                        "and codominant rather than strictly recessive: one copy "
                                        "already lowers the protein. Severe deficiency raises the "
                                        "risk of emphysema, far more so in smokers, and can also "
                                        "affect the liver."),
                                       _wiki("Alpha-1_antitrypsin_deficiency"), ["A1AD"]),
    "phenylketonuria": (("A recessive condition, in the PAH gene, in which the amino acid "
                         "phenylalanine builds up. Newborn screening and a low-phenylalanine diet "
                         "begun in the first weeks and kept up for life prevent the harm it would "
                         "otherwise do."), _wiki("Phenylketonuria"), ["PKU"]),
    "malignant hyperthermia": (("A susceptibility, not an illness: people carrying variants in "
                                "RYR1 or CACNA1S are well until given certain anaesthetics, which "
                                "can then trigger a dangerous reaction. It is why anaesthetists "
                                "ask about family reactions to anaesthesia."),
                               _wiki("Malignant_hyperthermia"), []),
    "familial Mediterranean fever": (("An inherited inflammatory condition, in the MEFV gene, "
                                      "causing recurrent fevers with abdominal or chest pain. Most "
                                      "common in Sephardi and Mizrahi Jewish, Armenian, Turkish "
                                      "and Arab populations."),
                                     _wiki("Familial_Mediterranean_fever"), ["FMF"]),
    "lactase persistence": (("Keeping high lactase activity into adulthood. In about two thirds of "
                             "adults worldwide it declines after weaning instead — which is not "
                             "the same as being unable to drink milk. The European variant rose to "
                             "high frequency in the last few thousand years, and different "
                             "variants did the same independently in East Africa and Arabia."),
                            _wiki("Lactase_persistence"),
                            ["lactose intolerance", "lactase", "lactase non-persistence"]),
    "coeliac disease": (("An immune reaction to gluten that damages the small intestine. Nearly "
                         "everyone affected carries HLA-DQ2 or HLA-DQ8 — but so do a third of "
                         "Europeans, and about 1% develop coeliac disease. The genetics rule the "
                         "condition out rather than diagnose it."), _wiki("Coeliac_disease"),
                        ["celiac disease", "celiac"]),
}

# How a variant changes a gene, and the words for the parts of one.
BIOLOGY: dict[str, tuple] = {
    "gene": (("A stretch of DNA that codes for a protein or a functional RNA. Humans have roughly "
              "20,000 protein-coding genes, a small part of the genome."), _wiki("Gene"), []),
    "exon": (("The part of a gene that survives into the final message and codes for protein. The "
              "introns between exons are cut out."), _wiki("Exon"), ["intron"]),
    "promoter": (("The stretch in front of a gene that controls how much of it is made. A variant "
                  "here changes the amount of a protein rather than its shape."),
                 _wiki("Promoter_(genetics)"), []),
    "enzyme": (("A protein that speeds up a specific chemical reaction. Most drug-handling genes "
                "code for enzymes."), _wiki("Enzyme"), []),
    "missense": (("A variant that changes one amino acid in a protein. The effect ranges from "
                  "nothing at all to a protein that no longer works."),
                 _wiki("Missense_variant"), ["missense variant"]),
    "nonsense": (("A variant that stops a protein short, usually leaving it useless."),
                 _wiki("Nonsense_mutation"), ["stop gained"]),
    "frameshift": (("An insertion or deletion that shifts how the rest of the gene is read, so "
                    "everything after it is wrong. Usually severe."), _wiki("Frameshift_mutation"),
                   []),
    "splice site": (("The boundary where introns are cut out. A variant here can leave parts of "
                     "the message in or take parts of it out."), _wiki("RNA_splicing"), []),
    "indel": (("A short insertion or deletion of DNA letters. Chips report these differently from "
               "single-letter changes, and often cannot read them at all."), _wiki("Indel"), []),
    "copy-number variant": (("A stretch of DNA present in more or fewer copies than usual. "
                             "Genotyping chips infer these from signal strength, which consumer "
                             "files do not include, so this app cannot see them."),
                            _wiki("Copy_number_variation"), ["CNV", "copy number variant"]),
}

# Words for how populations change, and for the methods that estimate it.
POPULATIONS: dict[str, tuple] = {
    "natural selection": (("The process by which variants that help their carriers survive and "
                           "reproduce become more common. In humans it is usually visible as a "
                           "shift in frequency over thousands of years, not as a single gene for "
                           "a single trait."), _wiki("Natural_selection"), []),
    "selective sweep": (("What it looks like when a helpful variant spreads quickly: it drags its "
                         "neighbouring DNA along with it, leaving a stretch where everyone looks "
                         "alike."), _wiki("Selective_sweep"), []),
    "balancing selection": (("Selection that keeps two versions of a gene in a population, often "
                             "because carrying one of each is an advantage — as with sickle cell "
                             "and malaria."), _wiki("Balancing_selection"), []),
    "genetic drift": (("Random change in how common a variant is, simply because only some people "
                       "have children. It matters most in small populations."),
                      _wiki("Genetic_drift"), []),
    "founder effect": (("What happens when a population starts from few people: whatever variants "
                        "they happened to carry become common, including rare ones. It is why "
                        "certain conditions cluster in particular communities."),
                       _wiki("Founder_effect"), []),
    "bottleneck": (("A sharp fall in population size, which loses variants and leaves the "
                    "survivors more alike."), _wiki("Population_bottleneck"), []),
    "endogamy": (("Marrying within a community over many generations. It makes distant relatives "
                  "of everyone, which inflates the DNA shared between people who are not closely "
                  "related."), _wiki("Endogamy"), []),
    "consanguinity": (("Having parents who are related to each other, which shows up as long "
                       "stretches where both copies of the DNA are identical."),
                      _wiki("Consanguinity"), []),
    "Hardy-Weinberg": (("The expectation that, in a large population, genotype frequencies follow "
                        "from allele frequencies: p², 2pq and q². Calls that stray far from it are "
                        "usually errors rather than discoveries."),
                       _wiki("Hardy–Weinberg_principle"), ["Hardy-Weinberg equilibrium"]),
    "principal component analysis": (("A way of summarising thousands of variants as a few "
                                      "numbers, which usually arrange people in a pattern "
                                      "resembling the map of where their ancestors lived."),
                                     _wiki("Principal_component_analysis"), ["PCA"]),
    "identity by descent": (("Sharing a stretch of DNA because you both inherited it from the "
                             "same ancestor, rather than by coincidence. Relative matching looks "
                             "for exactly this."), _wiki("Identity_by_descent"), ["IBD"]),
    "kinship coefficient": (("The chance that a letter taken at random from each of two people "
                             "came from the same ancestor. It is about 0.25 for parent and child "
                             "or full siblings, and halves with each further step."),
                            _wiki("Coefficient_of_relationship"), []),
    "phasing": (("Working out which of your letters are on the copy from your mother and which on "
                 "the copy from your father. Consumer files are unphased, which limits what can be "
                 "said about particular stretches."), _wiki("Haplotype_estimation"),
                ["unphased", "phased"]),
    "bootstrap": (("Repeating an estimate many times on random subsets of the data to see how much "
                   "it wobbles. The ranges shown with origins estimates come from this."),
                  _wiki("Bootstrapping_(statistics)"), []),
    "percentile": (("Where a value sits in a group: the 80th percentile means 80% of people are "
                    "below it. It says nothing on its own about whether the value matters."),
                   _wiki("Percentile"), []),
}

# The blood-group words that appear on the blood types page.
BLOOD: dict[str, tuple] = {
    "antigen": (("A molecule on the surface of a cell that the immune system can recognise. Blood "
                 "groups are antigens on red blood cells."), _wiki("Antigen"), []),
    "ABO": (("The main blood group system: A, B, AB and O, decided by which sugars sit on the red "
             "cells. It is the first thing matched for a transfusion."),
            _wiki("ABO_blood_group_system"), ["ABO blood group"]),
    "Rh factor": (("The positive or negative in a blood type, from the RhD antigen, and important "
                   "in pregnancy and transfusion. In Europeans, negative usually means the whole "
                   "RHD gene is missing; a chip reads single letters, so a missing gene shows up "
                   "as no data rather than as a variant, which is why these files cannot tell you "
                   "your Rh type."), _wiki("Rh_blood_group_system"), ["RhD", "Rh"]),
    "Duffy": (("A blood group that is also the doorway used by one malaria parasite, Plasmodium "
               "vivax. The variant switching it off on red cells is near-universal in West and "
               "Central Africa and protects strongly, though not absolutely."),
              _wiki("Duffy_antigen_system"), ["Duffy antigen"]),
    "Kell": (("A blood group system whose K antigen is, after ABO and Rh, among the most important "
              "causes of transfusion reactions and of haemolytic disease in newborns."),
             _wiki("Kell_antigen_system"), []),
    "secretor": (("Whether your blood-group molecules also appear in saliva and other fluids, "
                  "decided by FUT2. Non-secretors are strongly protected against the commonest "
                  "noroviruses, though some strains infect them regardless."),
                 _wiki("Secretor_status"), ["secretor status", "non-secretor"]),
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


_CAMEL = re.compile(r"(?<=[a-z])(?=[A-Z])")


def _words(token: str) -> str:
    """'IronGates' reads as 'Iron Gates'; AADR runs such names together."""
    return _CAMEL.sub(" ", token.replace("-", " ")).strip()


# A culture's name in a label often carries the phase in front of it: "LateAvar",
# "EarlyMedieval", "MiddleLateAvar". Splitting those off finds the culture, and keeps the
# phase as something the card can say.
_PHASE = re.compile(r"^(Proto|Pre|Post|Initial|Early|Middle|Late|Final|Terminal)+(?=[A-Z])")
# "-oLowEastAsia" marks an outlier and says what makes it one.
_OUTLIER = re.compile(r"^o(?=[A-Z])")


def _phase_of(token: str) -> tuple[str, str]:
    """Split 'MiddleLateAvar' into its phase words and the name itself."""
    m = _PHASE.match(token)
    if not m or not token[m.end():]:
        return "", token
    return " to ".join(_words(m.group(0)).lower().split()), token[m.end():]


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
    for part in parts[1:]:
        # A part can carry an outlier marker of its own: "LateAvar-oLowEastAsia".
        keep = []
        for piece in part.split("-"):
            if piece == "o":
                out["notes"].append(SUFFIXES["o"])
            elif _OUTLIER.match(piece):
                out["notes"].append(f"{SUFFIXES['o']} ({_words(piece[1:])})")
            else:
                keep.append(piece)
        p = "-".join(keep)
        if not p:
            continue
        phase, bare = _phase_of(p)
        if p in PERIODS and not out["period"]:
            out["period"] = PERIODS[p]
        elif phase and bare in PERIODS and not out["period"]:
            out["period"] = f"{phase.capitalize()} {PERIODS[bare]}"
        elif p in SUFFIXES:
            out["notes"].append(SUFFIXES[p])
        elif p.startswith("o") and len(p) > 1 and p[1:].isdigit():
            out["notes"].append(SUFFIXES["o"])
        else:
            out["rest"].append(p)
    # Does any part name a culture the glossary knows? AADR runs names together, so
    # "BellBeaker" has to be tried as "Bell Beaker" too, and "LateAvar" as "Avar".
    for p in out["rest"] + parts:
        plain = p.replace("-", " ")
        hit = lookup(plain) or lookup(_words(p))
        if not hit:
            phase, name = _phase_of(p)
            if phase and (hit := lookup(name.replace("-", " ")) or lookup(_words(name))):
                out["phase"] = phase
        if hit:
            out["culture"] = hit
            break
    return out


def describe_group(label: str) -> dict | None:
    """A readable card for an ancient-sample label such as 'Georgia_KotiasKlde_Mesolithic'."""
    g = decode_group(label)
    if g is None:
        return None
    culture = " ".join(_words(p) for p in g["rest"])
    entry = g.get("culture")
    out = {"label": label, "place": _words(g["place"]), "period": g["period"],
           "culture": culture, "notes": g["notes"], "phase": g.get("phase", ""),
           "text": entry["text"] if entry else "",
           "links": entry["links"] if entry else []}
    if culture:
        query = f"{culture} {out['place']} archaeology"
        out["search"] = ("https://en.wikipedia.org/w/index.php?search="
                         + quote(query, safe=""))
    return out


# Words common enough that underlining every one would be noise rather than help. They
# still have entries, and still appear on the glossary page; they are just not marked up.
NO_MARK = {"gene", "enzyme", "antigen", "Maya", "exon", "intron", "promoter",
           "Ceramic", "Classic", "megalith", "megalithic", "Slav", "Slavic"}


def _entries() -> list[dict]:
    rows = []
    for kind, table in (("genetics", GENETICS), ("how a gene works", BIOLOGY),
                        ("medicines", PHARMACOGENETICS), ("medicines", DRUGS),
                        ("conditions", CONDITIONS), ("blood groups", BLOOD),
                        ("populations", POPULATIONS), ("people & periods", ARCHAEOLOGY)):
        for term, (text, links, also) in table.items():
            names = [term, *also]
            rows.append({"term": term, "kind": kind, "text": text,
                         "links": [list(x) for x in links], "also": list(also),
                         "mark": [n for n in names if n not in NO_MARK]})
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
