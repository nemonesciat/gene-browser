"""Deep human history for the map timeline: broad, well-established events.

Dates are rounded ranges in years before present, reflecting mainstream estimates in
reviews and landmark papers (cited by short reference). Where specialists actively
disagree, the event is flagged ``debated`` and the text says so. Routes and shapes are
deliberately schematic: they show direction and region, not exact paths or borders.
"""

EVENTS = [
    {"id": "early_humans", "title": "Early Homo sapiens in Africa", "start": 315_000, "end": 200_000,
     "lat": 31.9, "lon": -8.9, "kind": "place",
     "text": "The oldest fossils attributed to our species, from Jebel Irhoud (Morocco), date to about 300,000 years "
             "ago. Our species emerged across Africa, not in one spot.",
     "source": "Hublin et al. 2017, Nature", "debated": False},
    {"id": "mt_eve", "title": "Mitochondrial 'Eve' and the deepest lineages", "start": 230_000, "end": 150_000,
     "lat": -5.0, "lon": 30.0, "kind": "place",
     "text": "The most recent common maternal ancestor of everyone alive. She was one woman among many; her "
             "mtDNA line is simply the one that happens to survive in all of us.",
     "source": "Behar et al. 2012; Soares et al. 2009", "debated": False},
    {"id": "out_of_africa", "title": "The main dispersal out of Africa", "start": 70_000, "end": 50_000,
     "kind": "route",
     "route": [[8, 38], [13, 43], [20, 55], [24, 68], [22, 85], [10, 100], [-2, 115], [-15, 130]],
     "text": "Ancestors of nearly all people outside Africa left Africa, probably across the southern Red Sea and "
             "Arabia, and spread along southern Asia. Earlier exits happened but left few descendants today.",
     "source": "Reviews: Nielsen et al. 2017, Nature; Bergström et al. 2021, Science", "debated": True},
    {"id": "neanderthal", "title": "Interbreeding with Neanderthals", "start": 55_000, "end": 45_000,
     "lat": 34.0, "lon": 40.0, "kind": "place",
     "text": "People outside Africa carry roughly 1–2% Neanderthal DNA from encounters, most likely in western Asia. "
             "Many Asian and Oceanian populations also carry Denisovan DNA.",
     "source": "Green et al. 2010; Prüfer et al. 2014; Reich et al. 2010", "debated": False},
    {"id": "sahul", "title": "First people in Australia and New Guinea (Sahul)", "start": 65_000, "end": 47_000,
     "lat": -12.5, "lon": 132.5, "kind": "place",
     "text": "People crossed open sea to reach Sahul at least ~47,000–50,000 years ago; some sites suggest "
             "~65,000 years ago, which remains debated.",
     "source": "Clarkson et al. 2017, Nature; O'Connell et al. 2018, PNAS", "debated": True},
    {"id": "europe", "title": "Modern humans reach Europe", "start": 47_000, "end": 43_000,
     "kind": "route", "route": [[34, 40], [40, 30], [43, 25], [46, 15], [47, 5]],
     "text": "Bacho Kiro cave in Bulgaria holds some of the earliest Homo sapiens remains in Europe (~45,000 years "
             "ago). Many early groups left few descendants; later waves reshaped the continent.",
     "source": "Hublin et al. 2020, Nature; Hajdinjak et al. 2021, Nature", "debated": False},
    {"id": "east_asia", "title": "Settlement of East Asia and Siberia", "start": 45_000, "end": 30_000,
     "kind": "route", "route": [[22, 85], [25, 100], [32, 110], [40, 115], [52, 105], [60, 120]],
     "text": "Modern humans were in East Asia by ~40,000 years ago (Tianyuan Cave, near Beijing) and in Siberia soon after.",
     "source": "Fu et al. 2013, PNAS; Yang et al. 2017, Current Biology", "debated": False},
    {"id": "lgm", "title": "Last Glacial Maximum", "start": 26_000, "end": 19_000, "kind": "ice",
     "text": "Ice sheets covered northern Europe and most of North America; sea level was ~120 m lower, joining "
             "Siberia to Alaska (Beringia) and Britain to Europe. People retreated to southern refuges.",
     "source": "Clark et al. 2009, Science", "debated": False},
    {"id": "refugia", "title": "Ice Age refuges in Europe", "start": 26_000, "end": 16_000, "kind": "places",
     "places": [[42.5, -2.5, "Iberia & southern France"], [42.5, 13.0, "Italy"], [43.0, 22.0, "Balkans"],
                [48.0, 32.0, "Ukraine"]],
     "text": "Populations survived the coldest period in southern refuges, then recolonised the north as the ice retreated. "
             "Maternal lineages such as H and V expanded in this period.",
     "source": "Reviews of European population history; Posth et al. 2023, Nature", "debated": False},
    {"id": "americas", "title": "Peopling of the Americas", "start": 23_000, "end": 14_000, "kind": "route",
     "route": [[65, 170], [64, -165], [60, -140], [52, -125], [40, -110], [20, -100], [5, -77], [-15, -70], [-40, -70]],
     "text": "People crossed from Siberia through Beringia. Settlement south of the ice is clear by ~15,000 years ago "
             "(Monte Verde, Chile ~14,500); footprints at White Sands, New Mexico suggest ~21,000–23,000 years ago, "
             "which is still debated.",
     "source": "Dillehay et al.; Bennett et al. 2021, Science; Willerslev & Meltzer 2021, Nature", "debated": True},
    {"id": "farming_fc", "title": "Farming begins in the Fertile Crescent", "start": 11_500, "end": 10_000,
     "lat": 36.5, "lon": 40.0, "kind": "place",
     "text": "Wheat, barley, lentils, sheep, goats and cattle were domesticated in southwest Asia.",
     "source": "Zeder 2011, Current Anthropology", "debated": False},
    {"id": "farming_china", "title": "Farming in China (millet and rice)", "start": 9_500, "end": 8_000,
     "lat": 33.0, "lon": 113.0, "kind": "place",
     "text": "Millet was domesticated along the Yellow River and rice along the Yangtze.",
     "source": "Fuller et al.; Larson et al. 2014, PNAS", "debated": False},
    {"id": "farming_ng", "title": "Farming in New Guinea", "start": 10_000, "end": 7_000,
     "lat": -5.8, "lon": 144.3, "kind": "place",
     "text": "Bananas, taro and yams were cultivated independently in the New Guinea highlands (Kuk Swamp).",
     "source": "Denham et al. 2003, Science", "debated": False},
    {"id": "farming_meso", "title": "Maize domesticated in Mexico", "start": 9_000, "end": 7_000,
     "lat": 18.0, "lon": -100.0, "kind": "place",
     "text": "Maize was domesticated from teosinte in southwest Mexico; squash and beans followed.",
     "source": "Matsuoka et al. 2002, PNAS; Piperno et al. 2009", "debated": False},
    {"id": "farming_europe", "title": "Farmers spread into Europe", "start": 9_000, "end": 6_000, "kind": "route",
     "route": [[38, 33], [40, 26], [44, 20], [48, 14], [51, 8], [53, -2]],
     "text": "Farmers from Anatolia moved into Europe and mixed with local hunter-gatherers. Most Europeans "
             "today carry ancestry from both.",
     "source": "Lazaridis et al. 2014, Nature; Mathieson et al. 2015", "debated": False},
    {"id": "steppe", "title": "Bronze Age steppe expansions", "start": 5_000, "end": 4_000, "kind": "route",
     "route": [[48, 45], [50, 35], [51, 25], [51, 15], [50, 5]],
     "text": "Herders from the Pontic–Caspian steppe (Yamnaya and related groups) spread west into Europe and east into "
             "Asia, contributing a large share of ancestry to Europeans and South Asians. Y lineages R1a and R1b "
             "expanded with them.",
     "source": "Haak et al. 2015, Nature; Allentoft et al. 2015, Nature", "debated": False},
    {"id": "bantu", "title": "Bantu expansion", "start": 5_000, "end": 1_500, "kind": "route",
     "route": [[6, 10], [2, 15], [-3, 20], [-8, 28], [-15, 30], [-22, 30], [-26, 28]],
     "text": "Bantu-speaking farmers spread from the Cameroon–Nigeria border region across central, eastern and southern "
             "Africa, one of the largest population movements in recent history.",
     "source": "Patin et al. 2017, Science; Fortes-Lima et al. 2024, Nature", "debated": False},
    {"id": "austronesian", "title": "Austronesian expansion", "start": 5_000, "end": 750, "kind": "route",
     "route": [[23.5, 121], [15, 121], [5, 125], [-5, 145], [-10, 160], [-17, 178], [-14, -172], [-17, -150]],
     "text": "Seafarers from Taiwan spread through Island Southeast Asia and across the Pacific, reaching Madagascar "
             "~1,500 years ago and New Zealand ~750 years ago: the last major landmass settled by people.",
     "source": "Skoglund et al. 2016, Nature; Wilmshurst et al. 2011, PNAS", "debated": False},
]

# Schematic Last Glacial Maximum ice-sheet outlines (lon, lat). Approximate.
ICE = [
    {"name": "Laurentide & Cordilleran ice sheets",
     "ring": [[-168, 66], [-150, 60], [-130, 52], [-122, 47], [-110, 47], [-95, 43], [-85, 39], [-75, 40], [-68, 44],
              [-60, 47], [-55, 52], [-62, 60], [-70, 66], [-85, 72], [-110, 76], [-140, 72], [-168, 66]]},
    {"name": "Fennoscandian & British–Irish ice sheets",
     "ring": [[-11, 54], [-8, 51.5], [-3, 51.5], [2, 53], [9, 53], [14, 52.5], [22, 52], [30, 54], [40, 58], [55, 64],
              [62, 70], [40, 74], [20, 73], [8, 66], [-2, 60], [-11, 57], [-11, 54]]},
]

SOURCES_NOTE = ("Dates are rounded estimates from the cited studies and reviews; routes and ice outlines are "
                "schematic. Flagged events are actively debated.")


def dataset() -> dict:
    return {"events": EVENTS, "ice": ICE, "note": SOURCES_NOTE}


# Natural-selection stories for the map: variants whose world distribution reflects how
# people adapted to diet, climate and disease. "allele" is the adaptive allele (forward
# strand). Frequencies come from the shipped 1000 Genomes panel, not from this file.
SELECTION = [
    {"rsid": "rs4988235", "allele": "A", "gene": "LCT/MCM6", "title": "Drinking milk as an adult",
     "pressure": "Dairying",
     "story": "Lactase persistence spread as people herded cattle and drank milk. Ancient DNA shows it was rare in "
              "Europe until the Bronze Age, then rose sharply within a few thousand years: one of the strongest "
              "selection signals in the human genome. Other mutations do the same job in East Africa and Arabia.",
     "source": "Mathieson et al. 2015, Nature; Evershed et al. 2022, Nature", "debated": False},
    {"rsid": "rs1426654", "allele": "A", "gene": "SLC24A5", "title": "Lighter skin at high latitudes",
     "pressure": "Less sunlight (vitamin D) and diet",
     "story": "This lighter-pigmentation allele is nearly universal in Europe and common in the Middle East and South "
              "Asia. It became common in Europe largely within the last ~10,000 years, spreading with early farmers. "
              "Exactly why it was favoured is still debated.",
     "source": "Lamason et al. 2005, Science; Mathieson et al. 2015, Nature", "debated": True},
    {"rsid": "rs3827760", "allele": "G", "gene": "EDAR", "title": "Thicker hair and shovel-shaped teeth",
     "pressure": "Unclear (climate and sweat-gland density proposed)",
     "story": "EDAR 370A thickens hair, adds sweat glands and shapes the incisors. It arose roughly 30,000 years ago, "
              "probably in northern East Asia, and is common across East Asia and the Americas.",
     "source": "Kamberov et al. 2013, Cell", "debated": True},
    {"rsid": "rs2814778", "allele": "C", "gene": "ACKR1 (Duffy)", "title": "Resistance to vivax malaria",
     "pressure": "Plasmodium vivax malaria",
     "story": "The Duffy-null variant removes the doorway vivax malaria uses to enter red blood cells. It is close to "
              "100% in much of sub-Saharan Africa and rare elsewhere, one reason vivax malaria is rare in West Africa.",
     "source": "Miller et al. 1976, NEJM; Hamblin & Di Rienzo 2000, Am J Hum Genet", "debated": False},
    {"rsid": "rs334", "allele": "A", "gene": "HBB", "title": "Sickle cell and malaria",
     "pressure": "Plasmodium falciparum malaria",
     "story": "One copy of HbS protects strongly against severe malaria; two copies cause sickle cell disease. This "
              "trade-off kept HbS common where malaria was widespread: Africa, the Middle East, India and the "
              "Mediterranean. The textbook example of balancing selection.",
     "source": "Allison 1954, BMJ; Piel et al. 2010, Nature Communications", "debated": False},
    {"rsid": "rs73885319", "allele": "G", "gene": "APOL1", "title": "Sleeping-sickness protection with a cost",
     "pressure": "African trypanosomes (sleeping sickness)",
     "story": "APOL1 G1 helps kill the parasite that causes one form of African sleeping sickness. Two risk copies "
              "(G1 or G2) raise the risk of some kidney diseases, which helps explain higher kidney-disease rates in "
              "people of West African ancestry.",
     "source": "Genovese et al. 2010, Science", "debated": False},
    {"rsid": "rs671", "allele": "A", "gene": "ALDH2", "title": "The alcohol flush",
     "pressure": "Unclear (rice farming and infection proposed)",
     "story": "The ALDH2 flush variant is found almost only in East Asia. Several studies link its spread to the last "
              "few thousand years, but the reason is still debated.",
     "source": "Li et al. 2009, Ann Hum Genet; Oota et al. 2004", "debated": True},
    {"rsid": "rs1229984", "allele": "T", "gene": "ADH1B", "title": "Fast alcohol breakdown",
     "pressure": "Unclear (possibly linked to rice domestication)",
     "story": "The fast ADH1B allele is common in East Asia and lowers the risk of alcoholism. Its rise has been "
              "dated to around the spread of rice farming, though causation is unproven.",
     "source": "Peng et al. 2010, BMC Evol Biol", "debated": True},
    {"rsid": "rs17822931", "allele": "T", "gene": "ABCC11", "title": "Dry earwax and less body odour",
     "pressure": "Unclear (cold climate proposed)",
     "story": "A single change in ABCC11 makes earwax dry and reduces underarm odour. It is the majority type in East "
              "Asia and rare in Africa and Europe.",
     "source": "Yoshiura et al. 2006, Nature Genetics", "debated": True},
    {"rsid": "rs12913832", "allele": "G", "gene": "HERC2/OCA2", "title": "Blue eyes",
     "pressure": "Unclear (sexual selection and low UV proposed)",
     "story": "Nearly all blue-eyed people share this variant on an ancestral haplotype. Mesolithic European "
              "hunter-gatherers often had blue eyes with dark skin; the trait is concentrated around the Baltic today.",
     "source": "Eiberg et al. 2008, Hum Genet; Olalde et al. 2014, Nature", "debated": True},
]


def dataset_full() -> dict:
    return {**dataset(), "selection": SELECTION}
