"""Extra map overlays: archaic humans, ancient genomes, Ice Age land bridges, language families.

Everything here is broad, cited context. Percentages and dates are rounded ranges from the
cited studies; shapes and positions are schematic. Language families describe languages, not
genetic ancestry; the UI says so.
"""

# Approximate share of the genome inherited from archaic humans, by region (percent).
ARCHAIC = [
    {"region": "Europe", "lat": 50, "lon": 15, "neanderthal": [1.7, 2.2], "denisovan": [0, 0.05]},
    {"region": "East Asia", "lat": 35, "lon": 110, "neanderthal": [2.0, 2.6], "denisovan": [0.05, 0.3]},
    {"region": "South Asia", "lat": 22, "lon": 78, "neanderthal": [1.8, 2.3], "denisovan": [0.05, 0.4]},
    {"region": "Americas (Indigenous)", "lat": 0, "lon": -70, "neanderthal": [1.8, 2.4], "denisovan": [0.05, 0.3]},
    {"region": "Papua New Guinea & Australia", "lat": -12, "lon": 140, "neanderthal": [1.8, 2.4], "denisovan": [3.0, 5.0]},
    {"region": "Philippines (Ayta Magbukon)", "lat": 15, "lon": 120.5, "neanderthal": [1.5, 2.2], "denisovan": [3.0, 5.0]},
    {"region": "Sub-Saharan Africa", "lat": 2, "lon": 20, "neanderthal": [0.2, 0.6], "denisovan": [0, 0.05]},
]
ARCHAIC_NOTE = ("Rounded ranges from Prüfer et al. 2014 (Nature), Sankararaman et al. 2016 (Current Biology), "
                "Chen et al. 2020 (Cell, Neanderthal DNA in Africans via back-migration) and Larena et al. 2021 "
                "(Current Biology, Ayta Magbukon). Individuals vary.")

ARCHAIC_SITES = [
    {"name": "Neander Valley, Germany", "lat": 51.23, "lon": 6.95, "years": [42_000, 40_000], "who": "neanderthal",
     "text": "The type site that gave Neanderthals their name (found 1856).", "source": "King 1864; Schmitz et al. 2002"},
    {"name": "Vindija Cave, Croatia", "lat": 46.30, "lon": 16.08, "years": [52_000, 45_000], "who": "neanderthal",
     "text": "Source of a high-quality Neanderthal genome; this population was close to the Neanderthals who mixed with modern humans.",
     "source": "Prüfer et al. 2017, Science"},
    {"name": "Shanidar Cave, Iraq", "lat": 36.83, "lon": 44.22, "years": [75_000, 45_000], "who": "neanderthal",
     "text": "Neanderthal burials in the Zagros mountains, near where modern humans and Neanderthals likely met.",
     "source": "Pomeroy et al. 2020, Antiquity"},
    {"name": "Denisova Cave, Altai, Russia", "lat": 51.40, "lon": 84.68, "years": [200_000, 50_000], "who": "denisovan",
     "text": "Denisovans are known from a finger bone and teeth here and from their DNA in living people. Neanderthals also "
             "lived here. 'Denny' (Denisova 11), about 90,000 years old, had a Neanderthal mother and a Denisovan father.",
     "source": "Reich et al. 2010, Nature; Slon et al. 2018, Nature"},
    {"name": "Baishiya Karst Cave, Tibetan Plateau", "lat": 35.45, "lon": 102.57, "years": [160_000, 45_000], "who": "denisovan",
     "text": "A Denisovan jaw (Xiahe mandible) at 3,280 m altitude. Tibetans' high-altitude EPAS1 variant came from Denisovans.",
     "source": "Chen et al. 2019, Nature; Huerta-Sánchez et al. 2014, Nature"},
]

ANCIENT_GENOMES = [
    {"name": "Ust'-Ishim man", "lat": 57.7, "lon": 71.2, "years": 45_000,
     "text": "Thigh bone from western Siberia: one of the oldest modern human genomes. His DNA helped date when Neanderthal "
             "mixing happened.", "source": "Fu et al. 2014, Nature"},
    {"name": "Oase 1", "lat": 45.05, "lon": 21.85, "years": 40_000,
     "text": "A man from Romania with 6–9% Neanderthal DNA: he had a Neanderthal ancestor only 4–6 generations back.",
     "source": "Fu et al. 2015, Nature"},
    {"name": "Tianyuan man", "lat": 39.65, "lon": 115.87, "years": 40_000,
     "text": "Early modern human from near Beijing whose genome is related to present-day East Asians.",
     "source": "Fu et al. 2013, PNAS; Yang et al. 2017, Current Biology"},
    {"name": "Kostenki 14", "lat": 51.39, "lon": 39.04, "years": 37_000,
     "text": "A young man from the Don River, Russia, showing European ancestry structure already existed by then.",
     "source": "Seguin-Orlando et al. 2014, Science"},
    {"name": "Mal'ta boy (MA-1)", "lat": 52.9, "lon": 103.5, "years": 24_000,
     "text": "A child near Lake Baikal related both to western Eurasians and to Native Americans, revealing a deep link between them.",
     "source": "Raghavan et al. 2014, Nature"},
    {"name": "Anzick-1", "lat": 46.0, "lon": -110.6, "years": 12_600,
     "text": "A Clovis-culture infant from Montana, directly ancestral to many present-day Native Americans. Reburied by tribal communities in 2014.",
     "source": "Rasmussen et al. 2014, Nature"},
    {"name": "Cheddar Man", "lat": 51.28, "lon": -2.77, "years": 10_000,
     "text": "A Mesolithic Briton whose DNA suggests dark skin and blue eyes, typical of western European hunter-gatherers.",
     "source": "Brace et al. 2019, Nature Ecology & Evolution"},
    {"name": "Kennewick Man (the Ancient One)", "lat": 46.2, "lon": -119.2, "years": 9_000,
     "text": "Long disputed; his genome showed he was most closely related to Native Americans. Reburied by Columbia Plateau tribes in 2017.",
     "source": "Rasmussen et al. 2015, Nature"},
    {"name": "Loschbour man", "lat": 49.8, "lon": 6.2, "years": 8_000,
     "text": "A Luxembourg hunter-gatherer: one of three ancestral sources of most Europeans (with early farmers and steppe herders).",
     "source": "Lazaridis et al. 2014, Nature"},
    {"name": "Shum Laka children", "lat": 5.85, "lon": 10.07, "years": 8_000,
     "text": "Ancient children from Cameroon, near the Bantu homeland, who were not closely related to most Bantu speakers today.",
     "source": "Lipson et al. 2020, Nature"},
    {"name": "Ötzi the Iceman", "lat": 46.78, "lon": 10.84, "years": 5_300,
     "text": "Copper Age man from the Alps. Re-analysis found mostly Anatolian-farmer ancestry, darker skin and likely balding.",
     "source": "Wang et al. 2023, Cell Genomics"},
    {"name": "Yamnaya herders", "lat": 53.2, "lon": 50.1, "years": 5_000,
     "text": "Steppe pastoralists whose descendants spread across Europe and Asia in the Bronze Age.",
     "source": "Haak et al. 2015, Nature"},
    {"name": "Mota man", "lat": 6.6, "lon": 37.9, "years": 4_500,
     "text": "From a cave in the Ethiopian highlands: the first ancient African genome sequenced.",
     "source": "Llorente et al. 2015, Science"},
    {"name": "Saqqaq man", "lat": 69.2, "lon": -50.1, "years": 4_000,
     "text": "From a tuft of Greenland hair: the first ancient human genome ever sequenced (2010).",
     "source": "Rasmussen et al. 2010, Nature"},
    {"name": "Lapita people", "lat": -17.7, "lon": 168.3, "years": 3_000,
     "text": "First settlers of Vanuatu and Tonga, almost entirely of East Asian (Austronesian) ancestry.",
     "source": "Skoglund et al. 2016, Nature"},
]

LAND_BRIDGES = [
    {"name": "Beringia", "lat": 65.0, "lon": -170.0, "years": [26_000, 11_000],
     "text": "Dry land joining Siberia and Alaska when sea level was ~120 m lower: the route into the Americas."},
    {"name": "Sundaland", "lat": 2.0, "lon": 108.0, "years": [26_000, 10_000],
     "text": "The Malay Peninsula, Sumatra, Java and Borneo were one landmass."},
    {"name": "Sahul", "lat": -10.0, "lon": 140.0, "years": [65_000, 8_000],
     "text": "New Guinea, Australia and Tasmania were one continent for most of the last glacial period; reaching it still needed sea crossings."},
    {"name": "Doggerland", "lat": 54.5, "lon": 3.0, "years": [20_000, 8_000],
     "text": "A low plain between Britain and the continent, flooded by rising seas around 8,000 years ago."},
]
LAND_NOTE = "Sea-level history: Clark et al. 2009, Science; Lambeck et al. 2014, PNAS. Positions are schematic."

LANGUAGES = [
    {"name": "Niger–Congo", "lat": 6, "lon": 15, "about": "Most of sub-Saharan Africa; includes the Bantu languages (Swahili, Zulu, Yoruba is a cousin)."},
    {"name": "Afroasiatic", "lat": 24, "lon": 25, "about": "North Africa, the Horn and the Middle East: Arabic, Hebrew, Amharic, Somali, Berber, Hausa."},
    {"name": "Nilo-Saharan", "lat": 11, "lon": 31, "about": "Eastern Sahel and East Africa; whether it is one family is debated."},
    {"name": "Khoe-Kwadi & other click languages", "lat": -23, "lon": 20, "about": "Southern Africa. 'Khoisan' groups several unrelated families."},
    {"name": "Indo-European", "lat": 50, "lon": 18, "about": "Europe, Iran and much of South Asia: English, Spanish, Hindi, Persian, Russian."},
    {"name": "Uralic", "lat": 63, "lon": 45, "about": "Finnish, Estonian, Hungarian, Saami and languages across northern Russia."},
    {"name": "Turkic", "lat": 42, "lon": 66, "about": "From Turkey across Central Asia to Siberia."},
    {"name": "Mongolic", "lat": 46, "lon": 103, "about": "Mongolian and related languages."},
    {"name": "Sino-Tibetan", "lat": 32, "lon": 104, "about": "Chinese languages, Tibetan, Burmese."},
    {"name": "Japonic & Koreanic", "lat": 37, "lon": 132, "about": "Japanese and Ryukyuan; Korean is usually treated as a separate family."},
    {"name": "Tai–Kadai", "lat": 18, "lon": 101, "about": "Thai, Lao and related languages."},
    {"name": "Austroasiatic", "lat": 13, "lon": 106, "about": "Vietnamese, Khmer, and the Munda languages of India."},
    {"name": "Dravidian", "lat": 13, "lon": 78, "about": "Tamil, Telugu, Kannada, Malayalam in southern India."},
    {"name": "Austronesian", "lat": -3, "lon": 125, "about": "From Taiwan to Madagascar, Hawaii and New Zealand; the most widespread family before 1500."},
    {"name": "Trans–New Guinea", "lat": -6, "lon": 143, "about": "Hundreds of languages in New Guinea, one of the world's most linguistically diverse places."},
    {"name": "Pama–Nyungan", "lat": -25, "lon": 133, "about": "Most Aboriginal Australian languages."},
    {"name": "Eskimo–Aleut", "lat": 67, "lon": -100, "about": "Inuit and Yupik languages across the Arctic."},
    {"name": "Na-Dené", "lat": 62, "lon": -132, "about": "Alaska and western Canada, plus Navajo and Apache in the US Southwest."},
    {"name": "Uto-Aztecan", "lat": 28, "lon": -108, "about": "From the western US to central Mexico, including Nahuatl."},
    {"name": "Mayan", "lat": 16, "lon": -90.5, "about": "Southern Mexico and Guatemala."},
    {"name": "Quechuan & Aymaran", "lat": -14, "lon": -72, "about": "The Andes."},
    {"name": "Tupian", "lat": -8, "lon": -55, "about": "Amazonia and Paraguay, including Guaraní."},
]
LANG_NOTE = ("Families are placed at schematic centres of where they are spoken today (classification per Glottolog). "
             "Language families track the history of languages, not genes: people often switch languages.")


def dataset() -> dict:
    return {"archaic": ARCHAIC, "archaic_note": ARCHAIC_NOTE, "archaic_sites": ARCHAIC_SITES,
            "ancient": ANCIENT_GENOMES, "land": LAND_BRIDGES, "land_note": LAND_NOTE,
            "languages": LANGUAGES, "lang_note": LANG_NOTE}
