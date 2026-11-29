"""Putting the separate findings together: pathways, exposures and what stands out.

Three things this does, and one it deliberately doesn't:

  * **Pathways** group results that act on the same biological system, so related findings read
    together. Where several point the same way, that is reported as a plain count, not as a
    hidden interaction model.
  * **Exposures** list the gene-environment pairs with real published evidence, because that is
    where your genotype can actually change what you might do. Each one carries the same
    evidence grade as the trait behind it.
  * **Stands out** collects the few results worth a second look across every page.

It does **not** invent gene-gene interactions. Statistical interaction between variants
(epistasis) is rarely replicated in humans, and in any case correlations are properties of
populations, not of one person's genome: with a single file there is nothing to correlate.
What can be counted from one genome is how often a variant you carry turns up across different
published traits, which is what the pleiotropy section shows.
"""

from __future__ import annotations

PATHWAYS = [
    {"id": "alcohol", "name": "Alcohol",
     "text": "Alcohol is broken down in two steps. Variants in either step change how quickly "
             "acetaldehyde, the compound behind flushing and nausea, builds up and clears.",
     "traits": ["alcohol_flush_aldh2", "alcohol_metabolism_adh1b"]},
    {"id": "iron", "name": "Iron handling",
     "text": "How much iron the gut absorbs and the body stores.",
     "traits": ["hfe_hemochromatosis", "iron_tmprss6"]},
    {"id": "folate", "name": "Folate & B vitamins",
     "text": "Folate processing and B12 absorption, which interact with diet and supplements.",
     "traits": ["folate_mthfr_c677t", "secretor_fut2"]},
    {"id": "pigment", "name": "Pigmentation & sunlight",
     "text": "Several genes set skin, hair and eye colour together. Lighter pigmentation means "
             "less natural protection from UV and more vitamin D made per minute of sun.",
     "traits": ["red_hair_mc1r", "skin_slc24a5", "skin_slc45a2", "eye_color_herc2", "vitamin_d_gc",
                "vitamin_d_dhcr7"]},
    {"id": "clotting", "name": "Blood clotting",
     "text": "Variants that raise clotting tendency act on different steps of the same cascade, "
             "so carrying more than one matters more than either alone.",
     "traits": ["factor_v_leiden", "prothrombin_g20210a"]},
    {"id": "lipids", "name": "Cholesterol & heart",
     "text": "Separate influences on blood lipids and coronary risk, none of them decisive on its own.",
     "traits": ["lipoprotein_a", "pcsk9_r46l", "cad_9p21", "apoe"]},
    {"id": "lungs", "name": "Lungs & smoking",
     "text": "Protection of lung tissue, and how strongly nicotine takes hold.",
     "traits": ["alpha1_antitrypsin_z", "alpha1_antitrypsin_s", "nicotine_chrna5"]},
    {"id": "diet", "name": "Food tolerance & taste",
     "text": "Why the same food is comfortable for one person and not another.",
     "traits": ["lactase_persistence", "celiac_hla_dq25", "bitter_taste_tas2r38", "cilantro_or6a2",
                "caffeine_cyp1a2", "gilbert_ugt1a1", "fads1_fatty_acids", "appetite_mc4r"]},
    {"id": "medicines", "name": "Medicines",
     "text": "Variants that change how quickly common medicines are cleared. The Drug genes page "
             "works these out properly, as star alleles with prescribing guidance.",
     "traits": ["cyp2c19_star2", "cyp2c19_star17", "cyp2c9_star2", "cyp2c9_star3", "cyp3a4_star22",
                "vkorc1_warfarin", "slco1b1_statin", "tpmt_star3c", "nudt15_r139c",
                "mtrnr1_m1555", "mtrnr1_m1494", "g6pd_a_minus", "g6pd_mediterranean"]},
    {"id": "urate", "name": "Uric acid",
     "text": "How efficiently urate is cleared, which interacts with diet and alcohol.",
     "traits": ["urate_abcg2"]},
]

# Gene-environment pairs with published evidence. "exposure" is the thing that can change;
# "consider" is phrased as something to weigh or raise with a clinician, never as a prescription.
EXPOSURES = [
    {"trait": "g6pd_a_minus", "exposure": "Fava beans and certain medicines",
     "why": "In G6PD deficiency, fava beans and some drugs (including primaquine, rasburicase, "
            "nitrofurantoin and high-dose aspirin) can trigger red blood cell breakdown.",
     "consider": "If a result here is notable, confirm it with a clinical G6PD test before it "
                 "matters: this is a standard, cheap blood test, and the finding changes which "
                 "medicines are safe."},
    {"trait": "g6pd_mediterranean", "exposure": "Fava beans and certain medicines",
     "why": "The Mediterranean variant usually causes a more severe enzyme deficiency than the A− variant.",
     "consider": "Same as above: a clinical test settles it."},
    {"trait": "mtrnr1_m1555", "exposure": "Aminoglycoside antibiotics",
     "why": "This mitochondrial variant can cause permanent hearing loss after a single standard "
            "dose of gentamicin or a related antibiotic.",
     "consider": "Worth telling a doctor before any hospital admission, since these antibiotics are "
                 "given urgently in sepsis. Confirm with a clinical test."},
    {"trait": "mtrnr1_m1494", "exposure": "Aminoglycoside antibiotics",
     "why": "Same mechanism as m.1555A>G, at a different position.",
     "consider": "As above."},
    {"trait": "alcohol_flush_aldh2", "exposure": "Alcohol",
     "why": "Reduced ALDH2 lets acetaldehyde, a recognised carcinogen, build up. In people who "
            "flush and still drink regularly, oesophageal cancer risk is substantially higher. "
            "This is one of the best-replicated gene-environment effects known.",
     "consider": "Flushing is a signal worth heeding rather than drinking through."},
    {"trait": "red_hair_mc1r", "exposure": "Sunlight",
     "why": "MC1R variants reduce the protective pigment response to UV and raise skin cancer risk "
            "independently of how fair the skin looks.",
     "consider": "Sun protection and skin checks matter more than usual; this is modifiable."},
    {"trait": "hfe_hemochromatosis", "exposure": "Dietary iron",
     "why": "Two copies of C282Y can cause iron to accumulate over decades, with damage that is "
            "preventable if caught early. Many carriers never develop it.",
     "consider": "Ferritin and transferrin saturation are simple blood tests. Avoid iron "
                 "supplements unless a test shows you need them."},
    {"trait": "alpha1_antitrypsin_z", "exposure": "Smoking and lung irritants",
     "why": "Alpha-1 antitrypsin protects lung tissue. With a deficient type, smoking causes "
            "emphysema far earlier and faster than it otherwise would.",
     "consider": "Not smoking matters much more for this genotype than for most people."},
    {"trait": "celiac_hla_dq25", "exposure": "Gluten",
     "why": "Nearly everyone with coeliac disease carries DQ2.5 or DQ8, but so do about a third of "
            "people without it. The absence of these types is far more informative than their presence.",
     "consider": "Never start a gluten-free diet on genetics alone: testing for coeliac disease "
                 "requires eating gluten, so removing it first makes diagnosis harder."},
    {"trait": "lactase_persistence", "exposure": "Dairy",
     "why": "Whether lactase keeps working into adulthood.",
     "consider": "Symptoms are the real test; many people without persistence still tolerate "
                 "yoghurt and hard cheese."},
    {"trait": "nicotine_chrna5", "exposure": "Tobacco",
     "why": "Associated with how heavily people smoke once they start, and with how hard quitting is.",
     "consider": "If you smoke, this is an argument for more support when quitting, not a reason to expect failure."},
    {"trait": "caffeine_cyp1a2", "exposure": "Caffeine",
     "why": "Slower metabolisers keep caffeine in the blood longer. Studies linking this to heart "
            "risk disagree with each other, so treat the association as unsettled.",
     "consider": "Sleep quality and timing are the practical signal here."},
    {"trait": "fads1_fatty_acids", "exposure": "Oily fish and seed oils",
     "why": "This step converts plant-based omega-3 and omega-6 into the long-chain forms the "
            "body uses. A slower version means less is produced from plant sources; oily fish "
            "and algae oil supply the long-chain forms directly and skip the step entirely.",
     "consider": "If the slower version shows up, direct sources matter more than flaxseed or "
                 "walnuts. Diet dominates this one either way."},
    {"trait": "vitamin_d_gc", "exposure": "Sunlight and vitamin D",
     "why": "Affects measured vitamin D levels, which also depend heavily on latitude, season and skin tone.",
     "consider": "A blood test tells you your actual level; genotype only shifts the odds."},
    {"trait": "secretor_fut2", "exposure": "Norovirus and gut bacteria",
     "why": "Non-secretors resist the most common norovirus strains and differ in B12 absorption "
            "and gut flora.",
     "consider": "Interesting rather than actionable."},
]

NOTABLE = "notable"


def build(traits: list[dict], carriers: list[dict] | None, pgx: list[dict] | None,
          roh: dict | None, pleiotropy: list[dict] | None) -> dict:
    """Assemble the cross-page view from results the session has already computed."""
    by_id = {t["id"]: t for t in traits}

    pathways = []
    for p in PATHWAYS:
        found = [by_id[i] for i in p["traits"] if i in by_id and by_id[i]["status"] == "called"]
        if not found:
            continue
        notable = [t for t in found if t.get("flag") == NOTABLE]
        pathways.append({**{k: p[k] for k in ("id", "name", "text")},
                         "results": [{"id": t["id"], "title": t["title"], "label": t.get("label", ""),
                                      "summary": t.get("summary", ""), "flag": t.get("flag"),
                                      "evidence": t.get("evidence")} for t in found],
                         "n": len(found), "n_notable": len(notable)})

    exposures = []
    for e in EXPOSURES:
        t = by_id.get(e["trait"])
        if not t or t["status"] != "called":
            continue
        exposures.append({**e, "title": t["title"], "label": t.get("label", ""),
                          "summary": t.get("summary", ""), "flag": t.get("flag"),
                          "evidence": t.get("evidence"), "evidence_name": t.get("evidence_name")})
    exposures.sort(key=lambda x: (x.get("flag") != NOTABLE, x.get("evidence") or "Z"))

    stands_out = []
    for t in traits:
        if t["status"] == "called" and t.get("flag") == NOTABLE:
            stands_out.append({"kind": "trait", "title": t["title"], "detail": t.get("label") or t.get("summary", ""),
                               "evidence": t.get("evidence"), "href": f"#/traits/{t['id']}"})
    for f in carriers or []:
        # Chips miscall rare variants often, and a summary page is the worst place to surface a
        # probable error about a serious gene. The carrier page hides these by default too.
        if (f.get("qc") or {}).get("level") == "probable_false_positive":
            continue
        if f.get("status") != "typical":
            stands_out.append({"kind": "carrier", "title": f.get("gene", ""), "detail": f.get("headline", ""),
                               "evidence": None, "href": "#/carrier"})
    for g in pgx or []:
        ph = g.get("phenotype")
        if ph and "Normal" not in ph and "no phenotype" not in ph.lower():
            stands_out.append({"kind": "drug", "title": f"{g['gene']}: {ph}", "detail": g.get("drugs", ""),
                               "evidence": None, "href": "#/pgx"})
    if roh and roh.get("long_mb", 0) >= 50:
        stands_out.append({"kind": "roh", "title": "Long runs of homozygosity",
                           "detail": f"{roh['long_mb']:.0f} Mb in runs over 8 Mb", "evidence": None,
                           "href": "#/roh"})
    return {
        "pathways": pathways,
        "exposures": exposures,
        "stands_out": stands_out,
        "pleiotropy": pleiotropy or [],
        "counts": {"called": sum(1 for t in traits if t["status"] == "called"),
                   "notable": sum(1 for t in traits if t.get("flag") == NOTABLE)},
    }
