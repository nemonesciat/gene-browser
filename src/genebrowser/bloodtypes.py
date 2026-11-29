"""Blood group types predicted from array markers, with the limits stated plainly.

Every mapping below was checked against Ensembl GRCh37, NCBI dbSNP and ClinVar, UniProt's
antigen annotations, and the primary literature; alleles are written on the **forward strand**,
the way consumer files report them. Two things that look obvious are wrong, and both are
handled here:

  * **The reference genome carries the O allele.** rs8176719 is the 261delG that inactivates
    the ABO enzyme, and GRCh37 has the deletion, so "reference" means O. Consumer files encode
    it as D/I rather than as bases: D is the deletion (O), I the intact allele (A or B).
  * **The Lewis reference base is the non-functional one.** At rs812936 the GRCh37 base (G)
    is the inactivating allele, so treating reference as normal inverts the result.

Three markers are palindromic (C/G or A/T), where strand cannot be read off the alleles:
rs8176747, rs7853989 and rs609320. A heterozygous call is still safe, since one of each allele
is present whichever strand it came from; a homozygous call is only used once a non-palindromic
marker in the same system has shown which strand the file uses.

**Never use this for a transfusion or in pregnancy care.** Blood banks type serologically every
time, for good reason: SNP-based ABO prediction agrees with serology about 97% of the time
(Opi et al. 2023), and the misses are real people, not rounding. Subgroups such as A2, cis-AB,
B(A) and the O2 allele are invisible here.

Sources: Yamamoto, Annals of Blood 2021 (doi:10.21037/aob-20-71); Opi et al., PLoS Genetics
2023 (doi:10.1371/journal.pgen.1010910); ClinVar VCV000017736 (ABO*B haplotype), VCV000018395
(Duffy), VCV000012945 (secretor), VCV000017846 (Colton), VCV000031082 (Kell Js);
UniProt P16442, Q16570, P23276, P29972, P18577, Q10981, P21217, Q02161.
"""

from __future__ import annotations

COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}
PALINDROMIC = {frozenset("AT"), frozenset("CG")}


# Markers with only two alleles in dbSNP. Only these can establish which strand a file uses:
# where three or four alleles are known, an unexpected letter is as likely to be a real third
# allele as a strand flip, so "rescuing" it by complementing would invent a result.
STRAND_MARKERS = (("rs2814778", "T", "C"), ("rs12075", "G", "A"),
                  ("rs8176038", "A", "G"), ("rs601338", "G", "A"))


def detect_strand(genome) -> int:
    """+1 forward, -1 complemented, 0 when no two-allele marker was genotyped to say.

    0 matters: a palindromic marker read on an assumed strand is a coin flip dressed up as a
    result, so those are declined rather than guessed.
    """
    forward = reverse = 0
    for rsid, a, b in STRAND_MARKERS:
        c = genome.get(rsid)
        if c is None or not c.is_snv or len(c.alleles) != 2:
            continue
        obs, expected = set(c.alleles), {a, b}
        if obs <= expected:
            forward += 1
        elif {COMPLEMENT[x] for x in obs} <= expected:
            reverse += 1
    if forward == reverse == 0:
        return 0
    return -1 if reverse > forward else 1


def _read(genome, rsid: str, a: str, b: str, strand: int = 0):
    """Return (genotype written in {a,b} letters, None) or (None, reason)."""
    c = genome.get(rsid)
    if c is None or not c.is_snv or len(c.alleles) != 2:
        return None, "not genotyped"
    expected = {a, b}
    palindromic = frozenset(expected) in PALINDROMIC
    if palindromic and len(set(c.alleles)) == 2:
        return a + b, None          # heterozygous: one of each, whichever strand it came from
    if palindromic and strand == 0:
        return None, ("this marker's two alleles are complements of each other, and no two-allele "
                      "marker in the file established which strand it uses")
    letters = c.alleles if strand >= 0 else "".join(COMPLEMENT[x] for x in c.alleles)
    if set(letters) <= expected:
        return letters, None
    return None, "unexpected alleles (possible third allele at this marker)"


def _count(gt: str, allele: str) -> int:
    return gt.count(allele)


def abo(genome, strand: int = 0) -> dict:
    """ABO group. rs8176719 gives O status; rs8176746 separates A from B; the rest confirm."""
    out = {"system": "ABO", "name": "ABO blood group", "markers": [], "result": None,
           "confidence": None, "notes": []}
    c = genome.get("rs8176719")
    o_state = None
    if c is not None and set(c.alleles) <= {"D", "I"} and len(c.alleles) == 2:
        o_state = c.alleles.count("D")  # copies of the 261 deletion = O alleles
        out["markers"].append({"rsid": "rs8176719", "genotype": c.alleles,
                               "reads": f"{o_state} O allele{'s' if o_state != 1 else ''} (261del)"})
    # A-type vs B-type letters on the forward strand, from the verified ABO*B haplotype
    ab = {}
    for rsid, a_allele, b_allele in (("rs8176746", "G", "T"), ("rs8176741", "G", "A"),
                                     ("rs8176749", "C", "T"), ("rs8176747", "C", "G"),
                                     ("rs7853989", "G", "C")):
        gt, _ = _read(genome, rsid, a_allele, b_allele, strand)
        if gt:
            ab[rsid] = (gt, a_allele, b_allele)
            out["markers"].append({"rsid": rsid, "genotype": gt,
                                   "reads": f"{_count(gt, b_allele)} B-type copies"})
    primary = ab.get("rs8176746")
    if o_state == 2:
        out["result"], out["confidence"] = "O", "high"
        out["notes"].append("Both copies carry the 261 deletion, so neither makes a working "
                            "A or B enzyme.")
    elif primary and o_state is not None:
        gt, a_allele, b_allele = primary
        b_copies = _count(gt, b_allele)
        if o_state == 0:
            out["result"] = {0: "A", 1: "AB", 2: "B"}[b_copies]
            out["confidence"] = "high"
        elif o_state == 1:
            if b_copies == 0:
                out["result"], out["confidence"] = "A", "high"
            elif b_copies == 2:
                out["result"], out["confidence"] = "B", "high"
            else:
                out["result"], out["confidence"] = "B", "low"
                out["notes"].append("One O allele and one of each A/B letter, and this file "
                                    "cannot say which letters sit on the same copy. The usual "
                                    "reading is B plus O, because the 261 deletion arose on an "
                                    "A-type background, but A plus a rare O-on-B copy would look "
                                    "identical. This is where most published errors occur.")
    elif primary:
        gt, a_allele, b_allele = primary
        out["result"] = None
        out["notes"].append("The marker that detects the O allele is missing from this file, so "
                            "only the A/B letters can be read: "
                            f"{_count(gt, b_allele)} B-type copies. O cannot be ruled in or out.")
    # the O2 allele carries the B letter at rs7853989 on an otherwise A-type background
    r53 = ab.get("rs7853989")
    r46 = ab.get("rs8176746")
    if r53 and r46 and _count(r53[0], r53[2]) and not _count(r46[0], r46[2]):
        out["notes"].append("One marker reads B-type while the others read A-type. That pattern "
                            "also fits the O2 allele, which these markers cannot detect and which "
                            "would make the true group O.")
    out["caveats"] = [
        "Agreement with laboratory typing is about 97% for this method (Opi et al. 2023).",
        ("Subgroups are invisible here: A2 (common, still group A), and the rarer cis-AB, B(A), "
         "Ax and A3. The O2 allele, which these markers cannot see, would be called A."),
    ]
    return out


def _simple(genome, system, name, rsid, a, b, labels, note="", strand: int = 0) -> dict:
    gt, info = _read(genome, rsid, a, b, strand)
    d = {"system": system, "name": name, "markers": [], "result": None, "confidence": None,
         "notes": [note] if note else []}
    if not gt:
        d["notes"].append(f"{rsid}: {info}.")
        return d
    n = _count(gt, b)
    d["markers"].append({"rsid": rsid, "genotype": gt, "reads": labels[n]})
    d["result"], d["confidence"] = labels[n], "high"
    return d


def duffy(genome, strand: int = 0) -> dict:
    """Fy(a)/Fy(b) from rs12075, silenced by the GATA promoter variant rs2814778."""
    d = {"system": "FY", "name": "Duffy", "markers": [], "result": None, "confidence": None,
         "notes": []}
    gata, _ = _read(genome, "rs2814778", "T", "C", strand)
    if gata:
        silenced = _count(gata, "C")
        d["markers"].append({"rsid": "rs2814778", "genotype": gata,
                             "reads": f"{silenced} silencing copies (GATA box)"})
        if silenced == 2:
            d["result"], d["confidence"] = "Fy(a−b−)", "high"
            d["notes"].append("Both copies carry the promoter change that switches Duffy off in "
                              "red cells. This is the most common Duffy type in people of West "
                              "and Central African descent, and it blocks the main route "
                              "Plasmodium vivax malaria uses to enter red cells.")
            return d
    gt, info2 = _read(genome, "rs12075", "G", "A", strand)
    if not gt:
        d["notes"].append(f"rs12075: {info2}.")
        return d
    b_copies = _count(gt, "A")
    d["markers"].append({"rsid": "rs12075", "genotype": gt, "reads": f"{b_copies} Fy(b) copies"})
    d["result"] = {0: "Fy(a+b−)", 1: "Fy(a+b+)", 2: "Fy(a−b+)"}[b_copies]
    d["confidence"] = "high"
    d["notes"].append("Matters mainly for transfusion matching and for malaria biology.")
    return d


def kell(genome, strand: int = 0) -> dict:
    d = {"system": "KEL", "name": "Kell", "markers": [], "result": None, "confidence": None,
         "notes": []}
    gt, info = _read(genome, "rs8176058", "G", "A", strand)
    if gt:
        k_copies = _count(gt, "A")
        d["markers"].append({"rsid": "rs8176058", "genotype": gt, "reads": f"{k_copies} K copies"})
        d["result"] = {0: "K− k+", 1: "K+ k+", 2: "K+ k−"}[k_copies]
        d["confidence"] = "high"
        if k_copies:
            d["notes"].append("K is the most immunogenic red cell antigen after ABO and RhD: "
                              "K-negative people can make anti-K antibodies after transfusion or "
                              "pregnancy, which is why it is matched for.")
    else:
        d["notes"].append(f"rs8176058: {info}.")
    js, _ = _read(genome, "rs8176038", "A", "G", strand)
    if js:
        a_copies = _count(js, "G")
        d["markers"].append({"rsid": "rs8176038", "genotype": js,
                             "reads": {0: "Js(a−b+)", 1: "Js(a+b+)", 2: "Js(a+b−)"}[a_copies]})
    return d


def secretor(genome, strand: int = 0) -> dict:
    return _simple(
        genome, "FUT2", "Secretor status", "rs601338", "G", "A",
        {0: "Secretor", 1: "Secretor (one non-secretor copy)", 2: "Non-secretor"},
        "Secretors put ABO antigens into saliva and other fluids. Non-secretors resist the "
        "commonest norovirus strains and differ in gut bacteria and B12 levels.", strand)


def colton(genome, strand: int = 0) -> dict:
    return _simple(genome, "CO", "Colton", "rs28362692", "C", "T",
                   {0: "Co(a+b−)", 1: "Co(a+b+)", 2: "Co(a−b+)"},
                   "A water-channel protein (aquaporin-1). Rarely relevant outside transfusion.", strand)


def lewis(genome, strand: int = 0) -> dict:
    """FUT3 status only. A Lewis phenotype needs more alleles than an array carries."""
    d = {"system": "LE", "name": "Lewis (partial)", "markers": [], "result": None,
         "confidence": None, "notes": []}
    gt, info = _read(genome, "rs812936", "A", "G", strand)
    if not gt:
        d["notes"].append(f"rs812936: {info}.")
        return d
    off = _count(gt, "G")
    d["markers"].append({"rsid": "rs812936", "genotype": gt,
                         "reads": f"{off} inactivating cop{'y' if off == 1 else 'ies'} (Trp68Arg)"})
    d["notes"].append("Only one of the several FUT3 variants that switch Lewis off is on this "
                      "chip, and the Lewis type you express also depends on secretor status, so "
                      "no Lewis phenotype is reported here. Note the reference genome carries the "
                      "non-working version of this marker, which catches tools out.")
    return d


def rhce(genome, strand: int = 0) -> dict:
    d = {"system": "RHCE", "name": "Rh E/e", "markers": [], "result": None, "confidence": None,
         "notes": []}
    gt, info = _read(genome, "rs609320", "C", "G", strand)
    if not gt:
        d["notes"].append(f"rs609320: {info}. This marker is palindromic, so a homozygous call "
                          "cannot be read without knowing which strand the file uses.")
        return d
    e_copies = _count(gt, "G")
    d["markers"].append({"rsid": "rs609320", "genotype": gt, "reads": f"{e_copies} E copies"})
    d["result"] = {0: "E− e+", 1: "E+ e+", 2: "E+ e−"}[e_copies]
    d["confidence"] = "high" if e_copies == 1 else "moderate"
    d["notes"].append("This is the E/e antigen of the RhCE gene. It is not the RhD factor that "
                      "'Rh positive' refers to.")
    return d


def rhd_explainer() -> dict:
    return {
        "system": "RHD", "name": "Rh factor (D)", "markers": [], "result": None,
        "confidence": None,
        "notes": [("**Rh positive or negative cannot be determined from a file like this**, and "
                  "no tool should claim otherwise. In most Rh-negative Europeans the whole RHD "
                  "gene is missing, and a genotyping chip only reports letters at positions that "
                  "exist: it cannot see an absence. Laboratories establish Rh status with PCR "
                  "across the deletion, by sequencing coverage, or simply by testing the blood. "
                  "Elsewhere the picture differs again: most Rh-negative people of African "
                  "descent carry an inactive copy rather than no copy, and the Asian DEL type "
                  "types as negative while the gene is present.")],
        "caveats": [],
    }


def report(genome) -> dict:
    strand = detect_strand(genome)
    systems = [abo(genome, strand), rhd_explainer(), rhce(genome, strand), kell(genome, strand),
               duffy(genome, strand), colton(genome, strand), secretor(genome, strand),
               lewis(genome, strand)]
    return {"systems": [s for s in systems if s.get("markers") or s.get("notes")],
            "called": sum(1 for s in systems if s.get("result")),
            "strand": {1: "forward", -1: "complemented", 0: "could not be established"}[strand]}
