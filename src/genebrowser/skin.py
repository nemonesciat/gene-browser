"""Skin colour: what the published model says about each variant you carry.

This set out to compute a composite score and stopped when the source turned out not to
support one. The reason is worth recording, because the table looks like model parameters
and is not.

Walsh et al. 2017 built a 36-SNP model for five skin colour categories (Human Genetics
136:847-863, open access under CC BY). Its Table 2 prints beta coefficients, and the paper's
discussion says the deployed model is a multinomial logistic regression. But the table's own
caption describes the "contribution of each of the 36 selected SNP predictors towards
binomial prediction categories", and its footnote says each category was measured as that
category versus the rest. Those are five separate one-versus-rest fits, reported so a reader
can see which variant matters where. They are not the multinomial model's coefficients,
which is also why no intercepts are printed: these numbers were never meant to be executed.

Summing them is therefore not a rougher version of the published predictor; it is a
different and unsound calculation, and it produces visible nonsense. rs1426654 is the
strongest skin pigmentation variant known, and its only informative coefficients here - for
Very Pale and Pale - are the two that are degenerate, 15.5 and 17.7 at p > 0.99, the runaway
fit of an allele absent from those categories in training. Drop those, as one must, and what
survives for that variant is a negative Dark-Black coefficient, so carrying none of the
dark-associated allele pushes a Dark-Black total upward. Scored that way a European-ancestry
genome came out highest for Dark-Black, which is not a presentation problem to be captioned
around.

So this module reports evidence and computes no total. For each variant it gives your
genotype, how many copies of the counted allele you carry, how many copies an average person
across the 26 reference populations carries, and what the paper published for that variant in
each category with its p-value. Degenerate coefficients are marked rather than shown as
findings. That is what the source supports, and it is the same principle the rest of the
Visible traits page runs on: the rows are more informative than a number built on top of them.
"""

from __future__ import annotations

import json
from functools import lru_cache
from importlib import resources

from .genome import Genome

SIGNIFICANT = 0.05


@lru_cache(maxsize=1)
def model() -> dict | None:
    """The shipped Walsh 2017 coefficients, or None if the data file is missing."""
    try:
        f = resources.files("genebrowser") / "data" / "skin_model.json"
        return json.loads(f.read_text(encoding="utf-8"))
    except (FileNotFoundError, OSError, json.JSONDecodeError):
        return None


def _genotype(genome: Genome, rsid: str) -> str | None:
    c = genome.get(rsid)
    return c.alleles if c and c.is_called else None


def report(genome: Genome) -> dict:
    """Per-variant published coefficients alongside your own genotype. No totals."""
    m = model()
    if not m:
        return {"installed": False, "categories": [], "variants": [], "untyped": [],
                "typed": 0, "total": 0}

    cats = m["categories"]
    variants, untyped = [], []
    for rsid, rec in sorted(m["variants"].items(), key=lambda kv: kv[1]["rank"]):
        gt = _genotype(genome, rsid)
        copies = gt.count(rec["allele"]) if gt else None
        weights = {}
        for c in cats:
            w = rec["weights"][c]
            weights[c] = {"beta": w["beta"], "p": w["p"], "unstable": w["unstable"],
                          "significant": not w["unstable"] and w["p"] < SIGNIFICANT}
        if gt is None:
            untyped.append(rsid)
        variants.append({"rsid": rsid, "gene": rec["gene"], "consequence": rec["consequence"],
                         "rank": rec["rank"], "allele": rec["allele"],
                         "published_allele": rec["published_allele"],
                         "mean_dosage": rec["mean_dosage"], "genotype": gt, "copies": copies,
                         "typed": gt is not None, "weights": weights})

    return {"installed": True, "source": m["_meta"],
            "categories": [{"id": c, "name": m["category_names"][c]} for c in cats],
            "variants": variants, "untyped": untyped,
            "typed": sum(1 for v in variants if v["typed"]), "total": len(m["variants"])}
