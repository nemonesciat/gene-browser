"""Plausibility flags for genotype calls from consumer genotyping arrays.

Genotyping chips (AncestryDNA, 23andMe, MyHeritage, FTDNA) are accurate for common variants
but unreliable for rare ones. A rare variant has few carriers in the data used to calibrate
the chip's genotype clusters, so calls for it are often wrong. Re-testing studies found that
most very rare "pathogenic" chip calls were not real (Weedon et al., BMJ 2021;
Tandy-Connor et al., Genet Med 2018).

The strongest warning sign is a *homozygous* call for a rare variant. If one person in a
thousand carries one copy, about one in a million should carry two (Hardy-Weinberg), so a
miscalled cluster is a far likelier explanation.

The thresholds below are deliberately simple heuristics, not a validated error model. They
only decide how loudly to say "verify this".
"""

from __future__ import annotations

from dataclasses import asdict, dataclass

ARRAY_FORMATS = {"23andme", "ancestrydna", "myheritage", "csv"}

PROBABLE = "probable_false_positive"
POSSIBLE = "possible_false_positive"
OK = "plausible"

LABELS = {
    PROBABLE: "Probable false positive",
    POSSIBLE: "Possible false positive",
    OK: "Plausible call",
}


@dataclass
class CallQuality:
    level: str
    label: str
    reason: str
    af: float | None = None
    af_source: str | None = None
    expected_carriers: str = ""
    expected_homozygotes: str = ""

    def to_dict(self) -> dict:
        return asdict(self)


def one_in(p: float) -> str:
    if p <= 0:
        return "essentially never"
    n = 1 / p
    if n < 1.5:
        return "most people"
    for unit, div in (("billion", 1e9), ("million", 1e6)):
        if n >= div:
            return f"about 1 in {n / div:,.1f} {unit}".replace(".0 ", " ")
    return f"about 1 in {n:,.0f}"


def assess(copies: int, af: float | None, af_source: str | None = None,
           hemizygous: bool = False, platform: str = "array") -> CallQuality:
    """How plausible is carrying ``copies`` of an allele with population frequency ``af``?"""
    if platform != "array" or copies <= 0:
        return CallQuality(OK, LABELS[OK], "", af, af_source)

    carriers = homs = ""
    if af is not None:
        carriers = one_in(af if hemizygous else 2 * af * (1 - af) + af * af)
        homs = "" if hemizygous else one_in(af * af)

    if (af is None or af == 0) and copies >= 2 and not hemizygous:
        return CallQuality(
            PROBABLE, LABELS[PROBABLE],
            "Your chip reports two copies of a variant so rare it has no recorded population "
            "frequency. Two copies of such a variant would be expected in far fewer than one in a "
            "million people; a genotyping error is much more likely.",
            af, af_source)

    if af is None or af == 0:
        return CallQuality(
            POSSIBLE, LABELS[POSSIBLE],
            "This variant has no recorded population frequency, which usually means it is very "
            "rare. Very rare variants are the ones genotyping chips most often miscall. "
            "Treat as unconfirmed until tested with a clinical-grade method.",
            af, af_source)

    if copies >= 2 and not hemizygous:
        if af < 0.005:
            return CallQuality(
                PROBABLE, LABELS[PROBABLE],
                f"Your chip reports two copies, but only {homs} people are expected to have two "
                f"copies of a variant this rare ({af:.4%} of chromosomes in {af_source}). "
                "A genotyping error is much more likely than a true result.",
                af, af_source, carriers, homs)
        if af < 0.05:
            return CallQuality(
                POSSIBLE, LABELS[POSSIBLE],
                f"Two copies of this variant is uncommon ({homs} people). Chip calls for "
                "homozygous uncommon variants are worth confirming before reading much into them.",
                af, af_source, carriers, homs)
        return CallQuality(OK, LABELS[OK], f"Common enough that two copies is unremarkable ({homs}).",
                           af, af_source, carriers, homs)

    # one copy (or a single X/Y copy)
    if af < 1e-4:
        return CallQuality(
            PROBABLE, LABELS[PROBABLE],
            f"Only {carriers} people carry this variant. On consumer chips, calls this rare were "
            "false in the majority of re-tested cases.",
            af, af_source, carriers, homs)
    if af < 1e-3:
        return CallQuality(
            POSSIBLE, LABELS[POSSIBLE],
            f"Rare ({carriers} people carry it). Chip calls for rare variants are often wrong; "
            "confirm with a clinical test before relying on it.",
            af, af_source, carriers, homs)
    return CallQuality(OK, LABELS[OK], f"Carried by {carriers} people.", af, af_source, carriers, homs)


def platform_for(source_format: str) -> str:
    return "array" if source_format in ARRAY_FORMATS else "sequencing"
