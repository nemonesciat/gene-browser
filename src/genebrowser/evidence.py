"""Evidence tiers and categories shared by every part of the report.

Every finding carries a tier so a reader can always tell a textbook result
(lactase persistence) from a fun-but-shaky one (a 'warrior gene').
"""

from __future__ import annotations

TIERS = {
    "A": {
        "name": "Well established",
        "blurb": "Replicated many times, large effect, mechanism understood. Often used in "
                 "clinical genetics or textbooks.",
    },
    "B": {
        "name": "Moderate",
        "blurb": "Replicated in large studies, but each variant explains only a small part of "
                 "the trait. Lifestyle and other genes usually matter more.",
    },
    "C": {
        "name": "Preliminary",
        "blurb": "Reported in a few studies, mixed replication, or only in some populations.",
    },
    "D": {
        "name": "Speculative / for fun",
        "blurb": "Popular findings that mostly failed to replicate in large studies. Shown "
                 "because people ask about them, not because they predict anything.",
    },
}

CATEGORIES = {
    "metabolism": "Metabolism & nutrition",
    "drug_response": "Drug response (pharmacogenomics)",
    "health": "Health predispositions",
    "physical": "Physical traits",
    "fitness": "Fitness & body",
    "sensory": "Senses & taste",
    "behavior": "Behaviour & personality",
    "other": "Other",
}

CATEGORY_ORDER = list(CATEGORIES)
