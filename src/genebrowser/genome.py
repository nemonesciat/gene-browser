"""In-memory model of a person's genotype calls.

All consumer raw-data formats we support report alleles on the forward (+) strand of
the reference genome, so curated knowledge in this project is written in forward-strand
orientation as well. Public databases that may use the other strand are reconciled with
``Genome.dosage(..., allow_flip=True)``.
"""

from __future__ import annotations

from dataclasses import dataclass, field

COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}
BASES = frozenset("ACGT")

# Normalised chromosome names. Ancestry uses 23=X, 24=Y, 25=PAR (XY), 26=MT.
_CHROM_ALIASES = {"23": "X", "24": "Y", "25": "XY", "26": "MT", "M": "MT", "0": "0"}


def normalize_chrom(raw: str) -> str:
    c = raw.strip().upper().removeprefix("CHR")
    return _CHROM_ALIASES.get(c, c)


def complement(allele: str) -> str:
    return "".join(COMPLEMENT.get(b, b) for b in allele)


def is_palindromic(a1: str, a2: str) -> bool:
    """A/T and C/G SNPs look identical on both strands, so strand can't be inferred."""
    return COMPLEMENT.get(a1) == a2


@dataclass(frozen=True, slots=True)
class Call:
    rsid: str
    chrom: str
    pos: int
    alleles: str  # "AG", "A" (haploid), "" (no call), "DI" (indel codes)

    @property
    def is_called(self) -> bool:
        return bool(self.alleles)

    @property
    def is_snv(self) -> bool:
        return bool(self.alleles) and set(self.alleles) <= BASES

    @property
    def genotype(self) -> str:
        """Order-independent genotype string, e.g. 'AG' (never 'GA')."""
        return "".join(sorted(self.alleles))


@dataclass
class Genome:
    source_format: str
    build: str | None = None
    calls: dict[str, Call] = field(default_factory=dict)
    by_position: dict[tuple[str, int], Call] = field(default_factory=dict)
    total_rows: int = 0
    _stats: dict | None = field(default=None, repr=False, compare=False)

    def add(self, call: Call) -> None:
        self._stats = None
        self.total_rows += 1
        self.calls[call.rsid] = call
        if call.pos > 0:
            self.by_position[(call.chrom, call.pos)] = call

    def __len__(self) -> int:
        return len(self.calls)

    def __contains__(self, rsid: str) -> bool:
        return rsid in self.calls

    def get(self, rsid: str) -> Call | None:
        return self.calls.get(rsid)

    def lookup(self, rsid: str | None = None, chrom: str | None = None,
               pos: int | None = None) -> Call | None:
        if rsid and rsid in self.calls:
            return self.calls[rsid]
        if chrom and pos:
            return self.by_position.get((normalize_chrom(chrom), int(pos)))
        return None

    def dosage(self, call: Call | None, allele: str, other: str | None = None,
               allow_flip: bool = False) -> int | None:
        """How many copies of ``allele`` this person carries at ``call``.

        Returns ``None`` when it can't be determined (no call, indel, or a strand
        mismatch that can't be resolved). With ``allow_flip`` the complement of
        ``allele`` is used when the forward-strand allele is clearly absent from the
        observed alleles and the SNP is not palindromic.
        """
        if call is None or not call.is_snv:
            return None
        allele = allele.upper()
        observed = set(call.alleles)
        if not allow_flip or allele not in BASES:
            return call.alleles.count(allele)

        if other:
            other = other.upper()
            expected = {allele, other}
            if observed <= expected:
                if is_palindromic(allele, other):
                    return None  # A/T or C/G: can't be sure which strand the source used
                return call.alleles.count(allele)
            if observed <= {complement(a) for a in expected}:
                return call.alleles.count(complement(allele))
            return None  # matches neither strand: unreliable

        # Only the effect allele is known (e.g. GWAS Catalog). Be conservative.
        if allele in observed:
            return call.alleles.count(allele)
        if complement(allele) in observed:
            return None  # could be a strand flip or a palindromic SNP: unknowable
        return 0

    # ---- quality summaries -------------------------------------------------

    def stats(self) -> dict:
        """Quality summary (cached; it walks every call)."""
        if self._stats is None:
            self._stats = self._compute_stats()
        return dict(self._stats)

    def _compute_stats(self) -> dict:
        called = sum(1 for c in self.calls.values() if c.is_called)
        auto_het = auto_called = 0
        x_het = x_called = y_called = 0
        for c in self.calls.values():
            if not c.is_snv:
                continue
            if c.chrom == "X":
                x_called += 1
                x_het += len(c.alleles) == 2 and c.alleles[0] != c.alleles[1]
            elif c.chrom == "Y":
                y_called += 1
            elif c.chrom.isdigit():
                auto_called += 1
                auto_het += len(c.alleles) == 2 and c.alleles[0] != c.alleles[1]
        return {
            "format": self.source_format,
            "build": self.build or "unknown",
            "rows": self.total_rows,
            "markers": len(self.calls),
            "called": called,
            "call_rate": called / len(self.calls) if self.calls else 0.0,
            "autosomal_heterozygosity": auto_het / auto_called if auto_called else 0.0,
            "x_heterozygosity": x_het / x_called if x_called else 0.0,
            "y_calls": y_called,
            "inferred_chromosomal_sex": self._infer_sex(x_het, x_called, y_called),
        }

    @staticmethod
    def _infer_sex(x_het: int, x_called: int, y_called: int) -> str:
        if x_called < 100:
            return "undetermined"
        rate = x_het / x_called
        if rate < 0.02 and y_called > 50:
            return "XY (likely)"
        if rate > 0.05 and y_called < 50:
            return "XX (likely)"
        return "undetermined"
