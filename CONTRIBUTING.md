# Contributing to Gene Browser

Thanks for helping. The most valuable contributions are **well-sourced curated traits** and
**honest evidence grading**.

## Ground rules

1. **Never commit real genetic data**, yours or anyone else's. Use
   `python scripts/make_synthetic_genome.py` or `genebrowser serve --demo` for testing.
2. Every trait needs an evidence tier that a sceptical geneticist would agree with. When in
   doubt, grade lower.
3. Write in plain language. Explain what the variant does, how big the effect is, and what else matters.
4. No medical directives ("you should take X"). Pointing people to a doctor is fine.

## Adding a curated trait

Traits live in `src/genebrowser/data/traits/*.yaml`.

```yaml
- id: lactase_persistence            # unique snake_case id
  title: Lactose tolerance           # shown in the UI
  category: metabolism               # metabolism | drug_response | health | physical | fitness | sensory | behavior
  evidence: A                        # A | B | C | D  (see README)
  sensitive: false                   # true = hidden unless the user opts in
  genes: [MCM6, LCT]
  description: >
    What the gene/variant does.
  caveats: >
    Population limits, effect size, what else matters.
  rule:
    type: allele_count               # allele_count | genotype | haplotype
    rsid: rs4988235
    allele: A                        # FORWARD (+) strand, GRCh37
    outcomes:
      0: {label: ..., flag: notable, summary: ...}   # flag: typical | notable | info
      1: {label: ..., flag: typical}
      2: {label: ..., flag: typical}
  references:
    - {title: "...", url: "https://..."}
```

- `genotype` rules key outcomes by genotype (`AA`, `AG`, `GG`). Order doesn't matter.
- `haplotype` rules call a Python handler in `curated.py` (e.g. `apoe`, `hfe`) and key outcomes
  by whatever the handler returns.

### Strand orientation (important)

23andMe and AncestryDNA report alleles on the **forward (+) strand of GRCh37**. Many papers
and gene-centric resources use the gene's coding strand, which for genes on the minus strand is the
**complement**. For example, the MTHFR C677T "T" allele appears as **A** in raw files. Always check
the forward-strand alleles in dbSNP before writing a rule, and add a test.

For coding variants, add an `expect: {gene: GENE, aa: X}` line to the rule (the amino acid the
counted allele encodes), then run:

```bash
python scripts/verify_traits.py         # checks every curated allele against Ensembl VEP
python scripts/build_proxies.py rsNEW   # adds proxy SNPs for a new marker
```

## Development

```bash
pip install -e ".[dev]"
pytest
ruff check .
```
