# Gene Browser

**Explore your own DNA raw data: free, open source, and 100% on your own computer.**

If you've had your DNA tested by 23andMe, AncestryDNA, MyHeritage or FamilyTreeDNA, you can
download a "raw data" file with hundreds of thousands of your genotypes. Gene Browser reads that
file and cross-references it with freely available genetic knowledge, so you can browse what is
known about your own variants without paying for another analysis service.

> **Not medical advice.** Gene Browser is for curiosity and education. It is not a diagnostic
> tool and makes no medical claims. Consumer genotyping chips make errors, especially for rare
> variants. If something you find concerns you, take it to a doctor or genetic counsellor and ask
> about clinical-grade confirmation testing. See [DISCLAIMER.md](DISCLAIMER.md).

## Why

Your DNA is part of your life and experience. People who paid to be genotyped, and have their raw
data in hand, should be able to explore it as far as current public science allows, with honest
labels about how strong that science is.

## What it does

- **Interactive local app** (`genebrowser serve`): a dashboard with charts, a clickable
  **genome map** you can zoom chromosome by chromosome, searchable **trait** and **gene** lists,
  an **SNP lookup**, and explorers for ClinVar, GWAS associations and polygenic scores.
- **Add traits**: search the PGS Catalog for published polygenic scores (with the ancestry each was
  built from) and install them in one click; turn any GWAS association at your markers into a trait
  card; create your own single-SNP traits; import shared YAML trait packs. Added traits are stored
  in `~/.genebrowser/traits`, labelled as yours, and sortable alongside the built-in ones.
- **What it adds up to**: one page that reads your results together — findings grouped by the
  biological system they act on, the gene-environment pairs with real published evidence
  (sunlight, alcohol, dietary iron, fava beans and certain medicines, gluten, smoking), and what
  stands out across every page. It does not claim gene-gene interactions: those are rarely
  replicated in humans, and a correlation needs a population, not one genome.
- **Trait explorer**: every GWAS Catalog trait with at least 5 independent signals on your chip
  (about 1,500 traits on a typical AncestryDNA file), grouped into categories, with where you sit
  relative to an average person. Clearly labelled exploratory and calibrated across traits.
  Each trait shows **which populations the studies were done in**. You can score using only
  European, East Asian, African, South Asian, Latin American or Middle Eastern studies.
- **Drug genes**: star-allele calls (e.g. CYP2C19 \*1/\*2) and metabolizer phenotypes for 21 genes
  with CPIC prescribing guidelines, including G6PD, NAT2 acetylator status and the mitochondrial
  MT-RNR1 variants behind antibiotic-related hearing loss, made from CPIC's own allele definitions. Every call lists
  what your chip didn't test. For curiosity, never for prescribing.
- **55+ curated traits** with an **evidence grade (A–D)** on every result, covering metabolism
  (lactose, alcohol, caffeine, folate), drug response (CYP2C19, CYP2C9, VKORC1, SLCO1B1), health
  predispositions (Factor V Leiden, HFE, APOE*), physical traits, fitness, senses and the popular
  "personality genes" (honestly graded as speculative).
- **Visible traits**: the appearance-associated variants in your file and the published evidence
  behind each one — eye and hair colour, skin tone, sun response and freckling, hair form, hair
  loss and face shape. For every variant: which allele a study counted, what it was associated
  with, the effect size, the p-value and a link to the paper, plus your own genotype and how
  common that allele is across the 1000 Genomes reference populations. Twenty-four variants with a
  worked-out mechanism (SLC24A5, SLC45A2, HERC2, OCA2, TYR, IRF4, KITLG, EDAR and the nine MC1R
  positions) carry a written note on what the gene does. Nothing is combined into a prediction of
  what you look like: a single composite number would hide both its uncertainty and the
  overwhelmingly European cohorts it was fitted on, so the page shows the rows instead.
  The same page carries the **skin colour coefficients** from Walsh et al. 2017 (Human Genetics
  136:847, open access, CC BY), which selected 36 variants and published what each contributes to
  each of five skin colour categories. For every variant you get the allele the study counted, your
  genotype, how many copies you carry, how many an average person carries across the 26 1000
  Genomes reference populations, and the published coefficient and p-value per category. They are
  not added up, and that is a finding rather than a caution. The table reports five separate
  "category versus the rest" fits, included so a reader can see which variant matters where; the
  model the paper deploys is multinomial and these are not its coefficients, which is why no
  intercepts appear beside them. Summing them is not a rougher version of that model but a
  different and unsound calculation - do it and rs1426654, the strongest known skin pigmentation
  variant, pushes a genome toward the darkest category precisely because it carries none of the
  dark-associated allele. Twelve of the 180 coefficients are degenerate besides (11.8 to 23.2 at
  p > 0.99, the runaway fit of an allele absent from a category in training) and are marked rather
  than shown as findings. `scripts/build_skin_model.py` transcribes the table and resolves every
  allele against the alleles actually segregating in 1000 Genomes, failing the build rather than
  shipping a strand flip; it corrects fifteen, and all 36 then agree with the counting in the
  authors' own converter for consumer array files.
- **Compare a relative**: load a second person's file to see whether you share DNA, how much,
  and which relationship fits. Kinship uses the KING-robust estimator, which needs no phasing
  and no allele frequencies; shared stretches are found from runs without opposite homozygotes,
  and stretches shared on both copies separate full siblings from a parent and child. The second
  file is read in memory and discarded — never saved, never uploaded.
- **Runs of homozygosity**: long stretches where both your copies are identical, drawn on every
  chromosome and grouped by length, with a plain explanation of what short and long runs mean.
  The page asks before showing results, since long runs can reveal that a person's parents are related.
- **Glossary on hover**: around 180 terms — heterozygous, star allele, intermediate metaboliser,
  clopidogrel, haemochromatosis, Duffy, founder effect, Yamnaya, Wielbark — each with two or
  three sentences and a link, attached to the word wherever it appears, so looking something up
  never means leaving the page. Drug names, conditions, blood groups, the words for how a variant
  changes a gene, and the vocabulary of population genetics are all covered. Ancient sample
  labels such as `Hungary_MN_AVK` are decoded the same way, into where the people were found,
  when they lived and which archaeological culture they are assigned to. The text ships with the
  app; links are only followed if you click one. The whole list is on its own page.
- **File quality**: six checks on the file itself before you read anything it says — coverage and
  blank markers, call rate and heterozygosity chromosome by chromosome, long runs of consecutive
  no-calls, the X/Y pattern, agreement of positions and alleles with an independent reference panel
  (which catches a wrong genome build or a flipped strand), and your heterozygosity next to what
  each reference region implies, since a value above all of them is the signature of two people's
  DNA in one sample. Copy number needs probe intensities, which consumer files omit, so extra or
  missing chromosomes can be hinted at here but never established.
- **Carrier status & risk**: every pathogenic ClinVar match is interpreted through the condition's
  mode of inheritance (Human Phenotype Ontology): carrier, two copies, two variants in one gene,
  dominant, single-X, mitochondrial, with call checks and a plain explanation. Risk variants show
  relative odds for 0 / 1 / 2 copies from the median of published odds ratios.
- **Blood types**: ABO group, plus Kell, Duffy, Colton, Rh E/e, secretor status and partial
  Lewis, from markers verified against Ensembl, dbSNP, ClinVar and UniProt. Rh D is deliberately
  **not** predicted: in most Rh-negative Europeans the whole RHD gene is deleted, and a chip
  cannot see an absence. Never a substitute for laboratory typing.
- **ClinVar**: variants in your file that NCBI's ClinVar lists as pathogenic, risk factors or
  drug-response markers, with review-star ratings and a prominent false-positive warning.
- **GWAS Catalog**: thousands of genome-wide significant trait associations (chronotype,
  self-reported tiredness, neuroticism, coffee intake, height, ...), searchable.
- **Polygenic scores** from the PGS Catalog, with coverage and an approximate percentile.
- **Human story**: your maternal and paternal lines as dated paths from mitochondrial "Eve" and
  Y-chromosomal "Adam" to your branches (YFull branch ages, literature ranges for undated deep
  nodes, honestly marked); when your lines last met every other major branch of humanity; natural
  selection stories (lactase, EDAR, Duffy, sickle cell, APOL1, ...) checked against population
  data; and a cited deep-history timeline. On the map, a **time slider** grows your lineages, shows
  migrations and farming origins, and brings back the Ice Age ice sheets.
  **Archaic ancestry**: how many Neanderthal- and Denisovan-matching alleles you carry at tag
  SNPs in introgressed segments, as a percentile against each continental group, and which of
  them appear in GWAS. **Recent selection** (optional): the strongest signals of the last
  ~2,000–3,000 years (Singleton Density Scores) and your copies of each rising allele.
- **Regional origins**: your DNA modelled against 18 world regions built from present-day
  reference people, including Central and Eastern Europe, Scandinavia, the Levant, North Africa,
  the Caucasus, Central Asia and Oceania, which the 1000 Genomes reference set lacks. Each region
  carries a 90% range, and held-out reference people are used to measure how often the estimate
  lands in the right region (currently 78%).
- **Chromosome painting**: each stretch of each chromosome labelled with the part of the world
  it most resembles, with a confidence bar and unlabelled windows left grey. Deliberately coarse:
  consumer files are unphased, so painting runs at continental scale (85% of labelled windows land
  in the right one for held-out reference people).
- **Ancient relatives**: ancient individuals whose maternal or paternal line meets yours,
  with the branch you share, where they lived and when. Searches 14,710 published haplogroups,
  and maps where they were found — one circle per site, coloured by age, filterable by period
  and down to the closest branch you share, which is where a worldwide scatter collapses into
  one region. Every archaeological group named is a page of its own: who has been sequenced,
  over what span of years, a close-up map of the sites, the maternal and paternal lines that
  ran through them, which of them your own two lines meet, and the groups found next door.
- **Ancient peoples**: the whole set as a catalogue — 3,056 archaeological groups and 14,710
  people on a world map, searchable by people, place or period, and filterable down to the
  ones the glossary can explain. Group names are in the main search box too, so typing
  "Yamnaya" or "Avar" goes straight there.
- **Ancient ancestry**: how much of your DNA traces to each of the three ancient peoples who
  formed Europe — Mesolithic hunter-gatherers, Anatolian early farmers and Bronze Age steppe
  herders — plus two ancient outgroups. Checked against present-day groups whose published
  answers are known, and that table is shown alongside your result.
- **Genetic origins & world map**: a continental origins estimate and closest reference populations
  (supervised admixture against the 26 1000 Genomes populations, with bootstrap ranges and
  clearly stated gaps in the reference set); an interactive world map showing your reference
  populations, your maternal and paternal lines out of Africa, any curated variant's frequency
  around the world, and where GWAS participants were recruited; plus links to population-genetics
  and community resources (African-ancestry, Indigenous, Jewish, Asian and general).
- **X, Y & mtDNA**: chromosomal sex from X/Y calls, your direct **maternal line** (mtDNA
  haplogroup, PhyloTree 17) and **paternal line** (Y haplogroup, ISOGG tree), with ambiguity
  reported honestly; X-linked traits (G6PD deficiency) read correctly for people with one X;
  mitochondrial findings (MT-RNR1 aminoglycoside hearing-loss variants).
- **Proxy SNPs**: when your chip lacks a curated marker, Gene Browser can infer it from a
  neighbouring SNP that is inherited with it. Proxies, allele pairings and r² per ancestry are
  computed from phased 1000 Genomes haplotypes (`scripts/build_proxies.py`), never hand-typed,
  and every inferred result says so.
- **False-positive call checks**: each ClinVar match (and curated result, where frequency data
  exists) is compared with its population frequency. Homozygous calls for rare variants and
  calls for ultra-rare variants are flagged as *possible* or *probable* chip errors, since
  re-testing studies found most such consumer-chip calls were wrong.
- **Static HTML report** (`genebrowser analyze`): a single offline file you can keep.

\* Sensitive results such as APOE are **hidden unless you explicitly ask** for them.

## Privacy

- Your genome is processed **in memory on your machine**. It is never uploaded anywhere.
- The web app listens only on `127.0.0.1` and rejects requests addressed to any other host name.
- The only network traffic is downloading **public** reference databases when you ask for them.
- The report and app load no external scripts, fonts or trackers.

## Download and run

The simplest way: get the file for your system from the
[latest release](https://github.com/nemonesciat/gene-browser/releases/latest) and open it.
No Python, no terminal, no installer — one file that opens the app in your browser, with a
**Quit** button in the app itself. Your DNA file never leaves the computer, and the public
databases are downloaded from inside the app when you ask for them.

It is not code-signed, so Windows SmartScreen will say the publisher is unknown (*More info*
→ *Run anyway*) and macOS will need
`chmod +x gene-browser-macos && xattr -d com.apple.quarantine gene-browser-macos`. Building
it yourself is the alternative: `pip install -e ".[package]"` then `python scripts/build_exe.py`.

You can also drop a DNA file onto the program's icon to open it straight away, or pass any
ordinary command: `gene-browser analyze my-dna.zip`.

## From source

Requires Python 3.10+.

```bash
git clone https://github.com/nemonesciat/gene-browser
cd gene-browser
python -m venv .venv
# Windows: .venv\Scripts\activate    macOS/Linux: source .venv/bin/activate
pip install -e .

genebrowser serve                     # opens the app in your browser; drop your file in
genebrowser serve path/to/genome.txt  # or load a file straight away
genebrowser serve --demo              # try it with synthetic (made-up) data
```

On Windows you can skip the terminal entirely: double-click **start-gene-browser.cmd**, which
sets up the environment on first run, then starts the app and opens your browser.

The public databases (a one-off, a few hundred MB, stored in `~/.genebrowser`) are installed
**from inside the app**: *About & data* lists each one with what it adds, how big it is and the
terms it is published under, and every page that needs one offers to install it. One downloads at
a time, with progress, and your results are worked out again as soon as it lands. The same thing
from a terminal:

```bash
genebrowser db fetch clinvar          # NCBI ClinVar (public domain)
genebrowser db fetch gwas             # NHGRI-EBI GWAS Catalog (+ trait categories)
genebrowser db fetch lineage          # mtDNA + Y haplogroup trees (~3 MB)
genebrowser db fetch inheritance      # disease inheritance modes (HPO, ~40 MB)
genebrowser db fetch descriptions     # plain-language trait definitions (EFO, ~90 MB download)
genebrowser db fetch pharmacogenes    # CPIC star-allele definitions for the Drug genes page
genebrowser db pgs PGS000001          # any polygenic score by PGS Catalog ID
genebrowser db status
```

Other commands:

```bash
genebrowser analyze genome.txt -o report.html [--json results.json] [--include-sensitive]
genebrowser info genome.txt           # format, build, call rate, inferred chromosomal sex
genebrowser traits                    # list curated traits with evidence tiers
```

If a download URL has moved, fetch the file manually and use
`genebrowser db import clinvar|gwas|pgs <file>`.

Recent-selection scores have to be downloaded by hand (Dryad blocks scripts): get the SDS file
from [Field et al. 2016 on Dryad](https://doi.org/10.5061/dryad.kd58f) (CC0), then run
`genebrowser db import selection <file>`.

## Supported files

| Vendor | File | Notes |
|---|---|---|
| 23andMe | `genome_*.txt` or the `.zip` | v3, v4, v5 chips |
| AncestryDNA | `AncestryDNA.txt` or the `.zip` | |
| MyHeritage / FamilyTreeDNA | `.csv` | `RSID,CHROMOSOME,POSITION,RESULT` |

`.gz` and `.zip` are handled automatically.

## Evidence tiers

| Tier | Meaning |
|---|---|
| **A** Well established | Replicated many times, large effect, used clinically or in textbooks |
| **B** Moderate | Replicated in large studies; small effect per variant |
| **C** Preliminary | A few studies, mixed replication |
| **D** Speculative / for fun | Popular claims that mostly failed to replicate |

## Data sources and licenses

Gene Browser's code is MIT licensed. Downloaded databases keep their own terms:

| Source | Terms |
|---|---|
| [ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/) (NCBI) | Public domain |
| [GWAS Catalog](https://www.ebi.ac.uk/gwas/) (NHGRI-EBI) | EMBL-EBI terms of use; please cite |
| [PGS Catalog](https://www.pgscatalog.org/) | Cite the score's publication and the catalog |
| [PhyloTree 17](https://www.phylotree.org/) via [genepi/phylotree-rcrs-17](https://github.com/genepi/phylotree-rcrs-17) | MIT; cite van Oven & Kayser 2009 |
| [Natural Earth](https://www.naturalearthdata.com/) country outlines (map) | Public domain |
| [Experimental Factor Ontology](https://www.ebi.ac.uk/efo/) trait definitions | Apache 2.0 |
| [Human Phenotype Ontology](https://hpo.jax.org/) annotations (inheritance) | Free with attribution |
| [YFull](https://www.yfull.com/) YTree / MTree branch ages | CC BY 4.0 |
| ISOGG 2016 Y tree via [23andMe/yhaplo](https://github.com/23andMe/yhaplo) | Yhaplo software developed by 23andMe, Inc.; see its licence |
| [CPIC](https://cpicpgx.org/) allele definitions and diplotype phenotypes | Downloaded on demand, not bundled; see CPIC's terms |
| [Allen Ancient DNA Resource](https://doi.org/10.7910/DVN/FFIDCW) v66, present-day Human Origins samples (regional origins) | CC0; cite Mallick et al. 2024, Sci Data |
| Sprime introgressed segments, [Browning et al. 2018](https://doi.org/10.17632/y7hyt83vxr.1) (archaic panel) | CC BY 4.0 |
| Singleton Density Scores, [Field et al. 2016](https://doi.org/10.5061/dryad.kd58f) (optional) | CC0 |
| [1000 Genomes](https://www.internationalgenome.org/) phased haplotypes via [Ensembl](https://rest.ensembl.org/) (proxy SNPs) | Open data |

Not included on purpose: SNPedia (non-commercial licence) and PharmGKB (requires accepting a
licence). Importers for them may come later as opt-in plugins.

## Roadmap

- VCF input (whole-genome / exome files)
- Imputation guide for better polygenic-score coverage
- Opt-in importers for PharmGKB clinical annotations
- HIrisPlex-S eye, hair and skin colour prediction, once the published model parameters can be
  verified from an open source
- More curated traits (contributions welcome, see [CONTRIBUTING.md](CONTRIBUTING.md))

## Contributing

Adding a trait is a YAML edit. See [CONTRIBUTING.md](CONTRIBUTING.md) for the schema, the
evidence standards, and the strand-orientation rules. **Never commit real genetic data.**
