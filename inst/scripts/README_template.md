<div align="center">

# WithinHostExperiment

*Bioconductor Infrastructure for Within-Host Pathogen Variant QC,
Diversity, and Transmission Bottleneck Workflows*

[![Bioconductor release](https://img.shields.io/badge/Bioconductor-release-blue.svg)](https://bioconductor.org/packages/release/bioc/html/WithinHostExperiment.html)
[![Platforms](https://bioconductor.org/shields/availability/release/WithinHostExperiment.svg)](https://bioconductor.org/packages/WithinHostExperiment/)
[![Bioconductor devel build](https://bioconductor.org/shields/build/devel/bioc/WithinHostExperiment.svg)](https://bioconductor.org/checkResults/devel/bioc-LATEST/WithinHostExperiment/)
[![DOI](https://img.shields.io/badge/DOI-10.18129%2FB9.bioc.WithinHostExperiment-blue.svg)](https://doi.org/10.18129/B9.bioc.WithinHostExperiment)
[![License: Artistic-2.0](https://img.shields.io/badge/License-Artistic--2.0-blue.svg)](https://opensource.org/licenses/Artistic-2.0)

</div>

---

## Why does this package exist?

Researchers studying within-host pathogen evolution run into four
practical problems:

1. **Unreplicated iSNV calls include noise** -- in the duplicate
   sequencing of Bendall *et al.* (2023), {{fig1::a::discordant calls::%d}} of
   {{data::::iSNV calls::%d}} calls ({{fig1::a::percentage of calls discordant::%.0f}}%) differ by more
   than 2 percentage points between replicates (Figure 1).
2. **Fragmented tooling** -- importing from iVar, annotating genes,
   filtering, computing diversity and exporting for bottleneck
   estimation are often handled by separate scripts (Figure 3).
3. **Longitudinal data need their own checks** -- following variant
   frequencies across sampling days needs tracking and consistency flags
   that a single-sample workflow has no use for (Figure 4).
4. **Hard filtering loses provenance** -- deleting variants that fail
   a threshold prevents re-analysis under other criteria. Flagging
   instead keeps every call, while downstream summaries use only those
   that pass (Figures 1c, 6).

`WithinHostExperiment` brings these steps into one
`RangedSummarizedExperiment`-based container, from import through
replicate-aware QC, diversity and longitudinal summaries to export for
bottleneck estimation.

---

## Data sources

All figures use real, publicly available data:

| Source | Data | Role |
|---------|-----------|------|
| **Bendall *et al.* (2023)** *Nat. Commun.* 14:272 | {{data::::iSNV calls::%d}} iSNVs, {{data::::samples::%d}} samples, duplicate sequencing, {{data::::transmission pairs in metadata::%d}} donor-recipient pairs (a pair of people is listed once for each direction where the study's table gives both) | QC, diversity, transmission, population genetics (Figs 1--3, 5--6) |
| **Farjo *et al.* (2024)** *J. Virol.* 98:e01618-23 | Participant 432870: {{fig4::::saliva samples in the source data::%d}} daily saliva samples; the {{fig4::::samples analysed (mean coverage >= 1000x)::%d}} that the study analysed (mean coverage of at least 1,000x; days {{fig4::::days of infection analysed::%s}}) are used | Longitudinal within-host evolution (Fig 4) |
| **NCBI RefSeq** NC_045512.2 | SARS-CoV-2 gene annotation (GFF3) and reference sequence (FASTA) | `annotateGenes()` (Fig 3b); `annotateCodonChange()`, through `VariantAnnotation::predictCoding()`, and the site counts of `pNpSWithinHost()` (Fig 5b) |

Four files from the Bendall *et al.* call table ship inside the package,
in `inst/extdata`: both technical replicates of the donor and of the
recipient of household HH6, four of the study's 159 calls, which the
vignette and the tests use as real data. The study's repository states no
licence, so they are reproduced as a short excerpt attributed to the
paper and to the repository, and anyone wanting the data for their own
work should take them from the source. The Farjo *et al.* files used for
Figure 4 are kept only in the repository, not in the package, and come
from a repository released under the MIT licence, whose notice is kept
with them in `inst/scripts/real_data/LICENSE-BrookeLab.txt`. For the
two NCBI RefSeq files, NCBI states that it places no restrictions on the
use or distribution of the data in its molecular databases
(<https://www.ncbi.nlm.nih.gov/home/about/policies/>, accessed
28 November 2026). `inst/scripts/README.md` gives the provenance of
every shipped file.

All figures were made with {{session::::R version::%s}} by
`inst/scripts/generate_readme_figures.R`, which also writes every number
quoted below to `inst/scripts/readme_values/readme_figure_values.csv`;
the captions are filled from
that file by `inst/scripts/fill_readme.R`, which refuses to write a caption
for a figure that run did not produce. No data were simulated. Frequencies
are those of replicate 1 throughout, except in Figure 2, which bins the mean
of the two replicates.

---

## Problem 1: Unreplicated calls include noise

<div align="center">
<img src="man/figures/fig1_replicate_qc.png" width="720" alt="Replicate-aware QC impact"/>
</div>

> **Figure 1 | Replicate-aware QC and post-hoc threshold exploration.**
> **(a)** Replicate frequencies for {{data::::iSNV calls::%d}} iSNV calls:
> concordant (|frequency difference| <= 2 percentage points,
> *n* = {{fig1::a::concordant calls (|freq diff| <= 0.02)::%d}}) and discordant
> (*n* = {{fig1::a::discordant calls::%d}}); R^2 = {{fig1::a::replicate R2::%.3f}}. That figure is carried by the
> spread across the whole range: among the calls below 10% mean frequency,
> where QC does its work, R^2 is {{fig1::a::replicate R2 below 10% mean frequency::%.3f}}. Across all calls, the median difference
> between replicates is {{fig1::a::median absolute replicate difference (percentage points)::%.1f}} percentage points.
> **(b)** Per-sample nucleotide diversity before (naive) and after
> replicate QC; black diamonds mark the medians
> ({{fig1::b::median pi naive (x1e-4)::%.3f}} and {{fig1::b::median pi QC (x1e-4)::%.3f}} x 10^-4). QC only removes
> calls, so pi cannot rise. It left pi untouched in most samples and lowered it
> in {{fig1::b::samples in which QC lowered pi::%d}} of {{fig1::b::samples::%d}}, by a median of {{fig1::b::median fall in pi among the samples QC lowered (%)::%.0f}}% among those;
> in {{fig1::b::samples in which QC removed every call::%d}} samples no call survived and pi fell to zero.
> **(c)** Median pi as the concordance threshold varies from 0 to 20
> percentage points of replicate difference, recomputed from the replicate
> frequencies of the call table without re-importing or re-filtering
> anything; the dashed lines mark 2 and 5 percentage points.

<div align="center">
<img src="man/figures/fig2_frequency_spectrum.png" width="480" alt="iSNV frequency spectrum"/>
</div>

> **Figure 2 | Where discordant calls fall.**
> Mean replicate frequencies of the {{data::::iSNV calls::%d}} calls, which fall at
> {{fig2::::distinct variants::%d}} distinct variants (position and substitution).
> Discordance is not confined to the low-frequency band where sequencing and
> amplification errors are hardest to tell apart from genuine minority
> variants: {{fig2::::discordant calls below 10% mean frequency::%d}} of the {{fig1::a::discordant calls::%d}} discordant calls sit below 10%
> ({{fig2::::percentage of discordant calls below 10%::%.0f}}%), against {{fig2::::concordant calls below 10% mean frequency::%d}} of the {{fig1::a::concordant calls (|freq diff| <= 0.02)::%d}} concordant ones
> ({{fig2::::percentage of concordant calls below 10%::%.0f}}%), so replicates disagree more often at intermediate
> frequencies than at the bottom of the range. Part of that is the rule
> itself: a fixed tolerance in percentage points removes more calls where
> the sampling spread of the difference is wider, as Figure 6b sets out.

---

## Problem 2: One package from import to export

<div align="center">
<img src="man/figures/fig3_qc_overview.png" width="700" alt="From data to annotated transmission pairs"/>
</div>

> **Figure 3 | From raw data to annotated transmission pairs.**
> **(a)** Mean read depth, averaged over the two replicates, for all
> {{fig3::a::samples with depth::%d}} sequenced samples (median {{fig3::a::median mean read depth::comma}}x); the {{data::::samples::%d}} samples that carry at
> least one iSNV call, and that every other panel uses, are a subset of them.
> **(b)** Concordant iSNV calls by gene, annotated with
> `annotateGenes()` from the gene records of the NCBI GFF3, read with
> `rtracklayer::import()`.
> **(c)** Pair {{fig3::c::example pair::%s}}, the pair with the most concordant donor iSNVs
> among those whose recipient carries calls of its own:
> {{fig3::c::donor iSNVs not detected in the recipient::%d}} of {{fig3::c::donor iSNVs in the example pair::%d}} donor iSNVs have no call in the recipient,
> which carries {{fig3::c::iSNV calls in the recipient of the example pair::%d}} of its own.
> **(d)** Of the {{fig3::d::pairs with at least one concordant donor iSNV::%d}} pairs whose donor carried at least one
> concordant iSNV ({{data::::transmission pairs in metadata::%d}} donor-recipient pairs in the metadata, counting
> each direction that the study's table lists),
> {{fig3::d::pairs sharing no donor iSNV::%d}} ({{fig3::d::percentage sharing none::%.0f}}%) share none with the recipient.
> Two limits matter for reading this panel. Recipient calls are limited to
> frequencies of 2--98%, so a donor variant that became fixed in the recipient
> also counts as not shared; and in {{fig3::d::pairs whose recipient has no iSNV call at all::%d}} of these pairs the recipient
> carries no iSNV call at all, so absence of data is recorded here as absence
> of sharing. The panel describes detection and is not a bottleneck estimate
> (Bendall *et al.* 2023 report those).

---

## Problem 3: Longitudinal tracking needs infrastructure

<div align="center">
<img src="man/figures/fig4_diversity_landscape.png" width="700" alt="Longitudinal within-host dynamics"/>
</div>

> **Figure 4 | Within-host dynamics across sampling days.**
> Daily saliva samples from one SARS-CoV-2 participant (Farjo *et al.*
> 2024), limited to the {{fig4::::samples analysed (mean coverage >= 1000x)::%d}} samples the study analysed (days
> {{fig4::::days of infection analysed::%s}}); a call needs at least 1,000 reads and a frequency
> between 3% and 97%. The iVar tables also list insertions and deletions;
> {{fig4::::indel rows dropped before QC::%d}} such rows are dropped and the {{fig4::::substitution rows kept::comma}} substitution rows kept, so every
> count below is of iSNVs.
> **(a)** Richness (bars) and pi (line): QC-passed iSNVs peak at
> {{fig4::a::peak QC-passed iSNVs::%d}} on day {{fig4::a::day of peak iSNV count::%d}}, and pi peaks on day
> {{fig4::a::day of maximum pi::%d}}.
> **(b)** Frequency trajectories of the {{fig4::b::variants with trajectories shown::%d}} variants with the
> widest frequency range, tracked with `trackFrequency()`; the dotted
> line marks the 3% threshold.
> **(c)** Folded spectra from `buildSFS()` on the first, peak and last
> sampled days, which here are days {{fig4::c::days shown::%s}}; two of them coincide when the
> peak falls on the first or last day sampled.
> **(d)** `flagTemporalInconsistency()`: {{fig4::d::transient sites (1 timepoint)::%d}} of {{fig4::d::variant sites classified::%d}} variant
> sites ({{fig4::d::percentage transient::%.0f}}%) are detected on a single day. A site can also be
> missed on a day when its depth is below 1,000 reads, or when its frequency
> leaves the 3--97% window, so a variant that goes to fixation is counted the
> same way; transient sites are flagged for review rather than treated as
> errors.

---

## Evolutionary summaries from the same flagged data

<div align="center">
<img src="man/figures/fig5_evolutionary_analysis.png" width="700" alt="Population-genetic summaries"/>
</div>

> **Figure 5 | Population-genetic summaries of the flagged data.**
> **(a)** Tajima's D for the {{fig5::a::samples with at least three concordant calls::%d}} samples carrying at least three
> concordant iSNVs, using read depth capped at 100 as the sample size:
> median {{fig5::a::median Tajima D (QC, n capped at 100)::%.2f}}, {{fig5::a::percentage of samples with D < 0::%.0f}}% below zero. They are the minority:
> of the {{fig5::a::samples with >= 1 concordant iSNV::%d}} samples with any concordant call, {{fig5::a::samples resting on a single concordant call::%d}} carry one
> ({{fig5::a::percentage resting on a single concordant call::%.0f}}%) and {{fig5::a::samples with two concordant calls::%d}} carry two. Below three segregating sites D
> is a function of one or two frequencies rather than a description of a
> spectrum, so `tajimaD()` returns `NA` and those samples are absent from the
> panel. Calls
> below the 2% frequency threshold are absent, and negative D is expected both
> under purifying selection and after population growth, so these values
> describe the spectra rather than test either.
> **(b)** Within-host pN/pS, the ratio of nonsynonymous to synonymous
> iSNVs per site with sites counted by the method of Nei and Gojobori
> (1986), pooling concordant calls across samples
> ({{fig5::b::pooled nonsynonymous iSNVs::%d}} nonsynonymous, {{fig5::b::pooled synonymous iSNVs::%d}} synonymous; pooled ratio {{fig5::b::pooled pN/pS::%.2f}}).
> A further {{fig5::b::concordant iSNVs outside CDS or unannotated::%d}} concordant calls lie outside the annotated
> coding sequences, or carry no codon annotation, and enter neither count.
> These are counts of polymorphism within hosts rather than of substitutions
> between them, so the ratio is a pN/pS, computed by `pNpSWithinHost()` with
> no multiple-hit correction.
> The panel shows the {{fig5::b::genes shown::%d}} genes with at least two counted calls and a
> defined ratio, leaving out {{fig5::b::genes omitted (one call or no synonymous call)::%d}}; those ratios rest on a handful of calls and
> are given with their counts. None of them is evidence of selection on any
> gene.
> **(c)** Per-sample pi ranked by the naive estimate; segments show the
> reduction from QC.
> **(d)** Naive, QC and bias-corrected spectra as `WithinHostSFS`
> objects from `buildSFS()` and `correctSFSBias()` (binomial correction).
> The correction reweights bins by the chance of observing a variant at that
> frequency given the depth; at this depth every bin is far above the
> detection limit, so it changes {{fig5::d::bins the bias correction changed::%d}} bins and the corrected series lies
> under the QC one.

---

## Problem 4: QC should remove noise, not signal

<div align="center">
<img src="man/figures/fig6_consensus_validation.png" width="700" alt="What replicate QC changes"/>
</div>

> **Figure 6 | What replicate QC changes.**
> **(a)** Tajima's D before and after QC in the {{fig6::a::samples with finite D before and after QC::%d}} samples carrying at
> least three calls both before and after: median {{fig6::a::median Tajima D naive::%.2f}} before QC and
> {{fig6::a::median Tajima D QC::%.2f}} after. QC removed no call from most of them, so it changed D in
> {{fig6::a::samples whose D changed under QC::%d}}, where the median change is {{fig6::a::median change in D among samples QC altered::%.2f}}; so few values admit no
> distribution-free 95% interval, which needs at least six. Over all
> {{fig6::a::samples with finite D before and after QC::%d}} the median change is {{fig6::a::median paired change in D (QC minus naive)::%.2f}}, with a 95% interval of
> {{fig6::a::95% CI lower (order statistics)::%.2f}} to {{fig6::a::95% CI upper (order statistics)::%.2f}} from binomial order statistics: the
> unchanged samples outnumber the rest, so the interval sits against zero and
> carries little information about the size of the change. A further
> {{fig6::a::samples excluded because QC left fewer than three calls::%d}} samples leave the comparison because QC left them fewer
> than three calls, so they have no D after QC.
> **(b)** Frequency spectra of the calls QC kept and the calls it removed
> ({{fig6::b::calls kept by QC in the spectrum::%d}} and {{fig6::b::calls removed by QC in the spectrum::%d}} of them fall inside the binned
> frequency range), compared with `compareSFS()`:
> chi-squared = {{fig6::b::compareSFS chi-squared (kept vs removed)::%.1f}}, df = {{fig6::b::compareSFS df::%d}}, asymptotic *p* {{fig6::b::compareSFS asymptotic p::p}} and
> Monte Carlo *p* from 10^5 tables {{fig6::b::Monte Carlo p (1e5 tables)::p}}; the smallest expected count is
> {{fig6::b::smallest expected count::%.1f}}. Two things keep this descriptive: calls pooled across samples
> are not independent draws, and the concordance rule is a fixed 2-percentage-point
> tolerance on a difference whose sampling spread grows with frequency, so the
> two groups would differ in shape to some degree even if every call were
> genuine.

---

## Installation

```r
# From Bioconductor:
if (!require("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install("WithinHostExperiment")

# Development version from GitHub. Not recommended: it is not the version
# Bioconductor builds and checks, and it can change between commits.
BiocManager::install("CuiweiG/WithinHostExperiment")
```

## Quick start

```r
library(WithinHostExperiment)

# 1. Import donor and recipient VCFs, with the reference they were called
#    against so that the genome length is recorded on the object
vcf_d <- system.file("extdata", "test_donor.vcf",
    package = "WithinHostExperiment")
vcf_r <- system.file("extdata", "test_recipient.vcf",
    package = "WithinHostExperiment")
ref <- Biostrings::readDNAStringSet(system.file("extdata", "test_ref.fa",
    package = "WithinHostExperiment"))
whe <- readWithinHost(c(vcf_d, vcf_r), genome = ref,
    colData = S4Vectors::DataFrame(
        sample_id = c("donor", "recipient"),
        role      = c("donor", "recipient"),
        pair_id   = c("pair_1", "pair_1")),
    caller = "ivar")

# 2. QC -- flag, don't delete
whe <- flagISNV(whe, ISNVFilter(minDepth = 200L, minFreq = 0.03))

# 3. Diversity (finite-sample corrected pi, per site of the recorded genome)
div <- calcDiversity(passedISNV(whe))

# 4. Transmission bottleneck
nb <- quickBottleneck(whe, pairId = "pair_1")
```

---

## Key design principles

1. **Flag, don't delete.** QC marks variants in `qcPass` rather than
   removing rows, preserving all data for re-analysis under different
   thresholds.
2. **Replicate-aware.** Technical replicate concordance is part of
   the QC step rather than a separate script, judged by a fixed
   tolerance or against a beta-binomial sampling model.
3. **Interoperable, don't reinvent.** Donor and recipient frequencies
   of a pair are written out for bottleneck estimators, and calls
   convert to `VRanges` for Bioconductor workflows; ViralBottleneck
   (Zheng *et al.* 2025) remains the tool for bottleneck estimation.
4. **Bioconductor-native.** Built on `RangedSummarizedExperiment`;
   subsetting, combining, and accessors follow Bioconductor
   conventions.

## Replicate agreement against a sampling model

The figures above call two replicates concordant when their frequencies
differ by no more than two percentage points; the package's default is
five. Either is an empirical rule: how far two samples of one frequency
lie apart depends on their read depths and on the frequency, and a
library made from few template molecules adds a spread that no depth
removes. `ConcordanceRule(method = "betabinom")` tests each pair of
replicates against a beta-binomial sampling model and adjusts the
p-values across sites by the method of Benjamini and Hochberg (1995);
`calcReplicateConcordance()` returns the test as a table and
`estimateOverdispersion()` the overdispersion it uses.

```r
rep1 <- system.file("extdata", "test_donor_rep1.vcf",
    package = "WithinHostExperiment")
rep2 <- system.file("extdata", "test_donor_rep2.vcf",
    package = "WithinHostExperiment")
whe <- readWithinHost(c(rep1, rep2),
    colData = S4Vectors::DataFrame(
        sample_id = c("rep1", "rep2"),
        replicate_group = c("donor", "donor")),
    caller = "ivar")

# One row per site and pair of replicates, with a p-value
calcReplicateConcordance(whe, overdispersion = 0.002)

# The same test as a QC rule
rule <- ConcordanceRule(method = "betabinom", overdispersion = 0.002)
whe <- flagISNV(whe, ISNVFilter(replicateConc = rule))
```

The default rule is the fixed tolerance. The test also qualifies
Figure 1: part of the calls drawn there as discordant differ by no more
than sampling explains, and how large a part depends on the
overdispersion, which those calls alone do not determine; the benchmark
gives the range and no single figure. Its gains and limits, on simulated
pairs and on a dilution series with spiked-in variants of known
presence, are measured in
[`benchmark_results.md`](inst/scripts/concordance_benchmark/benchmark_results.md);
the scripts are `inst/scripts/benchmark_concordance.R` and
`inst/scripts/analyse_replicate_data.R`.

## What this package does not do

- **It does not call variants.** It reads the calls of a variant caller
  and decides which of them to trust.
- **It does not show that a call is genuine.** Replicate checks measure
  whether two libraries agree. An error both libraries make agrees with
  itself, and a call that one replicate reports just above the caller's
  limit agrees with a second replicate that missed it.
- **It does not reconstruct haplotypes**, separate a co-infection from
  within-host diversity, or fit drift-aware selection models.
- **Its bottleneck estimators are a convenience.** `quickBottleneck()`
  and `exactBottleneck()` are built on published methods, with the
  departures that their help pages state, so that a pair can be looked
  at without leaving the object. We have not compared them with reference
  implementations on the same data, and ViralBottleneck is the tool for
  bottleneck estimation. The pair
  frequencies that `asViralBottleneckInput()` writes are not the table
  of base counts that ViralBottleneck itself reads.
- **Its neutrality statistics are descriptive.** Tajima's D
  on one or two calls per sample is a weak summary, as the caption of
  Figure 5 sets out.

## Relationship to existing tools

Variant callers are upstream: iVar (Grubaugh *et al.* 2019), LoFreq
(Wilm *et al.* 2012) and Freebayes (Garrison and Marth 2012) each have
an error model for a single library, and this package reads what they
write. The table compares the package with the tools that work on calls
or do a neighbouring job. Cells are "yes", "no" or "partial"; the
reasons follow, and rest on the papers under Key references and on the
packages at the versions named.

| Tool | Calls variants from reads | Reads calls of several callers | Bioconductor container for calls | Keeps failing calls, flagged | Uses technical replicates | Replicate agreement by a sampling model | Within-host diversity statistics | Bottleneck estimation |
|---|---|---|---|---|---|---|---|---|
| deepSNV 1.60.0 (Bioconductor) | yes | no | no | no | partial | yes | no | no |
| VERSO 1.24.0 (Bioconductor) | no | no | no | no | no | no | partial | no |
| QSutils 1.32.0 (Bioconductor) | no | no | partial | no | no | no | yes | no |
| vivaldi 1.0.1 (CRAN) | no | yes | no | no | yes | no | yes | no |
| ViralBottleneck 0.1.0 (GitHub) | no | no | no | no | no | no | no | yes |
| WithinHostExperiment | no | yes | yes | yes | yes | yes | yes | partial |

- **deepSNV** (Gerstung *et al.* 2012) is a caller. It tests a sample
  against a control, position by position, with a binomial or
  beta-binomial model: the two-sample comparison that this package
  applies to two replicates. The statistic differs, a likelihood ratio
  there and the difference of the two frequencies here, and deepSNV's
  overdispersion rises with the frequency, where this package's is the
  same at every frequency. Given the same overdispersion, the two reach
  nearly the same decisions on the same pairs; deepSNV's own model fits
  the dilution markers less well and flags more of them
  ([`benchmark_results.md`](inst/scripts/concordance_benchmark/benchmark_results.md),
  section 9). deepSNV starts from alignments and tests every position;
  this package starts from calls already made and asks whether two
  replicates of a call agree, allowing for the caller's detection limit
  and for calls one replicate did not report. "Partial": its test can be
  run on two replicates, though it is meant for a control.
- **VERSO** (Ramazzotti *et al.* 2021) reconstructs a phylogeny of
  samples from consensus variants and, outside its Bioconductor package,
  clusters minority-variant frequency profiles. It takes calls as given
  and has no quality-control step. "Partial": it uses the profiles
  without computing diversity indices.
- **QSutils** computes diversity indices from amplicon haplotypes, whole
  reads held as sequences, where this package computes them from
  per-site calls: the same population at two resolutions, from different
  data. "Partial": Biostrings objects are Bioconductor containers, but of
  haplotypes, not calls.
- **vivaldi** reads VCFs into a data frame, keeps the variants present in
  both replicates, averages their frequencies and computes diversity
  statistics. Its replicate step is the intersection, and calls that
  fail a cut-off are removed.
- **ViralBottleneck** (Zheng *et al.* 2025) estimates transmission
  bottlenecks by six methods from base counts of donor and recipient. It
  is downstream: this package writes the pair's frequencies for a
  bottleneck estimator, though not ViralBottleneck's own input table.
  "Partial" for this package: two functions holding four estimators,
  offered alongside the dedicated tool.
- **CliqueSNV** (Knyazev *et al.* 2021) and **ShoRAH** (Zagordi *et al.*
  2011) phase haplotypes from reads, which per-site calls cannot
  express; this package has no importer for their output.

## Reproducibility

All README figures are generated from public data by one script, and the
captions are then filled from the values it records:

```r
# Clone the repository, then from the package root directory:
source("inst/scripts/generate_readme_figures.R")
source("inst/scripts/fill_readme.R")
```

`inst/scripts/reproduce_all.R` runs the whole chain from the raw data:
the Bendall *et al.* excerpts, the synthetic fixtures, the example
dataset, an install of the source, the test suite, the figures, this
README and the functional checks, each in its own R process, and reports
whether every derived file came out as committed.

```r
# From the package root of a clone:
system2(file.path(R.home("bin"), "Rscript"), "inst/scripts/reproduce_all.R")
```

The benchmark of the replicate rules has scripts of its own, which write
their tables and figures to `inst/scripts/concordance_benchmark/`, a
directory that is not in the installed package.

| Script | What it does |
|--------|--------------|
| `inst/scripts/benchmark_concordance.R` | Simulation: calibration over depth and frequency, discrimination, calls reported by one replicate, the estimate of the overdispersion and sensitivity to it |
| `inst/scripts/prepare_validation_data.R` | Fetches the dilution controls and two metadata tables at fixed commits and checks their checksums; needs network access |
| `inst/scripts/analyse_replicate_data.R` | The three replicate rules on the dilution controls and on the Bendall *et al.* calls |
| `inst/scripts/measure_scaling.R` | Times import and the replicate tests on simulated call sets of increasing size |
| `inst/scripts/check_against_rmutil.R` | Compares the test's beta-binomial probabilities and p-values with the CRAN package rmutil |
| `inst/scripts/check_against_deepsnv.R` | Compares the test with the two-sample test of deepSNV on the same pairs |
| `inst/scripts/plot_concordance_benchmark.R` | Draws the figures from the saved tables |
| `inst/scripts/write_benchmark_notes.R` | Fills `benchmark_results.md` in that directory from the saved tables |

Data files in `inst/scripts/real_data/` (GitHub only, not in installed package):

| File | Source | Description |
|------|--------|-------------|
| `all_variants_filtered.tsv` | Bendall *et al.* 2023 | {{data::::iSNV calls::%d}} iSNV calls, {{data::::samples::%d}} samples, both replicates |
| `AvgCoverage.all` | Bendall *et al.* 2023 | Per-replicate mean amplicon depth |
| `Transmission_pairs.csv` | Bendall *et al.* 2023 | Household transmission pair metadata |
| `farjo_longitudinal/` | Farjo *et al.* 2024 | Daily saliva iVar TSVs for participant 432870, with `samples_432870.csv` (dates, coverage and study inclusion, built by `inst/scripts/prepare_farjo_metadata.R` from github.com/BROOKELAB/SARS-CoV-2-within-host-evolution) |
| `sars2_NC045512.gff3` | NCBI RefSeq | SARS-CoV-2 gene annotation (NC_045512.2) |
| `sars2_NC045512.fasta` | NCBI RefSeq | Reference sequence (NC_045512.2), read with `Biostrings::readDNAStringSet()` and passed to `pNpSWithinHost()`, which takes each call's codons from `annotateCodonChange()`, for Figure 5b |
| `MHM*_rep*.tsv`, `all_variants_filtered_unmerged.tsv` | Bendall *et al.* 2023 | Per-sample iVar tables and the pre-merge call table, kept as provenance for the merged file above; the figure script reads neither |
| `farjo_longitudinal/user_432870.csv` | Farjo *et al.* 2024 | The study's own per-SNP summary for this participant, kept for comparison; not read by the figure script |
| `dilution_controls/` | Farjo *et al.* 2024 | Thirty iVar tables of the study's dilution controls, an Alpha sample spiked into another at 50, 10, 5, 2 and 1% at three template levels, each mixture sequenced twice, with `design.csv` saying which file is which; fetched at a fixed commit by `inst/scripts/prepare_validation_data.R` from the same repository (MIT licence) and read only by `inst/scripts/analyse_replicate_data.R` |
| `ct_values.csv`, `Nextclade_hhid.csv` | Bendall *et al.* 2023 | N gene cycle threshold and clade of each sample, fetched by the same script; neither took part in any quality-control step, and both are read only by `inst/scripts/analyse_replicate_data.R` |
| `validation_inputs_md5.csv` | this repository | Source address and checksum of each of the 32 files of the two rows above |
| `LICENSE-BrookeLab.txt` | Farjo *et al.* 2024 | The MIT licence of the repository from which `farjo_longitudinal/` and `dilution_controls/` are taken |

## Key references

- Bendall EE *et al.* (2023) Rapid transmission and tight bottlenecks
  constrain the evolution of highly transmissible SARS-CoV-2 variants.
  *Nat. Commun.* 14:272.
- Benjamini Y, Hochberg Y (1995) Controlling the false discovery rate: a
  practical and powerful approach to multiple testing. *J. R. Stat. Soc.
  B* 57:289-300.
- Farjo M *et al.* (2024) Within-host evolutionary dynamics and
  tissue compartmentalization during acute SARS-CoV-2 infection.
  *J. Virol.* 98:e01618-23.
- Fu YX (1997) Statistical tests of neutrality of mutations against
  population growth, hitchhiking and background selection. *Genetics*
  147:915-925.
- Garrison E, Marth G (2012) Haplotype-based variant detection from
  short-read sequencing. arXiv:1207.3907.
- Gerstung M *et al.* (2012) Reliable detection of subclonal
  single-nucleotide variants in tumour cell populations. *Nat. Commun.*
  3:811.
- Grubaugh ND *et al.* (2019) An amplicon-based sequencing framework for
  accurately measuring intrahost virus diversity using PrimalSeq and
  iVar. *Genome Biol.* 20:8.
- Knyazev S *et al.* (2021) Accurate assembly of minority viral
  haplotypes from next-generation sequencing through efficient noise
  reduction. *Nucleic Acids Res.* 49:e102.
- Mostefai F *et al.* (2024) Refining SARS-CoV-2 intra-host variation
  by leveraging large-scale sequencing data. *NAR Genom. Bioinform.*
  6:lqae145.
- Nei M, Gojobori T (1986) Simple methods for estimating the numbers
  of synonymous and nonsynonymous substitutions. *Mol. Biol. Evol.*
  3:418-426.
- Ramazzotti D *et al.* (2021) VERSO: a comprehensive framework for the
  inference of robust phylogenies and the quantification of intra-host
  genomic diversity of viral samples. *Patterns* 2:100212.
- Roder AE *et al.* (2023) Optimized quantification of intra-host
  viral diversity in SARS-CoV-2 and influenza virus sequence data.
  *mBio* 14:e01046-23.
- Sobel Leonard A *et al.* (2017) Transmission bottleneck size
  estimation from pathogen deep-sequencing data, with an application to
  human influenza A virus. *J. Virol.* 91:e00171-17.
- Tajima F (1989) Statistical method for testing the neutral mutation
  hypothesis by DNA polymorphism. *Genetics* 123:585-595.
- Wilm A *et al.* (2012) LoFreq: a sequence-quality aware,
  ultra-sensitive variant caller for uncovering cell-population
  heterogeneity from high-throughput sequencing datasets. *Nucleic Acids
  Res.* 40:11189-11201.
- Zagordi O *et al.* (2011) ShoRAH: estimating the genetic diversity of
  a mixed sample from next-generation sequencing data. *BMC
  Bioinformatics* 12:119.
- Zheng B, Johnson PCD, Hughes J (2025) ViralBottleneck: an R package for
  estimating viral transmission bottlenecks from deep sequencing data
  using multiple methods. *Virus Evol.* 11:veaf071.

## Documentation

- [Vignette: Introduction to WithinHostExperiment](vignettes/WithinHostExperiment.Rmd)
- [GitHub repository](https://github.com/CuiweiG/WithinHostExperiment)

Continuous integration runs from `.github/workflows/`, and
`.github/CONTRIBUTING.md` says which branch a change goes to.
