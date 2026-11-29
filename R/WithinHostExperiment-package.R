#' WithinHostExperiment: Within-Host Pathogen Variant QC, Diversity,
#' and Bottleneck
#'
#' Provides a
#' \code{\link[SummarizedExperiment]{RangedSummarizedExperiment-class}}-based
#' container and workflow functions for analysing intra-host single
#' nucleotide variants (iSNV) from pathogen deep sequencing data.
#'
#' The package sits between upstream variant callers (iVar, LoFreq,
#' Freebayes) and downstream transmission bottleneck workflows. Its
#' quality control is replicate-aware, marks variants without removing
#' them and logs every step, so that an analysis can be repeated under
#' other thresholds. The agreement of technical replicates can be
#' judged by a fixed tolerance or against a sampling model that allows
#' for read depth, overdispersion between libraries and the caller's
#' detection limit. Export functions write the frequencies of a
#' transmission pair for bottleneck estimation, and coercions give
#' \code{VRanges} and data frames for other packages.
#'
#' @section Key function groups:
#' \describe{
#'   \item{Import}{
#'     \code{\link{readWithinHost}} (from VCF),
#'     \code{\link{readWithinHostTable}} (from TSV/CSV)
#'   }
#'   \item{Quality control}{
#'     \code{\link{ISNVFilter}} (configure thresholds),
#'     \code{\link{flagISNV}} (apply standard QC),
#'     \code{\link{flagReplicateDiscordance}} (replicate-aware QC),
#'     \code{\link{ConcordanceRule}} (how replicates must agree: a fixed
#'     tolerance, or a test against a sampling model),
#'     \code{\link{calcReplicateConcordance}} (that test, as a table),
#'     \code{\link{estimateOverdispersion}} (the overdispersion the test
#'     uses),
#'     \code{\link{flagPrimerSites}} (amplicon primer masking),
#'     \code{\link{qcSummary}} (QC report),
#'     \code{\link{passedISNV}} (extract clean subset)
#'   }
#'   \item{Diversity}{
#'     \code{\link{calcDiversity}},
#'     \code{\link{shannonISNV}},
#'     \code{\link{piISNV}},
#'     \code{\link{wattersonISNV}},
#'     \code{\link{compareDiversity}}
#'   }
#'   \item{Transmission analysis}{
#'     \code{\link{transmissionPairs}},
#'     \code{\link{exportPairFrequencies}},
#'     \code{\link{asViralBottleneckInput}},
#'     \code{\link{calcSharedVariants}},
#'     \code{\link{quickBottleneck}}
#'   }
#'   \item{Neutrality tests}{
#'     \code{\link{tajimaD}},
#'     \code{\link{fusFs}},
#'     \code{\link{calcNeutralityTests}},
#'     \code{\link{simpsonISNV}},
#'     \code{\link{chao1ISNV}}
#'   }
#'   \item{Annotation}{
#'     \code{\link{annotateGenes}} (labels each site with the genes
#'     it overlaps, taking gene ranges as a \code{GRanges} or
#'     \code{TxDb}),
#'     \code{\link{annotateCodonChange}} (the codon and amino acid
#'     consequence of each SNV, from
#'     \code{VariantAnnotation::predictCoding()}, taking CDS records as
#'     a \code{GRanges}, \code{GRangesList} or \code{TxDb} and the
#'     reference as a \code{DNAStringSet})
#'   }
#'   \item{Selection analysis}{
#'     \code{\link{pNpSWithinHost}} (within-host pN/pS),
#'     \code{\link{consensusSequences}} (per-sample consensus
#'     sequences as a \code{DNAStringSet}, for dN/dS between hosts with
#'     \pkg{MSA2dist}),
#'     \code{\link{estimateSelectionCoefficient}}
#'   }
#'   \item{Multi-caller consensus}{
#'     \code{\link{consensusISNV}},
#'     \code{\link{calcCallerConcordance}},
#'     \code{\link{benchmarkCallers}}
#'   }
#'   \item{Longitudinal analysis}{
#'     \code{\link{trackFrequency}},
#'     \code{\link{detectEmergingVariants}},
#'     \code{\link{plotFrequencyTrajectory}}
#'   }
#'   \item{Exact bottleneck estimation}{
#'     \code{\link{exactBottleneck}}
#'   }
#'   \item{Strand bias}{
#'     \code{\link{sciStrandBias}},
#'     \code{\link{flagStrandBiasSCI}}
#'   }
#'   \item{Temporal QC}{
#'     \code{\link{flagTemporalInconsistency}} (longitudinal
#'     consistency filtering -- flag transient iSNVs that appear
#'     at only one timepoint)
#'   }
#'   \item{Cross-contamination detection}{
#'     \code{\link{detectCrossContamination}} (identify index-
#'     hopping signatures between co-sequenced samples)
#'   }
#'   \item{Adaptive filtering}{
#'     \code{\link{adaptiveFilter}}
#'   }
#'   \item{Diversity modelling}{
#'     \code{\link{fitDiversityModel}},
#'     \code{\link{checkDiversityPlausibility}}
#'   }
#'   \item{Site frequency spectrum}{
#'     \code{\link{WithinHostSFS-class}} (S4 class),
#'     \code{\link{buildSFS}} and \code{\link{buildSFSList}}
#'     (construct from WHE),
#'     \code{\link{correctSFSBias}} (ascertainment bias correction),
#'     \code{\link{neutralityFromSFS}} (Tajima's D + Fu's Fs +
#'     Fay & Wu's H from a single SFS),
#'     \code{\link{compareSFS}} (chi-squared SFS comparison),
#'     \code{\link{plotSFS}} (publication-quality SFS plot)
#'   }
#'   \item{Visualisation}{
#'     \code{\link{plotFrequencySpectrum}},
#'     \code{\link{plotPairScatter}},
#'     \code{\link{plotQCDashboard}}
#'   }
#' }
#'
#' @section Scope and limitations:
#' \describe{
#'   \item{\strong{Single-site iSNV resolution}}{
#'     This package operates at the level of individual single
#'     nucleotide variants (iSNVs). It does not perform haplotype
#'     phasing or quasispecies reconstruction, which require
#'     read-level (BAM) analysis that is outside the scope of
#'     \code{RangedSummarizedExperiment}-based containers. For
#'     haplotype-aware within-host analysis, consider
#'     CliqueSNV (Knyazev et al. 2021 \emph{Nucleic Acids Res} 49:e102),
#'     ShoRAH (Zagordi et al. 2011 \emph{BMC Bioinformatics}
#'     12:119), or similar tools. Their output can be imported
#'     into \code{WithinHostExperiment} for downstream diversity
#'     and QC analysis.
#'   }
#'   \item{\strong{Co-infection vs diversity}}{
#'     Distinguishing genuine within-host evolution from
#'     co-infection (superinfection) requires phylogenetic
#'     analysis of full haplotypes. The multi-caller consensus
#'     and replicate-concordance modules reduce artefacts but do
#'     not resolve this distinction.
#'   }
#'   \item{\strong{Selection coefficient estimation}}{
#'     \code{\link{estimateSelectionCoefficient}} assumes a
#'     simple deterministic model. For stochastic (drift-aware)
#'     estimates, consider dedicated population-genetics
#'     frameworks.
#'   }
#' }
#'
#' @section Design philosophy:
#' \enumerate{
#'   \item \strong{Flag, don't delete.} QC functions mark variants in
#'     the \code{qcPass} assay and remove no rows, so every call is kept
#'     and an analysis can be rerun under other thresholds.
#'   \item \strong{Replicate-aware.} Technical replicate concordance
#'     is a separate QC criterion, judged by a fixed tolerance or against
#'     a sampling model.
#'   \item \strong{Interoperable.} Calls convert to \code{VRanges} and
#'     data frames, and the frequencies of a pair are written out for
#'     dedicated bottleneck tools; the estimators in the package are
#'     provided for convenience.
#'   \item \strong{Bioconductor-native.} Built on
#'     \code{RangedSummarizedExperiment}, interoperable via
#'     \code{VRanges} coercion.
#' }
#'
#' @references
#' Roder AE et al. (2023). Optimized quantification of intra-host
#' viral diversity in SARS-CoV-2 and influenza virus sequence data.
#' \emph{mBio} 14:e01046-23.
#' \doi{10.1128/mbio.01046-23}
#'
#' Bendall EE et al. (2023). Rapid transmission and tight bottlenecks
#' constrain the evolution of highly transmissible SARS-CoV-2
#' variants. \emph{Nat. Commun.} 14:272.
#' \doi{10.1038/s41467-023-36001-5}
#'
#' Sobel Leonard A et al. (2017). Transmission Bottleneck Size
#' Estimation from Pathogen Deep-Sequencing Data, with an Application to
#' Human Influenza A Virus. \emph{J Virol} 91:e00171-17.
#' \doi{10.1128/JVI.00171-17}
#'
#' Mostefai F et al. (2024). Refining SARS-CoV-2 intra-host
#' variation by leveraging large-scale sequencing data.
#' \emph{NAR Genomics and Bioinformatics} 6:lqae145.
#' \doi{10.1093/nargab/lqae145}
#'
#' Zheng B, Johnson PCD, Hughes J (2025). ViralBottleneck: an R package for
#' estimating viral transmission bottlenecks from deep sequencing
#' data using multiple methods.
#' \emph{Virus Evolution} 11:veaf071.
#' \doi{10.1093/ve/veaf071}
#'
#' @examples
#' # List exported functions
#' ls("package:WithinHostExperiment")
#'
#' @importFrom graphics hist
#' @importFrom stats chisq.test pbinom
#' @docType package
#' @name WithinHostExperiment-package
#' @aliases WithinHostExperiment-package
#' @keywords package
"_PACKAGE"
