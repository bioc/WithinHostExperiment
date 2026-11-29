# R/qc-replicate.R
# Replicate-aware QC

#' @include methods.R
#' @importFrom SummarizedExperiment assay assay<- assayNames colData
#' @importFrom S4Vectors DataFrame
NULL

#' Flag iSNVs with replicate discordance
#'
#' Identifies variant sites where technical replicates disagree and
#' flags them in the \code{qcPass} assay.
#'
#' @param whe A \code{\linkS4class{WithinHostExperiment}} with
#'   \code{replicate_group} and \code{replicate_id} columns in
#'   \code{colData}.
#' @param freqTolerance Numeric scalar. Maximum allowable difference
#'   in \code{altFreq} between replicates (default: 0.05).
#' @param requireBothDetected Logical scalar. If \code{TRUE} (default),
#'   sites detected in only one replicate are also flagged. A
#'   \code{freqTolerance} of 1 or more with \code{requireBothDetected =
#'   FALSE} would flag nothing, since frequencies lie in [0, 1], and is an
#'   error, as it is for a \code{\linkS4class{ConcordanceRule}}.
#' @param method Character. \code{"fixed"} (default) flags a difference
#'   above \code{freqTolerance}. \code{"binomial"} and \code{"betabinom"}
#'   flag a difference larger than sampling at the two read depths
#'   explains, without and with overdispersion.
#' @param alpha,overdispersion,detectionLimit For the two sampling
#'   methods: the false discovery rate at which sites are flagged
#'   (default: 0.05), the overdispersion of the beta-binomial model
#'   (default: \code{NA}, estimated from the object's pairs) and the
#'   lowest frequency the caller reports (default: \code{NA}, none). See
#'   \code{\link{ConcordanceRule}} and
#'   \code{\link{calcReplicateConcordance}}.
#'
#' @return A \code{\linkS4class{WithinHostExperiment}} with updated
#'   \code{qcPass} and \code{qcLog}.
#'
#' @details
#' For each replicate group, the function compares \code{altFreq}
#' between replicates and flags sites where the difference exceeds
#' \code{freqTolerance}; a difference equal to it, to within rounding
#' error, passes. Sites are flagged in ALL samples of the
#' replicate group.
#'
#' Roder et al. (2023) reported that the choice of variant caller and
#' the use of replicate sequencing had the largest effects on
#' single-nucleotide variant discovery. An
#' alternative approach is replicate intersection (requiring
#' detection in both replicates); use \code{requireBothDetected =
#' TRUE} with \code{freqTolerance = Inf} to achieve this.
#'
#' The fixed tolerance is an empirical rule: the sampling spread of a
#' difference in frequency depends on the two read depths and on the
#' frequency, and no single tolerance fits all of them. With
#' \code{method = "binomial"} or \code{"betabinom"} the function computes,
#' for every site and pair of replicates, the p-value that
#' \code{\link{calcReplicateConcordance}} describes, adjusts the p-values
#' across all sites and replicate groups by the method of Benjamini and
#' Hochberg, and flags the sites at or below \code{alpha}, in all samples
#' of the group. It needs a \code{totalDepth} assay. \code{qcLog} then
#' holds five rows: the count against \code{method}, and \code{alpha}, the
#' overdispersion used, estimated or given, \code{detectionLimit} and
#' \code{requireBothDetected} as settings. The p-values themselves are
#' returned by \code{\link{calcReplicateConcordance}}, not stored.
#'
#' @references
#' Roder AE et al. (2023). Optimized quantification of intra-host
#' viral diversity in SARS-CoV-2 and influenza virus sequence data.
#' \emph{mBio} 14:e01046-23.
#' \doi{10.1128/mbio.01046-23}
#'
#' @seealso \code{\link{flagISNV}} for standard QC filtering,
#'   \code{\link{calcReplicateConcordance}} for the test behind the two
#'   sampling methods.
#'
#' @export
#' @examples
#' rep1 <- system.file("extdata", "test_donor_rep1.vcf",
#'     package = "WithinHostExperiment")
#' rep2 <- system.file("extdata", "test_donor_rep2.vcf",
#'     package = "WithinHostExperiment")
#' whe <- readWithinHost(c(rep1, rep2),
#'     colData = S4Vectors::DataFrame(
#'         sample_id = c("rep1", "rep2"),
#'         replicate_group = c("donor_reps", "donor_reps"),
#'         replicate_id = c("1", "2")),
#'     caller = "ivar")
#' fixed <- flagReplicateDiscordance(whe, freqTolerance = 0.05)
#' qcLog(fixed)
#'
#' ## The same replicates against a beta-binomial sampling model
#' model <- flagReplicateDiscordance(whe, method = "betabinom",
#'     overdispersion = 0.002)
#' qcLog(model)
flagReplicateDiscordance <- function(whe, freqTolerance = 0.05,
                                     requireBothDetected = TRUE,
                                     method = c("fixed", "binomial",
                                                "betabinom"),
                                     alpha = 0.05,
                                     overdispersion = NA_real_,
                                     detectionLimit = NA_real_) {
    if (!is(whe, "WithinHostExperiment"))
        stop("'whe' must be a WithinHostExperiment object.")
    method <- match.arg(method)
    if (method == "fixed") {
        .refuseSamplingArgs(c(alpha = !missing(alpha),
                              overdispersion = !missing(overdispersion),
                              detectionLimit = !missing(detectionLimit)))
        if (!is.numeric(freqTolerance) || length(freqTolerance) != 1L ||
            is.na(freqTolerance) || freqTolerance <= 0)
            stop("'freqTolerance' must be a single positive number.")
    } else if (!missing(freqTolerance)) {
        stop("Method \"", method, "\" does not use 'freqTolerance': it ",
             "judges the difference against a sampling model.")
    }
    if (!is.logical(requireBothDetected) ||
        length(requireBothDetected) != 1L || is.na(requireBothDetected))
        stop("'requireBothDetected' must be TRUE or FALSE.")
    ## two frequencies in [0, 1] never differ by more than 1
    if (method == "fixed" && freqTolerance >= 1 && !requireBothDetected)
        stop("freqTolerance >= 1 with requireBothDetected = FALSE flags ",
             "nothing, since frequencies lie in [0, 1].")

    cd <- colData(whe)

    if (!"replicate_group" %in% colnames(cd)) {
        warning("No 'replicate_group' column in colData; ",
                "skipping replicate discordance check.")
        return(whe)
    }

    freq_mat <- assay(whe, "altFreq")
    qc <- assay(whe, "qcPass")

    groups <- unique(as.character(cd$replicate_group))
    groups <- groups[!is.na(groups)]

    if (length(groups) == 0L) {
        warning("No non-NA replicate_group values found; ",
                "skipping replicate discordance check.")
        return(whe)
    }

    if (method != "fixed") {
        if (method == "binomial")
            overdispersion <- .binomialOverdispersion(
                overdispersion, !missing(overdispersion))
        rule <- .samplingRule(method, requireBothDetected, alpha,
                              overdispersion, detectionLimit)
        res <- .flagBySamplingModel(whe, qc, rule)
        assay(whe, "qcPass") <- res$qc
        return(.logSamplingRule(whe, res, sum(res$qc, na.rm = TRUE)))
    }

    res <- .flagDiscordantReplicates(cd$replicate_group, freq_mat, qc,
                                     freqTolerance, requireBothDetected)
    qc <- res$qc

    assay(whe, "qcPass") <- qc
    whe <- .addQcStep(whe, "replicate_discordance", "freqTolerance",
                      freqTolerance, res$n_flagged,
                      sum(qc, na.rm = TRUE))
    whe <- .addQcStep(whe, "replicate_discordance",
                      "requireBothDetected",
                      requireBothDetected, 0L,
                      sum(qc, na.rm = TRUE))
    whe
}

## Rounding allowance for a difference of two frequencies: 0.20 - 0.15
## comes out as 0.050000000000000017, which must still pass a tolerance
## of 0.05. It is far below the 1 / depth resolution of any frequency.
.freqEps <- sqrt(.Machine$double.eps)

## Compares every pair of samples sharing a value of 'group' and sets
## qcPass to FALSE, in every sample of the group, at each site that fails
## for any pair. A call is a non-missing frequency. Returns the updated
## qcPass matrix and the number of cells newly flagged. Shared by
## flagReplicateDiscordance() and the ConcordanceRule step of flagISNV().
.flagDiscordantReplicates <- function(group, freq_mat, qc, freqTolerance,
                                      requireBothDetected) {
    group <- as.character(group)
    groups <- unique(group[!is.na(group)])
    total_flagged <- 0L

    for (grp in groups) {
        grp_idx <- which(group == grp & !is.na(group))
        if (length(grp_idx) < 2L) next

        n_reps <- length(grp_idx)
        for (i in seq_len(n_reps - 1L)) {
            for (j in (i + 1L):n_reps) {
                ci <- grp_idx[i]
                cj <- grp_idx[j]

                freq_i <- freq_mat[, ci]
                freq_j <- freq_mat[, cj]

                both_present <- !is.na(freq_i) & !is.na(freq_j)
                freq_diff <- abs(freq_i - freq_j)
                discordant_freq <- both_present &
                    freq_diff > freqTolerance + .freqEps

                if (requireBothDetected) {
                    one_only <- xor(is.na(freq_i), is.na(freq_j))
                    discordant <- discordant_freq | one_only
                } else {
                    discordant <- discordant_freq
                }

                if (any(discordant)) {
                    for (k in grp_idx) {
                        ## an NA in qcPass stays NA and is not counted
                        newly_flagged <- discordant & !is.na(qc[, k]) &
                            qc[, k]
                        qc[newly_flagged, k] <- FALSE
                        total_flagged <- total_flagged +
                            sum(newly_flagged)
                    }
                }
            }
        }
    }

    list(qc = qc, n_flagged = total_flagged)
}

## Stops when flagISNV() is given a ConcordanceRule but colData names no
## pair of replicates, and warns naming the samples the rule cannot reach
.checkReplicateGroups <- function(cd, ids) {
    if (!"replicate_group" %in% colnames(cd))
        stop("The filter's replicateConc rule needs a 'replicate_group' ",
             "column in colData naming the technical replicates of ",
             "each sample.")
    group <- as.character(cd$replicate_group)
    sizes <- table(group[!is.na(group)])
    replicated <- !is.na(group) & group %in% names(sizes)[sizes >= 2L]
    if (!any(replicated))
        stop("The filter's replicateConc rule found no replicate_group ",
             "with two or more samples to compare.")
    if (!all(replicated)) {
        if (is.null(ids)) ids <- as.character(seq_along(group))
        warning("The replicateConc rule cannot be applied to ",
                sum(!replicated), " sample(s) without a replicate (",
                paste(ids[!replicated], collapse = ", "), "); their ",
                "calls are filtered by the other thresholds only.",
                call. = FALSE)
    }
    invisible(replicated)
}
