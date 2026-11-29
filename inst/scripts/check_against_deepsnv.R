#!/usr/bin/env Rscript
## check_against_deepsnv.R
##
## The replicate test against the two-sample test of the Bioconductor
## package deepSNV (Gerstung et al. 2012) on the same pairs. deepSNV()
## compares the counts of a test library with those of a control, site by
## site, by a likelihood ratio referred to a chi-squared distribution. Its
## beta-binomial holds the first shape parameter of the beta distribution,
## 'over.dispersion', at one value for every site, so that the
## overdispersion as this package defines it, rho, is f / (f +
## over.dispersion) at a frequency f and rises with f. Here rho is one value
## at every frequency.
##
##   1  The same pairs with the overdispersion matched. 'over.dispersion' is
##      set pair by pair so that deepSNV's null model has this package's rho
##      at the pooled frequency of the allele deepSNV tests, and what
##      differs is the statistic. The dilution marker pairs that both
##      replicates reported and the calls of Bendall et al., with the
##      overdispersion and detection limit that analyse_replicate_data.R
##      used for them; the script first reproduces the p-values it recorded.
##   2  Each with its own overdispersion: deepSNV's estimateDispersion()
##      fitted as the package's recorded estimates were, to the markers of
##      each template level and, for each mixture, to the other mixtures of
##      its level, and to the Bendall calls; the dilution markers that one
##      replicate did not report, the silent replicate given to deepSNV as
##      no alternative reads, as a frequency of 0 in a table of calls would
##      have it; and the likelihood of the markers under the two ways of
##      relating the overdispersion to the frequency.
##   3  Level under the null: the pairs of the cells without a detection
##      limit in part A of benchmark_concordance.R, drawn again from the
##      same seeds by that script's own code, tested by both with the
##      overdispersion matched. The script stops unless the package's
##      rejection rates are the ones part A recorded.
##
## deepSNV and VGAM, on which it depends, are needed for this script alone;
## neither is a dependency of the package. A pair is given to deepSNV as
## each replicate's alternative reads beside the rest of its depth, strands
## pooled as the package pools them, replicate 1 as the test and replicate
## 2 as the control, with deepSNV's default pseudo-count and a two-sided
## alternative.
##
## Run from the package root of a clone, after analyse_replicate_data.R and
## benchmark_concordance.R:
##   Rscript inst/scripts/check_against_deepsnv.R
##   Rscript inst/scripts/check_against_deepsnv.R --workers=32
##
## Outputs, in inst/scripts/concordance_benchmark/benchmark_values and not
## in the built package:
##   deepsnv_values.csv        every number that benchmark_results.md quotes
##   deepsnv_pairs.csv         both tests' p-values, pair by pair
##   deepsnv_calibration.csv   both tests' rejection rates, cell by cell
##   deepsnv_session.txt       versions, hardware, run time, sessionInfo()

suppressPackageStartupMessages(library(parallel))
if (!file.exists("DESCRIPTION") ||
    read.dcf("DESCRIPTION", fields = "Package")[1, 1] !=
        "WithinHostExperiment")
    stop("Run this script from the WithinHostExperiment package root.")
if (!requireNamespace("deepSNV", quietly = TRUE))
    stop("This comparison needs the Bioconductor package 'deepSNV'.")
suppressPackageStartupMessages(pkgload::load_all(".", quiet = TRUE))

args <- commandArgs(trailingOnly = TRUE)
hit <- grep("^--workers=", args, value = TRUE)
workers <- if (length(hit)) as.integer(sub("^--workers=", "", hit[1L])) else
    max(1L, min(detectCores(logical = FALSE) - 2L, 32L))
unknown <- grep("^--workers=", args, invert = TRUE, value = TRUE)
if (length(unknown))
    stop("Unknown argument(s): ", paste(unknown, collapse = " "))

ROOT <- normalizePath(".")
SCRIPTS <- file.path("inst", "scripts")
DATA <- file.path(SCRIPTS, "real_data")
VALUES <- file.path(SCRIPTS, "concordance_benchmark", "benchmark_values")
started <- Sys.time()

## The detection limits analyse_replicate_data.R applied; the script stops
## below unless the p-values it recorded with them are reproduced
DIL_LIMIT <- 0.01
BEN_LIMIT <- 0.02

## The simulation code and constants of benchmark_concordance.R, taken from
## that script so that part 3 draws exactly the pairs of its part A
bench <- new.env()
for (e in parse(file.path(SCRIPTS, "benchmark_concordance.R"))) {
    if (!is.call(e) || !identical(e[[1L]], as.name("<-"))) next
    lhs <- e[[2L]]
    if ((is.name(lhs) &&
         as.character(lhs) %in% c("SEED", "LIMIT", "ALPHA", "sim")) ||
        (is.call(lhs) && identical(lhs[[1L]], as.name("$")) &&
         identical(lhs[[2L]], as.name("sim"))))
        eval(e, bench)
}
sim <- bench$sim
ALPHA <- bench$ALPHA
stopifnot(is.function(sim$draw_A), is.function(sim$make_whe),
          is.function(sim$p_values), is.numeric(ALPHA))

values <- list()
record <- function(quantity, value)
    values[[length(values) + 1L]] <<- data.frame(
        quantity = quantity, value = format(value, digits = 6),
        stringsAsFactors = FALSE)

## ---- deepSNV's test ---------------------------------------------------------

## A table of counts as deepSNV() reads it: the alternative reads in one
## column, the rest of the depth in another
nucleotides <- c("A", "T", "C", "G", "-")
count_table <- function(x, n) {
    m <- matrix(0, length(x), 5L, dimnames = list(NULL, nucleotides))
    m[, "T"] <- x
    m[, "A"] <- n - x
    m
}

## The allele deepSNV tests is the one that is not the control's consensus,
## the first column at the maximum, and its pooled frequency carries
## deepSNV's pseudo-count of 1 in each of the five columns
tested_allele <- function(x1, n1, x2, n2) {
    alt <- x2 <= n2 - x2
    t1 <- ifelse(alt, x1, n1 - x1)
    t2 <- ifelse(alt, x2, n2 - x2)
    list(alt = alt, t1 = t1, t2 = t2, f0 = (t1 + t2 + 1) / (n1 + n2 + 5))
}

## The first shape parameter at which deepSNV's null model has the
## overdispersion rho at the pooled frequency of the allele tested
matched_alpha <- function(x1, n1, x2, n2, rho)
    tested_allele(x1, n1, x2, n2)$f0 * (1 - rho) / rho

## deepSNV's two-sided p-value of each pair: beta-binomial with the first
## shape parameter 'alpha', one value or one per pair, or binomial when
## 'alpha' is NULL
deepsnv_p <- function(x1, n1, x2, n2, alpha = NULL) {
    k <- length(x1)
    ## a single row loses its matrix form inside deepSNV(), so it is doubled;
    ## 'alpha' must be a plain vector, or deepSNV's arithmetic with its
    ## count matrices fails
    rows <- if (k == 1L) c(1L, 1L) else seq_len(k)
    if (!is.null(alpha)) alpha <- as.numeric(alpha)
    if (length(alpha) == k) alpha <- alpha[rows]
    fit <- deepSNV::deepSNV(
        count_table(x1, n1)[rows, , drop = FALSE],
        count_table(x2, n2)[rows, , drop = FALSE],
        model = if (is.null(alpha)) "bin" else "betabin",
        over.dispersion = if (is.null(alpha)) 100 else alpha,
        alternative = "two.sided")
    pv <- deepSNV::p.val(fit)[seq_len(k), , drop = FALSE]
    a <- tested_allele(x1, n1, x2, n2)$alt
    p <- ifelse(a, pv[, "T"], pv[, "A"])
    if (anyNA(p) || !all(is.na(ifelse(a, pv[, "A"], pv[, "T"]))))
        stop("deepSNV did not test the allele expected.")
    p
}

## deepSNV's own estimate of its first shape parameter from a set of pairs.
## It searches 0 to 1000, so an estimate at either end is not one.
deepsnv_alpha <- function(x1, n1, x2, n2) {
    est <- deepSNV::estimateDispersion(count_table(x1, n1),
                                       count_table(x2, n2),
                                       alternative = "two.sided")
    if (est$maximum < 0.01 || est$maximum > 999)
        stop("deepSNV's estimate lies at the edge of the range it searches.")
    est$maximum
}

## The overdispersion that deepSNV's model with first shape parameter
## alpha has at the pooled frequency of the allele tested
implied_rho <- function(x1, n1, x2, n2, alpha) {
    f0 <- tested_allele(x1, n1, x2, n2)$f0
    f0 / (f0 + alpha)
}

## How two sets of p-values of the same pairs compare
agreement <- function(label, ours, theirs) {
    record(paste0("pairs, ", label), length(ours))
    record(paste0("Spearman correlation, ", label),
           stats::cor(ours, theirs, method = "spearman"))
    record(paste0("same decision at 0.05, ", label),
           sum((ours <= 0.05) == (theirs <= 0.05)))
    record(paste0("flagged at 0.05 by the package, ", label),
           sum(ours <= 0.05))
    record(paste0("flagged at 0.05 by deepSNV, ", label), sum(theirs <= 0.05))
    keep <- ours > 1e-10 & theirs > 1e-10
    ratio <- theirs[keep] / ours[keep]
    record(paste0("largest ratio of p-values above 1e-10, ", label),
           max(pmax(ratio, 1 / ratio)))
    big <- ours > 0.001 & theirs > 0.001
    record(paste0("largest ratio of p-values above 0.001, ", label),
           max(pmax(theirs[big] / ours[big], ours[big] / theirs[big])))
    record(paste0("median ratio of deepSNV's p-value to the package's, ",
                  label), stats::median(ratio))
}
## Flags at 0.05 and after adjustment across the pairs, for each test
flags <- function(label, ours, theirs) {
    record(paste0("flagged at 0.05 by the package, ", label),
           sum(ours <= 0.05))
    record(paste0("flagged at 0.05 by deepSNV, ", label), sum(theirs <= 0.05))
    record(paste0("flagged at FDR 5% by the package, ", label),
           sum(stats::p.adjust(ours, "BH") <= 0.05))
    record(paste0("flagged at FDR 5% by deepSNV, ", label),
           sum(stats::p.adjust(theirs, "BH") <= 0.05))
}

## The package's p-values for pairs of counts, through
## calcReplicateConcordance() as benchmark_concordance.R calls it
package_p <- function(x1, n1, x2, n2, rho, limit, both)
    sim$p_values(sim$make_whe(x1, n1, x2, n2), rho, limit, both)

## ---- 1. The same pairs, the overdispersion matched ------------------------------

message("1. The same pairs, the overdispersion matched")
mk <- utils::read.csv(file.path(VALUES, "real_dilution_markers.csv"),
                      stringsAsFactors = FALSE)
od <- utils::read.csv(file.path(VALUES,
                                "real_dilution_marker_overdispersion.csv"),
                      stringsAsFactors = FALSE)
od <- od[!is.na(od$ct), ]
mk$rho <- od$overdispersion[match(mk$ct, od$ct)]
## the overdispersion each mixture was tested with when it was estimated
## from the other mixtures of its template level
loo <- utils::read.csv(file.path(
    VALUES, "real_dilution_marker_overdispersion_leave_one_out.csv"),
    stringsAsFactors = FALSE)
mk$rho_loo <- loo$overdispersion[match(mk$mixture, loo$set)]
stopifnot(!anyNA(mk$rho), !anyNA(mk$rho_loo))
both <- mk$reported == "both"

## The recorded p-values of all markers, the limit and the silent
## replicates included, reproduced: with the overdispersion of the
## template level, one level at a time, and with the one from the other
## mixtures, one mixture at a time
mk$p_package_recorded <- NA_real_
mk$p_package_no_limit <- NA_real_
for (ct in unique(mk$ct)) {
    s <- which(mk$ct == ct)
    mk$p_package_recorded[s] <- package_p(mk$alt1[s], mk$depth1[s],
                                          mk$alt2[s], mk$depth2[s],
                                          mk$rho[s[1L]], DIL_LIMIT, FALSE)
    b <- s[both[s]]
    mk$p_package_no_limit[b] <- package_p(mk$alt1[b], mk$depth1[b],
                                          mk$alt2[b], mk$depth2[b],
                                          mk$rho[b[1L]], 0, TRUE)
}
mk$p_package_loo <- NA_real_
for (mx in unique(mk$mixture)) {
    s <- which(mk$mixture == mx)
    mk$p_package_loo[s] <- package_p(mk$alt1[s], mk$depth1[s], mk$alt2[s],
                                     mk$depth2[s], mk$rho_loo[s[1L]],
                                     DIL_LIMIT, FALSE)
}
stopifnot(isTRUE(all.equal(mk$p_package_recorded, mk$p_betabinom_in,
                           tolerance = 1e-8)),
          isTRUE(all.equal(mk$p_package_loo, mk$p_betabinom_loo,
                           tolerance = 1e-8)))
mb <- mk[both, ]
mb$alpha_matched <- matched_alpha(mb$alt1, mb$depth1, mb$alt2, mb$depth2,
                                  mb$rho)
mb$p_deepsnv_matched <- deepsnv_p(mb$alt1, mb$depth1, mb$alt2, mb$depth2,
                                  mb$alpha_matched)
agreement("dilution markers, no limit", mb$p_package_no_limit,
          mb$p_deepsnv_matched)
agreement("dilution markers, the package with the limit",
          mb$p_package_recorded, mb$p_deepsnv_matched)

## Bendall et al.: the calls as analyse_replicate_data.R read them, a call
## above 50% counted by its minority allele
vars <- utils::read.delim(file.path(DATA, "all_variants_filtered.tsv"),
                          stringsAsFactors = FALSE)
calls <- utils::read.csv(file.path(VALUES, "real_bendall_calls.csv"),
                         stringsAsFactors = FALSE)
stopifnot(identical(calls$sample, vars$sample),
          identical(calls$POS, vars$POS))
fold <- (vars$ALT_DP_1 + vars$ALT_DP_2) /
    (vars$TOTAL_DP_1 + vars$TOTAL_DP_2) > 0.5
ben <- data.frame(
    sample = vars$sample, pos = vars$POS,
    x1 = ifelse(fold, vars$TOTAL_DP_1 - vars$ALT_DP_1, vars$ALT_DP_1),
    n1 = vars$TOTAL_DP_1,
    x2 = ifelse(fold, vars$TOTAL_DP_2 - vars$ALT_DP_2, vars$ALT_DP_2),
    n2 = vars$TOTAL_DP_2, stringsAsFactors = FALSE)
bo <- utils::read.csv(file.path(VALUES, "real_bendall_overdispersion.csv"),
                      stringsAsFactors = FALSE)
ben$rho <- bo$overdispersion[bo$method == "robust"]
ben$p_package_recorded <- package_p(ben$x1, ben$n1, ben$x2, ben$n2,
                                    ben$rho[1L], BEN_LIMIT, TRUE)
stopifnot(isTRUE(all.equal(ben$p_package_recorded, calls$p_betabinom,
                           tolerance = 1e-8)))
ben$p_package_no_limit <- package_p(ben$x1, ben$n1, ben$x2, ben$n2,
                                    ben$rho[1L], 0, TRUE)
ben$alpha_matched <- matched_alpha(ben$x1, ben$n1, ben$x2, ben$n2, ben$rho)
ben$p_deepsnv_matched <- deepsnv_p(ben$x1, ben$n1, ben$x2, ben$n2,
                                   ben$alpha_matched)
agreement("Bendall calls, no limit", ben$p_package_no_limit,
          ben$p_deepsnv_matched)
agreement("Bendall calls, the package with the limit",
          ben$p_package_recorded, ben$p_deepsnv_matched)
record("overdispersion used, Bendall calls", ben$rho[1L])
for (i in seq_len(nrow(od)))
    record(paste("overdispersion used, dilution markers, Ct", od$ct[i]),
           od$overdispersion[i])

## ---- 2. Each with its own overdispersion ----------------------------------------

message("2. Each with its own overdispersion")
## deepSNV's estimate of its parameter from the dilution markers, made as
## the package's estimates were: from the markers of each template level,
## and for each mixture from those of the other mixtures of its level, as
## in the vignette's table of the rules
mb$alpha_own <- NA_real_
for (ct in unique(mb$ct)) {
    s <- mb$ct == ct
    a <- deepsnv_alpha(mb$alt1[s], mb$depth1[s], mb$alt2[s], mb$depth2[s])
    mb$alpha_own[s] <- a
    r <- implied_rho(mb$alt1[s], mb$depth1[s], mb$alt2[s], mb$depth2[s], a)
    record(paste("deepSNV's estimate, dilution markers, Ct", ct), a)
    record(paste("its overdispersion at the markers' frequencies, lowest,",
                 "Ct", ct), min(r))
    record(paste("its overdispersion at the markers' frequencies, highest,",
                 "Ct", ct), max(r))
}
ct_of <- tapply(mk$ct, mk$mixture, `[`, 1L)
alpha_loo <- vapply(names(ct_of), function(mx) {
    o <- mb$ct == ct_of[[mx]] & mb$mixture != mx
    deepsnv_alpha(mb$alt1[o], mb$depth1[o], mb$alt2[o], mb$depth2[o])
}, numeric(1))
mb$alpha_loo <- as.numeric(alpha_loo[mb$mixture])
record("deepSNV's estimates from the other mixtures, lowest", min(alpha_loo))
record("deepSNV's estimates from the other mixtures, highest",
       max(alpha_loo))
mb$p_deepsnv_own <- deepsnv_p(mb$alt1, mb$depth1, mb$alt2, mb$depth2,
                              mb$alpha_own)
mb$p_deepsnv_loo <- deepsnv_p(mb$alt1, mb$depth1, mb$alt2, mb$depth2,
                              mb$alpha_loo)
flags("dilution markers, estimated from the same markers",
      mb$p_package_recorded, mb$p_deepsnv_own)
flags("dilution markers, estimated from the other mixtures",
      mb$p_package_loo, mb$p_deepsnv_loo)
## where the flags fall: by the spiked-in proportion of the mixture
for (sp in sort(unique(mb$spike_in))) {
    s <- mb$spike_in == sp
    record(paste("markers, spike-in", sp), sum(s))
    record(paste("flagged at 0.05 by the package, other mixtures, spike-in",
                 sp), sum(mb$p_package_loo[s] <= 0.05))
    record(paste("flagged at 0.05 by deepSNV, other mixtures, spike-in", sp),
           sum(mb$p_deepsnv_loo[s] <= 0.05))
}

a <- deepsnv_alpha(ben$x1, ben$n1, ben$x2, ben$n2)
ben$alpha_own <- a
ben$p_deepsnv_own <- deepsnv_p(ben$x1, ben$n1, ben$x2, ben$n2, a)
r <- implied_rho(ben$x1, ben$n1, ben$x2, ben$n2, a)
record("deepSNV's estimate, Bendall calls", a)
record("its overdispersion at the calls' frequencies, lowest", min(r))
record("its overdispersion at the calls' frequencies, highest", max(r))
flags("Bendall calls, each its own estimate", ben$p_package_recorded,
      ben$p_deepsnv_own)

## The markers one replicate did not report: no alternative reads for
## deepSNV, a count below the limit for the package, each with the
## overdispersion of the template level and with the one from the other
## mixtures
ms <- mk[!both, ]
silent1 <- is.na(ms$alt1)
ms$x1 <- ifelse(silent1, 0, ms$alt1)
ms$x2 <- ifelse(silent1, ms$alt2, 0)
ms$alpha_matched <- matched_alpha(ms$x1, ms$depth1, ms$x2, ms$depth2,
                                  ms$rho)
ms$p_deepsnv_matched <- deepsnv_p(ms$x1, ms$depth1, ms$x2, ms$depth2,
                                  ms$alpha_matched)
ms$p_deepsnv_matched_loo <- deepsnv_p(
    ms$x1, ms$depth1, ms$x2, ms$depth2,
    matched_alpha(ms$x1, ms$depth1, ms$x2, ms$depth2, ms$rho_loo))
own_of_ct <- tapply(mb$alpha_own, mb$ct, `[`, 1L)
ms$alpha_own <- as.numeric(own_of_ct[as.character(ms$ct)])
ms$alpha_loo <- as.numeric(alpha_loo[ms$mixture])
stopifnot(!anyNA(ms$alpha_own), !anyNA(ms$alpha_loo))
ms$p_deepsnv_own <- deepsnv_p(ms$x1, ms$depth1, ms$x2, ms$depth2,
                              ms$alpha_own)
ms$p_deepsnv_loo <- deepsnv_p(ms$x1, ms$depth1, ms$x2, ms$depth2,
                              ms$alpha_loo)
record("markers one replicate did not report", nrow(ms))
for (k in list(c("of the template level", "p_package_recorded",
                 "p_deepsnv_matched", "p_deepsnv_own"),
               c("from the other mixtures", "p_package_loo",
                 "p_deepsnv_matched_loo", "p_deepsnv_loo"))) {
    record(paste("of them flagged at 0.05 by the package, overdispersion",
                 k[1L]), sum(ms[[k[2L]]] <= 0.05))
    record(paste("of them flagged at 0.05 by deepSNV, matched, overdispersion",
                 k[1L]), sum(ms[[k[3L]]] <= 0.05))
    record(paste("of them flagged at 0.05 by deepSNV, its own estimate,",
                 "overdispersion", k[1L]), sum(ms[[k[4L]]] <= 0.05))
}

## Which relation between overdispersion and frequency the markers support.
## Each pair is counted by its minority allele, the one deepSNV tests, and
## set at its pooled frequency; the beta-binomial likelihood of both
## replicates is then maximised over one parameter per template level: rho
## the same at every frequency, as in this package, or the first shape
## parameter the same, as in deepSNV. Mixtures spiked at 1% and 2% are left
## out, since the 1% limit selected their pairs.
minority <- function(d) {
    up <- (d$alt1 + d$alt2) / (d$depth1 + d$depth2) > 0.5
    d$alt1 <- ifelse(up, d$depth1 - d$alt1, d$alt1)
    d$alt2 <- ifelse(up, d$depth2 - d$alt2, d$alt2)
    d
}
log_bb <- function(x, n, a, b)
    lchoose(n, x) + lbeta(x + a, n - x + b) - lbeta(a, b)
loglik_rho <- function(rho, d) {
    f <- (d$alt1 + d$alt2) / (d$depth1 + d$depth2)
    k <- (1 - rho) / rho
    sum(log_bb(d$alt1, d$depth1, f * k, (1 - f) * k) +
            log_bb(d$alt2, d$depth2, f * k, (1 - f) * k))
}
loglik_alpha <- function(alpha, d) {
    f <- (d$alt1 + d$alt2) / (d$depth1 + d$depth2)
    b <- alpha * (1 - f) / f
    sum(log_bb(d$alt1, d$depth1, alpha, b) +
            log_bb(d$alt2, d$depth2, alpha, b))
}
best <- function(ll, d, lo, hi) {
    o <- stats::optimize(function(z) ll(exp(z), d), c(log(lo), log(hi)),
                         maximum = TRUE)
    if (o$maximum < log(lo) + 0.01 || o$maximum > log(hi) - 0.01)
        stop("The maximum lies at the edge of the range searched.")
    c(value = exp(o$maximum), loglik = o$objective)
}
fit_rows <- list()
for (ct in c(sort(unique(mb$ct)), NA)) {
    d <- minority(mb[mb$spike_in >= 0.05 & (is.na(ct) | mb$ct == ct), ])
    label <- if (is.na(ct)) "all levels" else paste("Ct", ct)
    fr <- best(loglik_rho, d, 1e-7, 0.5)
    fa <- best(loglik_alpha, d, 1e-3, 1e7)
    fit_rows[[label]] <- data.frame(
        set = label, pairs = nrow(d),
        lowest_frequency = min((d$alt1 + d$alt2) / (d$depth1 + d$depth2)),
        highest_frequency = max((d$alt1 + d$alt2) / (d$depth1 + d$depth2)),
        rho = fr[["value"]], loglik_rho = fr[["loglik"]],
        alpha = fa[["value"]], loglik_alpha = fa[["loglik"]])
}
## over the three levels, each with its own parameter
lv <- do.call(rbind, fit_rows[names(fit_rows) != "all levels"])
fit_rows[["each level"]] <- data.frame(
    set = "each level its own", pairs = sum(lv$pairs),
    lowest_frequency = min(lv$lowest_frequency),
    highest_frequency = max(lv$highest_frequency),
    rho = NA_real_, loglik_rho = sum(lv$loglik_rho),
    alpha = NA_real_, loglik_alpha = sum(lv$loglik_alpha))
fits <- do.call(rbind, fit_rows)
rownames(fits) <- NULL
for (i in seq_len(nrow(fits))) {
    lab <- fits$set[i]
    record(paste("likelihood comparison, pairs,", lab), fits$pairs[i])
    record(paste("likelihood comparison, lowest frequency,", lab),
           fits$lowest_frequency[i])
    record(paste("likelihood comparison, highest frequency,", lab),
           fits$highest_frequency[i])
    ## the sum over the levels has no single parameter of its own
    if (!is.na(fits$rho[i])) {
        record(paste("likelihood comparison, rho,", lab), fits$rho[i])
        record(paste("likelihood comparison, alpha,", lab), fits$alpha[i])
    }
    record(paste("log-likelihood, rho the same at every frequency,", lab),
           fits$loglik_rho[i])
    record(paste("log-likelihood, deepSNV's parameter the same,", lab),
           fits$loglik_alpha[i])
    record(paste("log-likelihood difference, rho minus deepSNV's,", lab),
           fits$loglik_rho[i] - fits$loglik_alpha[i])
}

## Pair by pair. 'rho' is the overdispersion of the template level for the
## markers and the robust estimate for the Bendall calls; the columns
## ending in '_loo' are the markers' tests with the overdispersion from the
## other mixtures of the level. A silent replicate has 0 reads in x1 or x2,
## as deepSNV was given it.
pairs_out <- rbind(
    data.frame(data = "dilution markers", id = paste(mb$mixture, mb$id),
               reported = mb$reported, x1 = mb$alt1, n1 = mb$depth1,
               x2 = mb$alt2, n2 = mb$depth2, rho = mb$rho,
               p_package_no_limit = mb$p_package_no_limit,
               p_package = mb$p_package_recorded,
               alpha_matched = mb$alpha_matched,
               p_deepsnv_matched = mb$p_deepsnv_matched,
               alpha_own = mb$alpha_own, p_deepsnv_own = mb$p_deepsnv_own,
               rho_loo = mb$rho_loo, p_package_loo = mb$p_package_loo,
               alpha_loo = mb$alpha_loo, p_deepsnv_loo = mb$p_deepsnv_loo),
    data.frame(data = "dilution markers", id = paste(ms$mixture, ms$id),
               reported = ms$reported, x1 = ms$x1, n1 = ms$depth1,
               x2 = ms$x2, n2 = ms$depth2, rho = ms$rho,
               p_package_no_limit = NA_real_,
               p_package = ms$p_package_recorded,
               alpha_matched = ms$alpha_matched,
               p_deepsnv_matched = ms$p_deepsnv_matched,
               alpha_own = ms$alpha_own, p_deepsnv_own = ms$p_deepsnv_own,
               rho_loo = ms$rho_loo, p_package_loo = ms$p_package_loo,
               alpha_loo = ms$alpha_loo, p_deepsnv_loo = ms$p_deepsnv_loo),
    data.frame(data = "Bendall calls", id = paste(ben$sample, ben$pos),
               reported = "both", x1 = ben$x1, n1 = ben$n1, x2 = ben$x2,
               n2 = ben$n2, rho = ben$rho,
               p_package_no_limit = ben$p_package_no_limit,
               p_package = ben$p_package_recorded,
               alpha_matched = ben$alpha_matched,
               p_deepsnv_matched = ben$p_deepsnv_matched,
               alpha_own = ben$alpha_own, p_deepsnv_own = ben$p_deepsnv_own,
               rho_loo = NA_real_, p_package_loo = NA_real_,
               alpha_loo = NA_real_, p_deepsnv_loo = NA_real_))

## ---- 3. Level under the null -------------------------------------------------------

message("3. Level under the null, with ", workers, " workers")
cells <- utils::read.csv(file.path(VALUES, "sim_calibration_grid.csv"),
                         stringsAsFactors = FALSE)
cells <- cells[cells$design == "none", ]
## the number of pairs in a cell and in a chunk of part A
PER_CELL <- 20000L
CHUNK <- 500L
stopifnot(nrow(cells) > 0L, all(cells$kept == PER_CELL),
          all(cells$tested == PER_CELL))
tasks <- unlist(lapply(seq_len(nrow(cells)), function(i)
    lapply(seq_len(PER_CELL %/% CHUNK), function(j) c(
        as.list(cells[i, c("cell", "n1", "n2", "p", "rho", "design")]),
        list(size = CHUNK, max_draw = CHUNK * 2000L, limit = bench$LIMIT,
             seed = bench$SEED + 100000L * cells$cell[i] + j)))),
    recursive = FALSE)

## One chunk: both tests' counts of p-values at or below each level
cal_task <- function(task) {
    d <- sim$draw_A(task)
    k <- length(d$x1)
    n1 <- rep(task$n1, k)
    n2 <- rep(task$n2, k)
    ours <- package_p(d$x1, n1, d$x2, n2, task$rho, 0, TRUE)
    theirs <- deepsnv_p(d$x1, n1, d$x2, n2,
                        if (task$rho > 0)
                            matched_alpha(d$x1, n1, d$x2, n2, task$rho))
    count <- function(p) vapply(ALPHA, function(a) sum(p <= a), numeric(1))
    list(cell = task$cell, tested = k, ours = count(ours),
         theirs = count(theirs),
         agree = sum((ours <= 0.05) == (theirs <= 0.05)))
}

cl <- makeCluster(workers)
on.exit(stopCluster(cl), add = TRUE)
clusterExport(cl, c("ROOT", "sim", "ALPHA", "nucleotides", "count_table",
                    "tested_allele", "matched_alpha", "deepsnv_p",
                    "package_p", "cal_task"))
invisible(clusterEvalQ(cl, {
    suppressPackageStartupMessages(pkgload::load_all(ROOT, quiet = TRUE))
    stopifnot(requireNamespace("deepSNV", quietly = TRUE))
    NULL
}))
t0 <- Sys.time()
res <- parLapplyLB(cl, tasks, function(task) cal_task(task), chunk.size = 1L)
cal_minutes <- as.numeric(Sys.time() - t0, units = "mins")
by_cell <- split(res, vapply(res, `[[`, numeric(1), "cell"))
by_cell <- by_cell[as.character(cells$cell)]
total <- function(field) t(vapply(by_cell, function(chunks)
    Reduce(`+`, lapply(chunks, `[[`, field)), numeric(length(ALPHA))))
ours <- total("ours")
theirs <- total("theirs")
cal <- cells[, c("cell", "n1", "n2", "p", "rho")]
cal$tested <- vapply(by_cell, function(ch)
    sum(vapply(ch, `[[`, numeric(1), "tested")), numeric(1))
cal$agree_05 <- vapply(by_cell, function(ch)
    sum(vapply(ch, `[[`, numeric(1), "agree")), numeric(1))
for (i in seq_along(ALPHA)) {
    nm <- sub("0\\.", "", sprintf("%.2f", ALPHA[i]))
    cal[[paste0("package_", nm)]] <- ours[, i] / cal$tested
    cal[[paste0("deepsnv_", nm)]] <- theirs[, i] / cal$tested
    ## part A recorded the package's rates on these very pairs
    if (any(abs(cal[[paste0("package_", nm)]] -
                cells[[paste0("betabinom_", nm)]]) > 1e-12))
        stop("The package's rates at ", ALPHA[i], " are not those part A ",
             "of benchmark_concordance.R recorded.")
}
rownames(cal) <- NULL

record("cells of the calibration grid compared", nrow(cal))
record("pairs per cell", PER_CELL)
for (r in sort(unique(cal$rho))) {
    s <- cal$rho == r
    lab <- paste0("rho ", r)
    for (who in c("package", "deepsnv")) {
        x <- cal[[paste0(who, "_05")]][s]
        record(paste0("lowest rate at 0.05, ", who, ", ", lab), min(x))
        record(paste0("highest rate at 0.05, ", who, ", ", lab), max(x))
        record(paste0("cells above 6% at 0.05, ", who, ", ", lab),
               sum(x > 0.06))
        record(paste0("cells below 4% at 0.05, ", who, ", ", lab),
               sum(x < 0.04))
    }
    record(paste0("pairs with the same decision at 0.05, share, ", lab),
           sum(cal$agree_05[s]) / sum(cal$tested[s]))
}

## ---- Save ------------------------------------------------------------------------

utils::write.csv(do.call(rbind, values),
                 file.path(VALUES, "deepsnv_values.csv"), row.names = FALSE)
utils::write.csv(pairs_out, file.path(VALUES, "deepsnv_pairs.csv"),
                 row.names = FALSE)
utils::write.csv(cal, file.path(VALUES, "deepsnv_calibration.csv"),
                 row.names = FALSE)
cpu <- Sys.getenv("PROCESSOR_IDENTIFIER", unset = NA)
if (is.na(cpu) && file.exists("/proc/cpuinfo"))
    cpu <- sub("^[^:]*:\\s*", "", grep("^model name", readLines(
        "/proc/cpuinfo"), value = TRUE)[1L])
writeLines(c(
    "script: inst/scripts/check_against_deepsnv.R",
    paste("deepSNV:", as.character(utils::packageVersion("deepSNV"))),
    paste("VGAM:", as.character(utils::packageVersion("VGAM"))),
    paste("started:", format(started, "%Y-%m-%d %H:%M:%S")),
    sprintf("total minutes: %.1f",
            as.numeric(Sys.time() - started, units = "mins")),
    sprintf("minutes for the calibration grid: %.1f", cal_minutes),
    paste("workers:", workers),
    paste("processor:", cpu),
    paste("seed: that of benchmark_concordance.R,", bench$SEED),
    "", capture.output(sessionInfo())),
    file.path(VALUES, "deepsnv_session.txt"))
print(do.call(rbind, values), row.names = FALSE, right = FALSE)
message("Values written to ", VALUES)
