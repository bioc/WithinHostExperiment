#!/usr/bin/env Rscript
## check_against_rmutil.R
##
## The beta-binomial probabilities on which the replicate test is built,
## against an implementation written independently of this package:
## dbetabinom() and pbetabinom() of the CRAN package rmutil. Three things
## are compared: the probability of a count, the probability that a
## replicate stays below its detection count, and the p-value of a pair,
## the last by summing rmutil's probabilities over every pair of counts.
##
## rmutil is not a dependency of the package and is needed for this script
## alone. Only R/qc-concordance.R and .logSumExp() from R/bottleneck-quick.R
## are loaded, so the script runs in an R library that lacks the package's
## Bioconductor dependencies.
##
## Run from the package root of a clone:
##   Rscript inst/scripts/check_against_rmutil.R
##
## Outputs, in inst/scripts/concordance_benchmark/benchmark_values and not
## in the built package:
##   reference_values.csv
##   reference_session.txt

if (!file.exists("DESCRIPTION") ||
    read.dcf("DESCRIPTION", fields = "Package")[1, 1] !=
        "WithinHostExperiment")
    stop("Run this script from the WithinHostExperiment package root.")
if (!requireNamespace("rmutil", quietly = TRUE))
    stop("This comparison needs the CRAN package 'rmutil'.")

VALUES <- file.path("inst", "scripts", "concordance_benchmark",
                    "benchmark_values")
dir.create(VALUES, showWarnings = FALSE, recursive = TRUE)
SEED <- 20261128L

## R/qc-concordance.R without the rest of the package, and the one helper
## it takes from R/bottleneck-quick.R: .logSumExp(), a sum of
## probabilities held as logs.
pkg <- new.env()
for (e in parse(file.path("R", "bottleneck-quick.R")))
    if (is.call(e) && identical(e[[1L]], as.name("<-")) &&
        identical(e[[2L]], as.name(".logSumExp")))
        eval(e, pkg)
sys.source(file.path("R", "qc-concordance.R"), envir = pkg)
stopifnot(is.function(pkg$.logSumExp), is.function(pkg$.pairPValue))

## rmutil writes the law with a mean m and s = (1 - rho) / rho
their_pmf <- function(x, n, p, rho)
    rmutil::dbetabinom(x, n, p, (1 - rho) / rho)
their_cdf <- function(q, n, p, rho)
    rmutil::pbetabinom(q, n, p, (1 - rho) / rho)

values <- list()
record <- function(quantity, value)
    values[[length(values) + 1L]] <<- data.frame(
        quantity = quantity, value = format(value, digits = 6),
        stringsAsFactors = FALSE)

## ---- 1. The probability of a count ----------------------------------------------

worst <- 0
n_compared <- 0
for (n in c(50, 300, 2000, 20000)) {
    for (p in c(0.005, 0.02, 0.1, 0.4)) {
        for (rho in c(1e-4, 0.003, 0.02, 0.2)) {
            x <- if (n <= 2000) 0:n else unique(round(seq(0, n,
                                                          length.out = 2001)))
            theirs <- their_pmf(x, n, p, rho)
            ours <- exp(pkg$.logPmf(x, n, p, rho))
            ## counts whose probability a double can hold
            ok <- theirs > 1e-290
            worst <- max(worst, abs(ours[ok] / theirs[ok] - 1))
            n_compared <- n_compared + sum(ok)
        }
    }
}
record("count probabilities compared", n_compared)
record("largest relative difference of a count probability", worst)

## ---- 2. The probability of staying below the detection count ------------------------

worst_silent <- worst_report <- 0
n_tails <- 0
set.seed(SEED)
for (i in seq_len(2000)) {
    n <- round(exp(stats::runif(1, log(50), log(20000))))
    limit <- sample(c(0.01, 0.02, 0.05), 1)
    cmin <- pkg$.detectCount(n, limit)
    if (cmin < 1L) next
    p <- exp(stats::runif(1, log(0.002), log(0.5)))
    rho <- exp(stats::runif(1, log(1e-4), log(0.2)))
    theirs <- their_cdf(cmin - 1, n, p, rho)
    ours <- pkg$.logSilentReport(n, p, rho, cmin)
    ## each of the two probabilities is compared where it is not so close
    ## to 0 that the other implementation, which returns it as a
    ## difference from 1, has no digits left for it
    if (theirs > 1e-6)
        worst_silent <- max(worst_silent, abs(exp(ours$silent) / theirs - 1))
    if (1 - theirs > 1e-6)
        worst_report <- max(worst_report,
                            abs(exp(ours$report) / (1 - theirs) - 1))
    n_tails <- n_tails + 1L
}
record("detection probabilities compared", n_tails)
record("largest relative difference, replicate silent", worst_silent)
record("largest relative difference, replicate reports", worst_report)

## ---- 3. The p-value of a pair ---------------------------------------------------------

## P(statistic at least as large as observed | pair kept), summed over
## every pair of counts with rmutil's probabilities, at the frequency the
## package tests at
their_p_value <- function(x1, n1, x2, n2, p, rho, limit, either) {
    g1 <- their_pmf(0:n1, n1, p, rho)
    g2 <- their_pmf(0:n2, n2, p, rho)
    c1 <- pkg$.detectCount(n1, limit)
    c2 <- pkg$.detectCount(n2, limit)
    f1 <- matrix(0:n1 / n1, n1 + 1L, n2 + 1L)
    f2 <- matrix(0:n2 / n2, n1 + 1L, n2 + 1L, byrow = TRUE)
    r1 <- matrix(0:n1 >= c1, n1 + 1L, n2 + 1L)
    r2 <- matrix(0:n2 >= c2, n1 + 1L, n2 + 1L, byrow = TRUE)
    kept <- if (limit <= 0) r1 | TRUE else if (either) r1 | r2 else r1 & r2
    stat <- ifelse(r1 & r2, abs(f1 - f2),
                   ifelse(r1, pmax(f1 - limit, 0), pmax(f2 - limit, 0)))
    observed <- pkg$.pairStatistic(x1, n1, x2, n2, limit)
    w <- outer(g1, g2)
    min(1, sum(w[kept & stat >= observed - 1e-9]) / sum(w[kept]))
}
set.seed(SEED + 1L)
cases <- do.call(rbind, lapply(seq_len(600), function(i) {
    n1 <- round(exp(stats::runif(1, log(40), log(400))))
    n2 <- round(exp(stats::runif(1, log(40), log(400))))
    rho <- exp(stats::runif(1, log(1e-3), log(0.1)))
    design <- sample(c("none", "both", "either"), 1)
    limit <- if (design == "none") 0 else 0.05
    p <- exp(stats::runif(1, log(0.04), log(0.5)))
    k <- (1 - rho) / rho
    draw <- function(n) stats::rbinom(1, n, stats::rbeta(1, p * k,
                                                          (1 - p) * k))
    x1 <- draw(n1)
    x2 <- draw(n2)
    if (limit > 0) {
        if (x1 < pkg$.detectCount(n1, limit)) x1 <- NA
        if (x2 < pkg$.detectCount(n2, limit)) x2 <- NA
    }
    kept <- switch(design, none = (x1 + x2) > 0,
                   both = !is.na(x1) && !is.na(x2),
                   either = !is.na(x1) || !is.na(x2))
    if (!kept) return(NULL)
    either <- design == "either"
    c1 <- pkg$.detectCount(n1, limit)
    c2 <- pkg$.detectCount(n2, limit)
    p_hat <- pkg$.pairMLE(x1, n1, x2, n2, rho, c1, c2, either, limit)
    data.frame(design = design,
               ours = pkg$.pairPValue(x1, n1, x2, n2, p_hat, rho, limit,
                                      either),
               theirs = their_p_value(x1, n1, x2, n2, p_hat, rho, limit,
                                      either))
}))
for (d in c("none", "both", "either")) {
    k <- cases[cases$design == d, ]
    label <- c(none = "no limit", both = "limit, both report",
               either = "limit, one may be silent")[[d]]
    record(paste0("pairs compared, ", label), nrow(k))
    record(paste0("largest absolute difference of p-values, ", label),
           max(abs(k$ours - k$theirs)))
    record(paste0("largest relative difference of p-values, ", label),
           max(abs(k$ours / k$theirs - 1)))
    record(paste0("smallest p-value among them, ", label), min(k$theirs))
}

## ---- 4. How small a p-value is resolved ------------------------------------------------

## Pairs whose replicates are far apart, so that the p-value is very
## small. The sum over every pair of counts adds nothing but positive
## terms and keeps its relative accuracy however small it is; the package
## takes some probabilities as differences from 1, which holds a p-value
## to an absolute accuracy only.
set.seed(SEED + 2L)
far <- do.call(rbind, lapply(seq_len(600), function(i) {
    n1 <- round(exp(stats::runif(1, log(100), log(400))))
    n2 <- round(exp(stats::runif(1, log(100), log(400))))
    rho <- exp(stats::runif(1, log(1e-3), log(0.02)))
    design <- sample(c("none", "both"), 1)
    limit <- if (design == "none") 0 else 0.05
    p1 <- stats::runif(1, 0.06, 0.2)
    p2 <- min(0.9, p1 * exp(stats::runif(1, log(1.5), log(6))))
    x1 <- max(pkg$.detectCount(n1, 0.05), stats::rbinom(1, n1, p1))
    x2 <- max(pkg$.detectCount(n2, 0.05), stats::rbinom(1, n2, p2))
    c1 <- pkg$.detectCount(n1, limit)
    c2 <- pkg$.detectCount(n2, limit)
    p_hat <- pkg$.pairMLE(x1, n1, x2, n2, rho, c1, c2, FALSE, limit)
    data.frame(
        ours = pkg$.pairPValue(x1, n1, x2, n2, p_hat, rho, limit, FALSE),
        theirs = their_p_value(x1, n1, x2, n2, p_hat, rho, limit, FALSE))
}))
resolved <- far$theirs >= 1e-12
record("far-apart pairs compared", nrow(far))
record("of them with a p-value of at least 1e-12", sum(resolved))
record("largest relative difference among those",
       max(abs(far$ours[resolved] / far$theirs[resolved] - 1)))
record("of them with a p-value below 1e-12", sum(!resolved))
record("smallest p-value by the full sum among those",
       min(far$theirs[!resolved]))
record("largest absolute difference among those",
       max(abs(far$ours[!resolved] - far$theirs[!resolved])))
record("largest p-value the package gives among those",
       max(far$ours[!resolved]))
record("of them given as exactly 0 by the package",
       sum(far$ours[!resolved] == 0))

utils::write.csv(do.call(rbind, values),
                 file.path(VALUES, "reference_values.csv"), row.names = FALSE)
writeLines(c(
    "script: inst/scripts/check_against_rmutil.R",
    paste("seed:", SEED),
    paste("rmutil:", as.character(utils::packageVersion("rmutil"))),
    "", capture.output(sessionInfo())),
    file.path(VALUES, "reference_session.txt"))
print(do.call(rbind, values), row.names = FALSE, right = FALSE)
message("Values written to ", VALUES)
