#!/usr/bin/env Rscript
## benchmark_concordance.R
##
## Simulation benchmark of the three ways the package can judge whether two
## technical replicates of a call agree: a fixed tolerance on the frequency
## difference, a binomial test at the two read depths, and a beta-binomial
## test that allows the replicates more spread than their depths explain.
## Every pair is simulated with known truth, and every p-value comes from
## the exported functions, calcReplicateConcordance() and
## estimateOverdispersion(), as a user would call them.
##
## Parts
##   A  Calibration under the null: both replicates sample one frequency.
##      Rejection rates at nominal 0.01, 0.05 and 0.10 over a grid of read
##      depth and frequency, for the three criteria, without and with a
##      detection limit.
##   B  The overdispersion estimated from each data set, as the default
##      rule does: bias and interval coverage of the estimate, and the
##      error rates of the test that uses it, with and without discordant
##      pairs among the data.
##   C  Discrimination: genuine variants against artefacts that the two
##      replicates do not share. ROC curves, overall and by frequency and
##      by depth.
##   D  Calls reported by one replicate only: what each way of reading the
##      silent replicate does to genuine variants and to the estimate of
##      the overdispersion.
##   E  Sensitivity of the test to the overdispersion it is given.
##
## Run from the package root of a clone:
##   Rscript inst/scripts/benchmark_concordance.R
##   Rscript inst/scripts/benchmark_concordance.R --quick       smoke test
##   Rscript inst/scripts/benchmark_concordance.R --workers=32
##   Rscript inst/scripts/benchmark_concordance.R --parts=A,C
##
## Outputs, in inst/scripts/concordance_benchmark and not in the built
## package:
##   benchmark_values/sim_*.csv        every table and number that
##                                     benchmark_results.md quotes
##   benchmark_values/sim_session.txt  hardware, settings, run time and
##                                     sessionInfo()
##   figures/sim_*.png                 figures (300 dpi); the vector copies
##                                     beside them are not tracked
##
## Every task draws from its own seed, so the results do not depend on the
## number of workers or on which worker runs which task.

suppressPackageStartupMessages(library(parallel))
if (!file.exists("DESCRIPTION") ||
    read.dcf("DESCRIPTION", fields = "Package")[1, 1] !=
        "WithinHostExperiment")
    stop("Run this script from the WithinHostExperiment package root.")

args <- commandArgs(trailingOnly = TRUE)
quick <- "--quick" %in% args
arg_value <- function(name, default) {
    hit <- grep(paste0("^--", name, "="), args, value = TRUE)
    if (length(hit)) sub("^[^=]*=", "", hit[1L]) else default
}
workers <- as.integer(arg_value(
    "workers", max(1L, min(detectCores(logical = FALSE) - 2L, 80L))))
parts <- strsplit(arg_value("parts", "A,B,C,D,E"), ",")[[1L]]
unknown <- setdiff(args, c("--quick", grep("^--(workers|parts)=", args,
                                           value = TRUE)))
if (length(unknown))
    stop("Unknown argument(s): ", paste(unknown, collapse = " "))

ROOT <- normalizePath(".")
BENCH <- file.path("inst", "scripts", "concordance_benchmark")
VALUES <- file.path(BENCH, "benchmark_values")
FIGDIR <- file.path(BENCH, "figures")
dir.create(VALUES, showWarnings = FALSE, recursive = TRUE)
dir.create(FIGDIR, showWarnings = FALSE, recursive = TRUE)
## a smoke test must not overwrite the results of a full run
tag <- if (quick) "quick_" else "sim_"

SEED <- 20261128L
LIMIT <- 0.02                      # the detection limit where one applies
ALPHA <- c(0.01, 0.05, 0.10)
scale <- if (quick) 0.1 else 1     # share of the full replicate numbers
started <- Sys.time()

## ---- Simulation primitives ------------------------------------------------

## Everything a worker needs is defined in this environment and shipped to it
sim <- new.env()

## A count at depth n and frequency p with overdispersion rho
sim$r_count <- function(n, p, rho) {
    if (rho > 0) {
        k <- (1 - rho) / rho
        p <- stats::rbeta(length(p), p * k, (1 - p) * k)
    }
    stats::rbinom(length(p), n, p)
}

## A WithinHostExperiment holding simulated pairs, one site per pair. With
## 'group' every sample has its two replicates in two columns of its own;
## without it all pairs are two replicates of one sample. A count of NA is
## a replicate that reported nothing; its depth stays on record unless
## 'hide_depth' removes it, as a caller's table would.
sim$make_whe <- function(x1, n1, x2, n2, group = NULL, hide_depth = FALSE) {
    n <- length(x1)
    if (is.null(group)) group <- rep("s1", n)
    groups <- unique(group)
    col <- match(group, groups)
    alt <- depth <- matrix(NA_real_, n, 2L * length(groups))
    alt[cbind(seq_len(n), 2L * col - 1L)] <- x1
    alt[cbind(seq_len(n), 2L * col)] <- x2
    depth[cbind(seq_len(n), 2L * col - 1L)] <- n1
    depth[cbind(seq_len(n), 2L * col)] <- n2
    if (hide_depth) depth[is.na(alt)] <- NA
    ids <- paste0(rep(groups, each = 2L), "_", 1:2)
    colnames(alt) <- colnames(depth) <- ids
    WithinHostExperiment(
        assays = list(altFreq = alt / depth, altCount = alt,
                      totalDepth = depth),
        rowRanges = GenomicRanges::GRanges(
            "sim", IRanges::IRanges(seq_len(n), width = 1)),
        colData = S4Vectors::DataFrame(sample_id = ids,
            replicate_group = rep(groups, each = 2L), row.names = ids))
}

## p-values of the pairs of a simulated object, in the order of its sites
sim$p_values <- function(whe, rho, limit, both) {
    tab <- calcReplicateConcordance(
        whe, overdispersion = rho,
        detectionLimit = if (limit > 0) limit else NA_real_,
        requireBothDetected = both)
    p <- rep(NA_real_, nrow(whe))
    p[tab$site] <- tab$p_value
    p
}

## Applies a design to simulated counts: which pairs the data would hold,
## and which replicates are silent. "none": no limit, every pair with an
## alternative read. "both": only pairs both replicates report. "either":
## pairs at least one replicate reports, the other then silent.
sim$apply_design <- function(x1, n1, x2, n2, design, limit) {
    if (design == "none")
        return(list(keep = (x1 + x2) > 0, x1 = x1, x2 = x2))
    r1 <- x1 >= ceiling(n1 * limit - 1e-9)
    r2 <- x2 >= ceiling(n2 * limit - 1e-9)
    keep <- if (design == "both") r1 & r2 else r1 | r2
    x1[!r1] <- NA
    x2[!r2] <- NA
    list(keep = keep, x1 = x1, x2 = x2)
}

## Thresholds at which the distribution of p-values is tabulated: a
## logarithmic stretch for the tail, a linear one above it, and the nominal
## levels themselves, so that a rate reported at a level is the rate at
## that level and not at the nearest threshold
sim$p_grid <- sort(unique(round(c(10^seq(-6, -2, by = 0.25),
                                  seq(0.02, 1, by = 0.02), ALPHA), 10)))

## ---- Part A: calibration under the null -------------------------------------

## The pairs of one chunk of one cell of the grid, drawn from the chunk's
## seed until the design has kept as many as the chunk holds or
## 'max_draw' pairs have been drawn. check_against_deepsnv.R draws its
## pairs with this function too.
sim$draw_A <- function(task) {
    set.seed(task$seed)
    lim <- if (task$design == "none") 0 else task$limit
    x1 <- x2 <- numeric(0)
    drawn <- 0
    while (length(x1) < task$size && drawn < task$max_draw) {
        m <- task$size * 4L
        a <- sim$r_count(task$n1, rep(task$p, m), task$rho)
        b <- sim$r_count(task$n2, rep(task$p, m), task$rho)
        d <- sim$apply_design(a, task$n1, b, task$n2, task$design, lim)
        x1 <- c(x1, d$x1[d$keep])
        x2 <- c(x2, d$x2[d$keep])
        drawn <- drawn + m
    }
    keep <- seq_len(min(length(x1), task$size))
    list(x1 = x1[keep], x2 = x2[keep], drawn = drawn, limit = lim)
}

## One chunk of one cell of the grid: counts of p-values at or below each
## threshold, and of fixed-tolerance flags, among the pairs kept
sim$task_A <- function(task) {
    pairs <- sim$draw_A(task)
    x1 <- pairs$x1
    x2 <- pairs$x2
    lim <- pairs$limit
    out <- list(cell = task$cell, kept = length(x1), drawn = pairs$drawn)
    if (!length(x1)) return(out)
    n1 <- rep(task$n1, length(x1))
    n2 <- rep(task$n2, length(x1))
    whe <- sim$make_whe(x1, n1, x2, n2)
    both <- task$design != "either"
    count <- function(p) vapply(sim$p_grid, function(t)
        sum(p <= t, na.rm = TRUE), numeric(1))
    p_bin <- sim$p_values(whe, 0, lim, both)
    out$binomial <- count(p_bin)
    out$betabinom <- if (task$rho > 0)
        count(sim$p_values(whe, task$rho, lim, both)) else out$binomial
    out$tested <- sum(!is.na(p_bin))
    ## the fixed rule on the same pairs: a silent replicate fails
    ## requireBothDetected, as the package's default rule has it
    d <- abs(x1 / n1 - x2 / n2)
    out$one_only <- sum(is.na(d))
    out$fixed2 <- sum(d > 0.02 + 1e-9, na.rm = TRUE)
    out$fixed5 <- sum(d > 0.05 + 1e-9, na.rm = TRUE)
    out
}

## ---- Part B: overdispersion estimated from the data ---------------------------

## Bands of depth (harmonic mean of the two replicates) and of frequency in
## which the rejections of a data set are counted. The depths of a data
## set are drawn around 1,500, and the bands hold about a sixth, a third,
## a third and a sixth of its pairs.
sim$grid_depth <- c(200, 1000, 1500, 2200, 10000)
sim$grid_freq <- c(0.01, 0.02, 0.05, 0.1, 0.2, 0.5)

## One data set of about 150 pairs in 60 samples. A share 'contam' of the
## pairs is discordant: "unrelated" gives each replicate a frequency of its
## own, "shifted" multiplies or divides one replicate's frequency by 2.5.
## With rho_spread > 1 every sample has its own overdispersion, spread
## log-uniformly around rho by that factor either way.
sim$dataset <- function(rho, design, contam, kind, limit, rho_spread = 1,
                        n_groups = 60L) {
    lim <- if (design == "none") 0 else limit
    rows <- vector("list", n_groups)
    for (g in seq_len(n_groups)) {
        want <- 1L + stats::rpois(1L, 1.5)
        rho_g <- rho * exp(stats::runif(1L, -log(rho_spread),
                                        log(rho_spread)))
        got <- NULL
        while (is.null(got) || nrow(got) < want) {
            m <- 4L * want
            n1 <- pmin(10000, pmax(200, round(exp(stats::rnorm(m,
                log(1500), 0.6)))))
            n2 <- pmin(10000, pmax(200, round(exp(stats::rnorm(m,
                log(1500), 0.6)))))
            p1 <- exp(stats::runif(m, log(0.01), log(0.5)))
            bad <- stats::runif(m) < contam
            p2 <- p1
            if (kind == "unrelated") {
                p2[bad] <- exp(stats::runif(sum(bad), log(0.01), log(0.5)))
            } else {
                p2[bad] <- pmin(0.95, p1[bad] * 2.5^sample(c(-1, 1),
                    sum(bad), replace = TRUE))
            }
            x1 <- sim$r_count(n1, p1, rho_g)
            x2 <- sim$r_count(n2, p2, rho_g)
            d <- sim$apply_design(x1, n1, x2, n2, design, lim)
            new <- data.frame(group = paste0("s", g), x1 = d$x1, n1 = n1,
                              x2 = d$x2, n2 = n2, bad = bad, rho = rho_g,
                              p = p1)[d$keep, , drop = FALSE]
            got <- rbind(got, new)
        }
        rows[[g]] <- got[seq_len(want), , drop = FALSE]
    }
    do.call(rbind, rows)
}

sim$task_B <- function(task) {
    set.seed(task$seed)
    lim <- if (task$design == "none") 0 else task$limit
    both <- task$design != "either"
    limit_arg <- if (lim > 0) lim else NA_real_
    d <- sim$dataset(task$rho, task$design, task$contam, task$kind,
                     task$limit, task$rho_spread)
    whe <- sim$make_whe(d$x1, d$n1, d$x2, d$n2, d$group)
    t0 <- Sys.time()
    rob <- estimateOverdispersion(whe, method = "robust",
        detectionLimit = limit_arg, requireBothDetected = both,
        nBoot = task$n_boot)
    lik <- estimateOverdispersion(whe, method = "likelihood",
        detectionLimit = limit_arg, requireBothDetected = both,
        nBoot = task$n_boot)
    secs <- as.numeric(Sys.time() - t0, units = "secs")
    out <- data.frame(
        scenario = task$scenario, n_pairs = nrow(d), n_bad = sum(d$bad),
        robust = rob$overdispersion, robust_lower = rob$lower,
        robust_upper = rob$upper, share = rob$unrelated_share,
        likelihood = lik$overdispersion, likelihood_lower = lik$lower,
        likelihood_upper = lik$upper, seconds = secs)
    ## the test with the robust estimate, as the default rule runs it, and
    ## the two simpler criteria on the same pairs
    p_bb <- sim$p_values(whe, rob$overdispersion, lim, both)
    p_bin <- sim$p_values(whe, 0, lim, both)
    gap <- abs(d$x1 / d$n1 - d$x2 / d$n2)
    for (a in c(0.01, 0.05, 0.10)) {
        tagname <- sub("0\\.", "", sprintf("%.2f", a))
        out[[paste0("bb_null_", tagname)]] <-
            sum(p_bb[!d$bad] <= a, na.rm = TRUE)
        out[[paste0("bin_null_", tagname)]] <-
            sum(p_bin[!d$bad] <= a, na.rm = TRUE)
    }
    out$null_tested <- sum(!is.na(p_bb[!d$bad]))
    out$bad_tested <- sum(!is.na(p_bb[d$bad]))
    ## decisions at a false discovery rate of 5%
    decide <- function(p) !is.na(p) & stats::p.adjust(p, "BH") <= 0.05
    for (nm in c("bb", "bin")) {
        hit <- decide(if (nm == "bb") p_bb else p_bin)
        out[[paste0(nm, "_fdr_flag_null")]] <- sum(hit & !d$bad)
        out[[paste0(nm, "_fdr_flag_bad")]] <- sum(hit & d$bad)
    }
    for (tol in c(2, 5)) {
        hit <- !is.na(gap) & gap > tol / 100 + 1e-9
        out[[paste0("fixed", tol, "_flag_null")]] <- sum(hit & !d$bad)
        out[[paste0("fixed", tol, "_flag_bad")]] <- sum(hit & d$bad)
    }
    ## by third of the samples' own overdispersion, when it varies
    if (task$rho_spread > 1) {
        third <- cut(d$rho, stats::quantile(d$rho, c(0, 1 / 3, 2 / 3, 1)),
                     labels = c("low", "middle", "high"),
                     include.lowest = TRUE)
        for (lv in levels(third)) {
            sel <- third == lv & !d$bad
            out[[paste0("bb_null_05_", lv)]] <-
                sum(p_bb[sel] <= 0.05, na.rm = TRUE)
            out[[paste0("null_tested_", lv)]] <- sum(!is.na(p_bb[sel]))
        }
    }
    ## the concordant pairs tested and rejected at 0.05 in each band of
    ## depth and frequency: the calibration grid of the test when the
    ## overdispersion is estimated from the data set it is applied to
    db <- findInterval(2 / (1 / d$n1 + 1 / d$n2), sim$grid_depth,
                       rightmost.closed = TRUE, all.inside = TRUE)
    fb <- findInterval(d$p, sim$grid_freq, rightmost.closed = TRUE,
                       all.inside = TRUE)
    for (i in seq_len(length(sim$grid_depth) - 1L)) {
        for (j in seq_len(length(sim$grid_freq) - 1L)) {
            sel <- db == i & fb == j & !d$bad & !is.na(p_bb)
            out[[sprintf("grid_tested_%d_%d", i, j)]] <- sum(sel)
            out[[sprintf("grid_reject_%d_%d", i, j)]] <-
                sum(p_bb[sel] <= 0.05)
        }
    }
    out
}

## ---- Part C: discrimination ---------------------------------------------------

## Pairs of three kinds at depths drawn log-uniformly from 100 to 10,000:
## genuine variants (one frequency, 60%), artefacts in one library only
## (the other replicate at the sequencing error rate, 20%) and artefacts at
## unrelated frequencies in the two libraries (20%). Kept when at least one
## replicate reaches the limit.
sim$task_C <- function(task) {
    set.seed(task$seed)
    lim <- task$limit
    m <- task$size
    n1 <- round(exp(stats::runif(m, log(100), log(10000))))
    n2 <- round(exp(stats::runif(m, log(100), log(10000))))
    kind <- sample(c("genuine", "one_library", "unrelated"), m,
                   replace = TRUE, prob = c(0.6, 0.2, 0.2))
    p1 <- p2 <- exp(stats::runif(m, log(0.01), log(0.5)))
    art <- kind != "genuine"
    q <- exp(stats::runif(m, log(0.01), log(0.2)))
    p1[art] <- q[art]
    p2[kind == "unrelated"] <- exp(stats::runif(sum(kind == "unrelated"),
                                                log(0.01), log(0.2)))
    p2[kind == "one_library"] <- task$error
    swap <- art & stats::runif(m) < 0.5
    tmp <- p1[swap]
    p1[swap] <- p2[swap]
    p2[swap] <- tmp
    x1 <- sim$r_count(n1, p1, task$rho)
    x2 <- sim$r_count(n2, p2, task$rho)
    d <- sim$apply_design(x1, n1, x2, n2, "either", lim)
    k <- d$keep
    x1 <- d$x1[k]; x2 <- d$x2[k]; n1 <- n1[k]; n2 <- n2[k]; kind <- kind[k]
    f1 <- x1 / n1
    f2 <- x2 / n2
    one <- is.na(f1) | is.na(f2)
    whe <- sim$make_whe(x1, n1, x2, n2)
    out <- data.frame(
        error = task$error, kind = kind, one_only = one,
        top = pmax(f1, f2, na.rm = TRUE),
        depth = 2 / (1 / n1 + 1 / n2),
        ## the fixed difference with the silent replicate read three ways:
        ## as a failure, as a frequency of 0, and as nothing to compare
        fixed_fail = ifelse(one, Inf, abs(f1 - f2)),
        fixed_zero = ifelse(one, pmax(f1, f2, na.rm = TRUE), abs(f1 - f2)),
        fixed_skip = ifelse(one, -Inf, abs(f1 - f2)),
        binomial = -log10(pmax(sim$p_values(whe, 0, lim, FALSE), 1e-300)),
        betabinom = -log10(pmax(sim$p_values(whe, task$rho, lim, FALSE),
                                1e-300)),
        betabinom_low = -log10(pmax(sim$p_values(whe, task$rho / 3, lim,
                                                 FALSE), 1e-300)),
        betabinom_high = -log10(pmax(sim$p_values(whe, task$rho * 3, lim,
                                                  FALSE), 1e-300)))
    ## the model with requireBothDetected: a silent replicate fails
    p_both <- sim$p_values(whe, task$rho, lim, TRUE)
    out$betabinom_fail <- ifelse(one, Inf, -log10(pmax(p_both, 1e-300)))
    out
}

## ---- Part D: calls reported by one replicate only -----------------------------

## Genuine variants at one frequency, at depths within a factor of two of
## 'n', kept when at least one replicate reaches the limit: how many are
## reported by one replicate only, and how many each reading of the silent
## replicate would flag
sim$task_D <- function(task) {
    set.seed(task$seed)
    lim <- task$limit
    x1 <- x2 <- n1 <- n2 <- numeric(0)
    drawn <- 0
    while (length(x1) < task$size && drawn < task$size * 4000L) {
        m <- task$size * 4L
        na <- round(task$n * exp(stats::runif(m, -log(2), log(2))))
        nb <- round(task$n * exp(stats::runif(m, -log(2), log(2))))
        a <- sim$r_count(na, rep(task$p, m), task$rho)
        b <- sim$r_count(nb, rep(task$p, m), task$rho)
        d <- sim$apply_design(a, na, b, nb, "either", lim)
        x1 <- c(x1, d$x1[d$keep])
        x2 <- c(x2, d$x2[d$keep])
        n1 <- c(n1, na[d$keep])
        n2 <- c(n2, nb[d$keep])
        drawn <- drawn + m
    }
    keep <- seq_len(min(length(x1), task$size))
    empty <- data.frame(
        cell = task$cell, one_only = 0, kept = 0, fail_rule = 0,
        zero_fixed2 = 0,
        zero_fixed5 = 0, zero_model = 0, censored = 0,
        censored_depth_unknown = 0, both_n = 0, both_censored = 0)
    if (!length(keep)) return(empty)
    x1 <- x1[keep]; x2 <- x2[keep]; n1 <- n1[keep]; n2 <- n2[keep]
    one <- is.na(x1) | is.na(x2)
    top <- pmax(x1 / n1, x2 / n2, na.rm = TRUE)
    whe <- sim$make_whe(x1, n1, x2, n2)
    ## the silent replicate's depth withheld, as in a caller's table: the
    ## median depth of the sample's own calls then stands in for it
    hidden <- sim$make_whe(x1, n1, x2, n2, hide_depth = TRUE)
    zero <- sim$make_whe(ifelse(is.na(x1), 0, x1), n1,
                         ifelse(is.na(x2), 0, x2), n2)
    p_cens <- sim$p_values(whe, task$rho, lim, FALSE)
    p_hidden <- sim$p_values(hidden, task$rho, lim, FALSE)
    p_zero <- sim$p_values(zero, task$rho, 0, TRUE)
    data.frame(
        cell = task$cell, one_only = sum(one), kept = length(keep),
        ## the intersection rule flags every one of them
        fail_rule = sum(one),
        zero_fixed2 = sum(one & top > 0.02 + 1e-9),
        zero_fixed5 = sum(one & top > 0.05 + 1e-9),
        zero_model = sum(one & p_zero <= 0.05),
        censored = sum(one & p_cens <= 0.05),
        censored_depth_unknown = sum(one & p_hidden <= 0.05),
        ## the same test on the pairs both replicates report
        both_n = sum(!one),
        both_censored = sum(!one & p_cens <= 0.05))
}

## The overdispersion estimated from one data set of the "either" design
## under four readings of the silent replicates
sim$task_D2 <- function(task) {
    set.seed(task$seed)
    d <- sim$dataset(task$rho, "either", 0, "unrelated", task$limit)
    one <- is.na(d$x1) | is.na(d$x2)
    est <- function(whe, limit, both)
        estimateOverdispersion(whe, method = "likelihood",
            detectionLimit = limit, requireBothDetected = both,
            nBoot = 0L)$overdispersion
    full <- sim$make_whe(d$x1, d$n1, d$x2, d$n2, d$group)
    b <- d[!one, ]
    reported <- sim$make_whe(b$x1, b$n1, b$x2, b$n2, b$group)
    zero <- sim$make_whe(ifelse(is.na(d$x1), 0, d$x1), d$n1,
                         ifelse(is.na(d$x2), 0, d$x2), d$n2, d$group)
    data.frame(
        rho = task$rho, n_pairs = nrow(d), n_one = sum(one),
        ## silent replicates as counts below the limit
        censored = est(full, task$limit, FALSE),
        ## pairs with a silent replicate dropped, the selection modelled
        dropped_modelled = est(reported, task$limit, TRUE),
        ## dropped, and the selection ignored
        dropped_ignored = est(reported, NA_real_, TRUE),
        ## silent replicates read as counts of 0
        as_zero = est(zero, NA_real_, TRUE))
}

## ---- Part E: sensitivity to the overdispersion --------------------------------

## Genuine pairs and pairs whose second replicate has 1.6 times the
## frequency, tested with an overdispersion that is 'factor' times the one
## they were drawn with (0 for the binomial test)
sim$task_E <- function(task) {
    set.seed(task$seed)
    m <- task$size
    n <- rep(task$n, m)
    x1 <- sim$r_count(n, rep(task$p, m), task$rho)
    whe0 <- sim$make_whe(x1, n, sim$r_count(n, rep(task$p, m), task$rho), n)
    whe1 <- sim$make_whe(x1, n,
                         sim$r_count(n, rep(task$p * 1.6, m), task$rho), n)
    do.call(rbind, lapply(task$factors, function(f) data.frame(
        cell = task$cell, factor = f, tested = m,
        null_05 = sum(sim$p_values(whe0, task$rho * f, 0, TRUE) <= 0.05,
                      na.rm = TRUE),
        shifted_05 = sum(sim$p_values(whe1, task$rho * f, 0, TRUE) <= 0.05,
                         na.rm = TRUE))))
}

## ---- The cluster ----------------------------------------------------------------

message("Starting ", workers, " workers")
cl <- makeCluster(workers)
on.exit(stopCluster(cl), add = TRUE)
clusterExport(cl, c("sim", "ROOT"))
invisible(clusterEvalQ(cl, {
    suppressPackageStartupMessages(pkgload::load_all(ROOT, quiet = TRUE))
    NULL
}))
run <- function(tasks, fun) {
    t0 <- Sys.time()
    ## named 'part' because an argument 'f' would partially match the 'fun'
    ## of parLapplyLB()
    res <- parLapplyLB(cl, tasks, function(task, part) sim[[part]](task),
                       part = fun, chunk.size = 1L)
    message(sprintf("  %s: %d tasks in %.1f min", fun, length(tasks),
                    as.numeric(Sys.time() - t0, units = "mins")))
    res
}
save_csv <- function(x, name)
    utils::write.csv(x, file.path(VALUES, paste0(tag, name, ".csv")),
                     row.names = FALSE)
timing <- list()

## ---- Run part A ---------------------------------------------------------------

if ("A" %in% parts) {
    message("Part A: calibration under the null")
    cells <- rbind(
        expand.grid(n1 = c(100, 300, 1000, 3000, 10000),
                    p = c(0.01, 0.02, 0.05, 0.1, 0.2, 0.5),
                    rho = c(0, 0.003),
                    design = c("none", "both", "either"),
                    stringsAsFactors = FALSE),
        ## unequal depths, tenfold apart
        expand.grid(n1 = 300, p = c(0.05, 0.2), rho = c(0, 0.003),
                    design = "none", stringsAsFactors = FALSE))
    cells$n2 <- cells$n1
    unequal <- (nrow(cells) - 3L):nrow(cells)
    cells$n2[unequal] <- 3000
    cells$cell <- seq_len(nrow(cells))
    per_cell <- round(20000 * scale)
    chunk <- 500L
    tasks <- unlist(lapply(seq_len(nrow(cells)), function(i)
        lapply(seq_len(ceiling(per_cell / chunk)), function(j) c(
            as.list(cells[i, ]),
            list(size = chunk, max_draw = chunk * 2000L, limit = LIMIT,
                 seed = SEED + 100000L * i + j)))), recursive = FALSE)
    t0 <- Sys.time()
    res <- run(tasks, "task_A")
    timing$A <- as.numeric(Sys.time() - t0, units = "mins")
    ## sums over the chunks of each cell: of a count, and of the counts at
    ## every threshold
    by_cell <- split(res, vapply(res, `[[`, numeric(1), "cell"))
    by_cell <- by_cell[as.character(cells$cell)]
    total <- function(field, len = 1L) {
        m <- vapply(by_cell, function(chunks) {
            v <- Filter(Negate(is.null), lapply(chunks, `[[`, field))
            if (length(v)) Reduce(`+`, v) else numeric(len)
        }, numeric(len))
        if (len == 1L) unname(m) else unname(t(m))
    }
    for (field in c("kept", "drawn", "tested", "one_only", "fixed2",
                    "fixed5"))
        cells[[field]] <- total(field)
    ecdf_bin <- total("binomial", length(sim$p_grid))
    ecdf_bb <- total("betabinom", length(sim$p_grid))
    at <- function(m, a) {
        col <- which(abs(sim$p_grid - a) < 1e-12)
        if (length(col) != 1L)
            stop("The level ", a, " is not one of the thresholds counted.")
        m[, col]
    }
    for (a in ALPHA) {
        nm <- sub("0\\.", "", sprintf("%.2f", a))
        cells[[paste0("binomial_", nm)]] <- at(ecdf_bin, a) / cells$tested
        cells[[paste0("betabinom_", nm)]] <- at(ecdf_bb, a) / cells$tested
    }
    ## the fixed rule flags a pair it cannot compare, as the default has it
    cells$fixed2_rate <- (cells$fixed2 + cells$one_only) / cells$kept
    cells$fixed5_rate <- (cells$fixed5 + cells$one_only) / cells$kept
    cells$one_only_rate <- cells$one_only / cells$kept
    ## a cell is reported when it reached its number of pairs
    cells$filled <- cells$kept >= per_cell
    save_csv(cells, "calibration_grid")
    ## the distribution of p-values, pooled over the filled cells of each
    ## design and overdispersion
    key <- paste(cells$design, cells$rho)
    pooled <- do.call(rbind, lapply(unique(key), function(k) {
        sel <- key == k & cells$filled
        data.frame(design = cells$design[which(key == k)[1L]],
                   rho = cells$rho[which(key == k)[1L]],
                   threshold = sim$p_grid,
                   binomial = colSums(ecdf_bin[sel, , drop = FALSE]) /
                       sum(cells$tested[sel]),
                   betabinom = colSums(ecdf_bb[sel, , drop = FALSE]) /
                       sum(cells$tested[sel]))
    }))
    save_csv(pooled, "calibration_pvalue_ecdf")
}

## ---- Run part B ---------------------------------------------------------------

if ("B" %in% parts) {
    message("Part B: overdispersion estimated from the data")
    scen <- rbind(
        expand.grid(rho = c(0, 0.001, 0.003, 0.01),
                    design = c("none", "both", "either"),
                    contam = 0, kind = "unrelated", rho_spread = 1,
                    stringsAsFactors = FALSE),
        expand.grid(rho = c(0.001, 0.003, 0.01),
                    design = c("none", "both", "either"),
                    contam = 0.15, kind = c("unrelated", "shifted"),
                    rho_spread = 1, stringsAsFactors = FALSE),
        ## every sample with an overdispersion of its own, tenfold either
        ## way around 0.003
        expand.grid(rho = 0.003, design = c("none", "both"), contam = 0,
                    kind = "unrelated", rho_spread = 10,
                    stringsAsFactors = FALSE))
    scen$scenario <- seq_len(nrow(scen))
    n_ds <- round(200 * scale)
    tasks <- unlist(lapply(seq_len(nrow(scen)), function(i)
        lapply(seq_len(n_ds), function(j) c(
            as.list(scen[i, ]),
            list(limit = LIMIT, n_boot = 200L,
                 seed = SEED + 5000000L + 10000L * i + j)))),
        recursive = FALSE)
    t0 <- Sys.time()
    res <- run(tasks, "task_B")
    timing$B <- as.numeric(Sys.time() - t0, units = "mins")
    cols <- unique(unlist(lapply(res, names)))
    res <- do.call(rbind, lapply(res, function(r) {
        r[setdiff(cols, names(r))] <- NA
        r[cols]
    }))
    res <- merge(scen, res, by = "scenario")
    ## the grid of depth and frequency, summed over the data sets of each
    ## scenario; its counts are then dropped from the table of data sets
    bands <- expand.grid(i = seq_len(length(sim$grid_depth) - 1L),
                         j = seq_len(length(sim$grid_freq) - 1L))
    grid <- do.call(rbind, lapply(split(res, res$scenario), function(r) {
        total <- function(what) vapply(seq_len(nrow(bands)), function(k)
            sum(r[[sprintf("grid_%s_%d_%d", what, bands$i[k],
                           bands$j[k])]]), numeric(1))
        data.frame(
            r[rep(1L, nrow(bands)), c("scenario", "rho", "design", "contam",
                                      "kind", "rho_spread")],
            depth_from = sim$grid_depth[bands$i],
            depth_to = sim$grid_depth[bands$i + 1L],
            freq_from = sim$grid_freq[bands$j],
            freq_to = sim$grid_freq[bands$j + 1L],
            tested = total("tested"), rejected = total("reject"),
            row.names = NULL)
    }))
    grid$rate_05 <- grid$rejected / grid$tested
    save_csv(grid, "estimate_calibration_grid")
    res <- res[!grepl("^grid_", names(res))]
    save_csv(res, "estimate_datasets")
    q <- function(x, pr) unname(stats::quantile(x, pr, na.rm = TRUE))
    summ <- do.call(rbind, lapply(split(res, res$scenario), function(r) {
        truth <- r$rho[1L]
        cover <- function(lo, hi) mean(lo <= truth & truth <= hi)
        rate <- function(num, den) sum(r[[num]]) / sum(r[[den]])
        data.frame(
            r[1L, c("scenario", "rho", "design", "contam", "kind",
                    "rho_spread")],
            datasets = nrow(r), pairs = round(mean(r$n_pairs)),
            robust_median = q(r$robust, 0.5),
            robust_q10 = q(r$robust, 0.1), robust_q90 = q(r$robust, 0.9),
            robust_cover = cover(r$robust_lower, r$robust_upper),
            share_mean = mean(r$share),
            likelihood_median = q(r$likelihood, 0.5),
            likelihood_q10 = q(r$likelihood, 0.1),
            likelihood_q90 = q(r$likelihood, 0.9),
            likelihood_cover = cover(r$likelihood_lower,
                                     r$likelihood_upper),
            bb_null_01 = rate("bb_null_01", "null_tested"),
            bb_null_05 = rate("bb_null_05", "null_tested"),
            bb_null_10 = rate("bb_null_10", "null_tested"),
            bin_null_05 = rate("bin_null_05", "null_tested"),
            ## at a false discovery rate of 5%: the share of the flags
            ## that fall on concordant pairs, and the share of the
            ## discordant pairs flagged
            bb_flags_per_dataset = mean(r$bb_fdr_flag_null +
                                            r$bb_fdr_flag_bad),
            bin_flags_per_dataset = mean(r$bin_fdr_flag_null +
                                             r$bin_fdr_flag_bad),
            fixed2_flags_per_dataset = mean(r$fixed2_flag_null +
                                                r$fixed2_flag_bad),
            fixed5_flags_per_dataset = mean(r$fixed5_flag_null +
                                                r$fixed5_flag_bad),
            bb_fdp = sum(r$bb_fdr_flag_null) /
                max(1, sum(r$bb_fdr_flag_null + r$bb_fdr_flag_bad)),
            bb_power = sum(r$bb_fdr_flag_bad) / max(1, sum(r$bad_tested)),
            bin_fdp = sum(r$bin_fdr_flag_null) /
                max(1, sum(r$bin_fdr_flag_null + r$bin_fdr_flag_bad)),
            bin_power = sum(r$bin_fdr_flag_bad) / max(1, sum(r$bad_tested)),
            fixed2_fdp = sum(r$fixed2_flag_null) /
                max(1, sum(r$fixed2_flag_null + r$fixed2_flag_bad)),
            fixed2_power = sum(r$fixed2_flag_bad) /
                max(1, sum(r$bad_tested)),
            fixed2_null_rate = sum(r$fixed2_flag_null) /
                sum(r$null_tested),
            fixed5_fdp = sum(r$fixed5_flag_null) /
                max(1, sum(r$fixed5_flag_null + r$fixed5_flag_bad)),
            fixed5_power = sum(r$fixed5_flag_bad) /
                max(1, sum(r$bad_tested)),
            fixed5_null_rate = sum(r$fixed5_flag_null) /
                sum(r$null_tested),
            seconds_median = q(r$seconds, 0.5))
    }))
    save_csv(summ, "estimate_summary")
    spread <- res[res$rho_spread > 1, ]
    if (nrow(spread)) {
        by_third <- do.call(rbind, lapply(split(spread, spread$design),
            function(r) data.frame(
                design = r$design[1L],
                third = c("low", "middle", "high"),
                rate_05 = vapply(c("low", "middle", "high"), function(lv)
                    sum(r[[paste0("bb_null_05_", lv)]]) /
                        sum(r[[paste0("null_tested_", lv)]]), numeric(1)),
                tested = vapply(c("low", "middle", "high"), function(lv)
                    sum(r[[paste0("null_tested_", lv)]]), numeric(1)))))
        save_csv(by_third, "estimate_varying_overdispersion")
    }
}

## ---- Run part C ---------------------------------------------------------------

if ("C" %in% parts) {
    message("Part C: discrimination")
    errs <- c(0.001, 0.003, 0.01)
    n_chunk <- ceiling(600 * scale)
    tasks <- unlist(lapply(seq_along(errs), function(i)
        lapply(seq_len(n_chunk), function(j) list(
            error = errs[i], rho = 0.003, limit = LIMIT, size = 1000L,
            seed = SEED + 9000000L + 10000L * i + j))), recursive = FALSE)
    t0 <- Sys.time()
    roc_data <- do.call(rbind, run(tasks, "task_C"))
    timing$C <- as.numeric(Sys.time() - t0, units = "mins")
    rules <- c("fixed_fail", "fixed_zero", "fixed_skip", "binomial",
               "betabinom", "betabinom_low", "betabinom_high",
               "betabinom_fail")
    ## ROC of one score: artefacts flagged against genuine variants
    ## flagged, as the threshold falls; ties are joined by a straight line
    roc <- function(score, artefact) {
        o <- order(-score)
        s <- score[o]
        a <- artefact[o]
        last <- !duplicated(s, fromLast = TRUE)
        tpr <- cumsum(a)[last] / sum(a)
        fpr <- cumsum(!a)[last] / sum(!a)
        data.frame(fpr = c(0, fpr), tpr = c(0, tpr))
    }
    auc <- function(r) sum(diff(r$fpr) * (r$tpr[-1L] + r$tpr[-nrow(r)]) / 2)
    tpr_at <- function(r, f) stats::approx(r$fpr, r$tpr, f, ties = max)$y
    summarise <- function(d, label) do.call(rbind, lapply(rules,
        function(rule) {
            r <- roc(d[[rule]], d$kind != "genuine")
            data.frame(stratum = label, rule = rule, pairs = nrow(d),
                       genuine = sum(d$kind == "genuine"),
                       artefacts = sum(d$kind != "genuine"),
                       auc = auc(r), tpr_at_01 = tpr_at(r, 0.01),
                       tpr_at_05 = tpr_at(r, 0.05),
                       tpr_at_10 = tpr_at(r, 0.10))
        }))
    f_band <- cut(roc_data$top, c(0.02, 0.05, 0.1, 0.25, 1),
                  include.lowest = TRUE, right = FALSE,
                  labels = c("2-5%", "5-10%", "10-25%", "25% and above"))
    d_band <- cut(roc_data$depth, c(100, 300, 1000, 3000, 10000),
                  include.lowest = TRUE,
                  labels = c("100-300", "300-1,000", "1,000-3,000",
                             "3,000-10,000"))
    roc_summary <- rbind(
        summarise(roc_data, "all"),
        do.call(rbind, lapply(errs, function(e)
            summarise(roc_data[roc_data$error == e, ],
                      paste0("error ", e)))),
        do.call(rbind, lapply(levels(f_band), function(b)
            summarise(roc_data[f_band == b, ], paste0("frequency ", b)))),
        do.call(rbind, lapply(levels(d_band), function(b)
            summarise(roc_data[d_band == b, ], paste0("depth ", b)))),
        do.call(rbind, lapply(c("one_library", "unrelated"), function(k)
            summarise(roc_data[roc_data$kind %in% c("genuine", k), ],
                      paste0("artefact ", k)))))
    save_csv(roc_summary, "roc_summary")
    ## the curves themselves, thinned to at most 400 points each
    curves <- do.call(rbind, lapply(rules, function(rule) {
        r <- roc(roc_data[[rule]], roc_data$kind != "genuine")
        keep <- unique(round(seq(1, nrow(r), length.out = 400)))
        data.frame(rule = rule, r[keep, ])
    }))
    save_csv(curves, "roc_curves")
    ## operating points: what each rule flags at the setting a user would
    ## choose, among genuine variants and among each kind of artefact
    op <- function(flag, label) {
        by_kind <- tapply(flag, roc_data$kind, mean)
        data.frame(rule = label,
                   genuine_flagged = by_kind[["genuine"]],
                   one_library_flagged = by_kind[["one_library"]],
                   unrelated_flagged = by_kind[["unrelated"]],
                   share_of_flags_genuine =
                       sum(flag & roc_data$kind == "genuine") / sum(flag))
    }
    bh <- function(score) {
        p <- 10^(-score)
        !is.na(p) & stats::p.adjust(p, "BH") <= 0.05
    }
    operating <- rbind(
        op(roc_data$fixed_fail > 0.02 + 1e-9,
           "fixed 2 points, silent replicate fails"),
        op(roc_data$fixed_fail > 0.05 + 1e-9,
           "fixed 5 points, silent replicate fails"),
        op(roc_data$fixed_skip > 0.05 + 1e-9,
           "fixed 5 points, silent replicate not compared"),
        op(bh(roc_data$binomial), "binomial, FDR 5%"),
        op(bh(roc_data$betabinom), "beta-binomial, FDR 5%"),
        op(is.infinite(roc_data$betabinom_fail) |
               bh(ifelse(is.infinite(roc_data$betabinom_fail), NA,
                         roc_data$betabinom_fail)),
           "beta-binomial, FDR 5%, silent replicate fails"))
    rownames(operating) <- NULL
    save_csv(operating, "roc_operating_points")
    one_only <- as.data.frame(prop.table(table(kind = roc_data$kind,
        one_only = roc_data$one_only), 1L))
    save_csv(one_only, "roc_one_only_share")
}

## ---- Run part D ---------------------------------------------------------------

if ("D" %in% parts) {
    message("Part D: calls reported by one replicate only")
    cells <- expand.grid(p = c(0.01, 0.015, 0.02, 0.03, 0.05, 0.1),
                         n = c(1000, 3000), rho = c(0, 0.003),
                         stringsAsFactors = FALSE)
    cells$cell <- seq_len(nrow(cells))
    n_chunk <- ceiling(40 * scale)
    tasks <- unlist(lapply(seq_len(nrow(cells)), function(i)
        lapply(seq_len(n_chunk), function(j) c(
            as.list(cells[i, ]),
            list(limit = LIMIT, size = 500L,
                 seed = SEED + 13000000L + 10000L * i + j)))),
        recursive = FALSE)
    t0 <- Sys.time()
    res <- do.call(rbind, run(tasks, "task_D"))
    num <- setdiff(names(res), "cell")
    agg <- stats::aggregate(res[num], list(cell = res$cell), sum)
    agg <- merge(cells, agg, by = "cell")
    for (nm in c("fail_rule", "zero_fixed2", "zero_fixed5", "zero_model",
                 "censored", "censored_depth_unknown"))
        agg[[paste0(nm, "_rate")]] <- agg[[nm]] / pmax(agg$one_only, 1)
    agg$one_only_share <- agg$one_only / pmax(agg$kept, 1)
    agg$both_censored_rate <- agg$both_censored / pmax(agg$both_n, 1)
    save_csv(agg, "silent_replicate_flags")

    n_ds <- round(200 * scale)
    rhos <- c(0.001, 0.003, 0.01)
    tasks <- unlist(lapply(seq_along(rhos), function(i)
        lapply(seq_len(n_ds), function(j) list(
            rho = rhos[i], limit = LIMIT,
            seed = SEED + 17000000L + 10000L * i + j))), recursive = FALSE)
    res <- do.call(rbind, run(tasks, "task_D2"))
    timing$D <- as.numeric(Sys.time() - t0, units = "mins")
    save_csv(res, "silent_replicate_estimates_datasets")
    readings <- c("censored", "dropped_modelled", "dropped_ignored",
                  "as_zero")
    summ <- do.call(rbind, lapply(split(res, res$rho), function(r)
        data.frame(rho = r$rho[1L], reading = readings,
                   datasets = nrow(r),
                   one_only_share = sum(r$n_one) / sum(r$n_pairs),
                   median = vapply(readings, function(k)
                       stats::median(r[[k]]), numeric(1)),
                   q10 = vapply(readings, function(k)
                       unname(stats::quantile(r[[k]], 0.1)), numeric(1)),
                   q90 = vapply(readings, function(k)
                       unname(stats::quantile(r[[k]], 0.9)), numeric(1)))))
    summ$ratio <- summ$median / summ$rho
    rownames(summ) <- NULL
    save_csv(summ, "silent_replicate_estimates")
}

## ---- Run part E ---------------------------------------------------------------

if ("E" %in% parts) {
    message("Part E: sensitivity to the overdispersion")
    cells <- expand.grid(n = c(1000, 10000), p = c(0.05, 0.2),
                         rho = 0.003, stringsAsFactors = FALSE)
    cells$cell <- seq_len(nrow(cells))
    n_chunk <- ceiling(20 * scale)
    tasks <- unlist(lapply(seq_len(nrow(cells)), function(i)
        lapply(seq_len(n_chunk), function(j) c(
            as.list(cells[i, ]),
            list(size = 500L, factors = c(0, 0.25, 0.5, 1, 2, 4),
                 seed = SEED + 21000000L + 10000L * i + j)))),
        recursive = FALSE)
    t0 <- Sys.time()
    res <- do.call(rbind, run(tasks, "task_E"))
    timing$E <- as.numeric(Sys.time() - t0, units = "mins")
    agg <- stats::aggregate(res[c("tested", "null_05", "shifted_05")],
                            list(cell = res$cell, factor = res$factor), sum)
    agg <- merge(cells, agg, by = "cell")
    agg$null_rate <- agg$null_05 / agg$tested
    agg$shifted_rate <- agg$shifted_05 / agg$tested
    save_csv(agg[order(agg$cell, agg$factor), ], "sensitivity")
}

stopCluster(cl)
on.exit()

## ---- Session ---------------------------------------------------------------------

mem <- tryCatch(sprintf("%.0f GB", ps::ps_system_memory()[["total"]] / 2^30),
                error = function(e) "not recorded")
writeLines(c(
    paste("script: inst/scripts/benchmark_concordance.R",
          if (quick) "--quick" else ""),
    paste("parts run:", paste(parts, collapse = ",")),
    paste("started:", format(started, "%Y-%m-%d %H:%M:%S")),
    paste("minutes by part:", paste(names(timing),
        sprintf("%.1f", unlist(timing)), collapse = ", ")),
    paste("total minutes:", sprintf("%.1f",
        as.numeric(Sys.time() - started, units = "mins"))),
    paste("workers:", workers),
    paste("processor:", Sys.getenv("PROCESSOR_IDENTIFIER", "not recorded")),
    paste("cores (physical/logical):", detectCores(logical = FALSE), "/",
          detectCores()),
    paste("memory:", mem),
    paste0("seed: ", SEED, "; detection limit: ", LIMIT),
    "", capture.output(sessionInfo())),
    file.path(VALUES, paste0(tag, "session.txt")))
message("Values written to ", VALUES)

## ---- Figures --------------------------------------------------------------------

## The figures are drawn from the saved values by a script of their own,
## so that they can be redrawn without repeating the simulation
BENCH_TAG <- tag
source(file.path("inst", "scripts", "plot_concordance_benchmark.R"))
