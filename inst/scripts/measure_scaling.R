#!/usr/bin/env Rscript
## measure_scaling.R
##
## What import and the replicate tests cost as a call set grows. Simulated
## iVar tables are written to a temporary directory, read back with
## readWithinHostTable(), and the steps of a first analysis are timed on the
## object. The numbers are those of one machine, described in the session
## file.
##
## Run from the package root of a clone:
##   Rscript inst/scripts/measure_scaling.R
##   Rscript inst/scripts/measure_scaling.R --quick     two small sizes
##
## Outputs, in inst/scripts/concordance_benchmark/benchmark_values and not
## in the built package:
##   scaling.csv           one row per step and size
##   scaling_by_depth.csv  the pair test against read depth
##   scaling_session.txt   hardware and sessionInfo()
##
## One R process and no parallel workers: every time is elapsed time on one
## core. Each step is timed once.

if (!file.exists("DESCRIPTION") ||
    read.dcf("DESCRIPTION", fields = "Package")[1, 1] !=
        "WithinHostExperiment")
    stop("Run this script from the WithinHostExperiment package root.")
suppressPackageStartupMessages(pkgload::load_all(".", quiet = TRUE))

args <- commandArgs(trailingOnly = TRUE)
quick <- "--quick" %in% args
if (length(setdiff(args, "--quick")))
    stop("Unknown argument(s): ", paste(setdiff(args, "--quick"),
                                        collapse = " "))
VALUES <- file.path("inst", "scripts", "concordance_benchmark",
                    "benchmark_values")
dir.create(VALUES, showWarnings = FALSE, recursive = TRUE)
tag <- if (quick) "quick_" else ""

SEED <- 20261128L
GENOME <- 29903L       # positions a call can fall on
CALLS <- 60L           # variant sites of a sample
RHO <- 0.003           # overdispersion the replicates are drawn with
LIMIT <- 0.01          # the caller's reporting limit
sizes <- if (quick) c(10L, 25L) else c(25L, 100L, 400L, 1600L)
## the overdispersion is estimated up to this many samples; beyond it the
## time is the per-pair time of these sizes times the number of pairs
estimate_up_to <- if (quick) 10L else 100L
started <- Sys.time()

## ---- A simulated study ---------------------------------------------------------

## Two replicate tables for each of 'n' samples. A sample has CALLS variant
## sites at positions of its own, each replicate reads a site at a depth of
## its own, and a replicate reports the site when its frequency reaches the
## limit, so some sites are reported by one replicate only.
write_study <- function(n, dir) {
    files <- character(2L * n)
    bases <- c("A", "C", "G", "T")
    for (s in seq_len(n)) {
        pos <- sort(sample.int(GENOME, CALLS))
        ref <- sample(bases, CALLS, replace = TRUE)
        alt <- vapply(ref, function(b) sample(setdiff(bases, b), 1L), "")
        p <- exp(stats::runif(CALLS, log(0.005), log(0.5)))
        for (r in 1:2) {
            depth <- pmax(200L, as.integer(round(
                exp(stats::rnorm(CALLS, log(3000), 0.5)))))
            k <- (1 - RHO) / RHO
            x <- stats::rbinom(CALLS, depth,
                               stats::rbeta(CALLS, p * k, (1 - p) * k))
            keep <- x / depth >= LIMIT
            f <- file.path(dir, sprintf("s%05d_rep%d.tsv", s, r))
            utils::write.table(data.frame(
                REGION = "sim", POS = pos[keep], REF = ref[keep],
                ALT = alt[keep], REF_DP = depth[keep] - x[keep],
                ALT_DP = x[keep], ALT_FREQ = x[keep] / depth[keep],
                TOTAL_DP = depth[keep]),
                f, sep = "\t", quote = FALSE, row.names = FALSE)
            files[2L * (s - 1L) + r] <- f
        }
    }
    files
}

## Elapsed seconds and the peak of R's memory while 'expr' runs
timed <- function(expr) {
    invisible(gc(reset = TRUE))
    t0 <- proc.time()[["elapsed"]]
    value <- force(expr)
    seconds <- proc.time()[["elapsed"]] - t0
    list(value = value, seconds = seconds, peak_mb = sum(gc()[, 6L]))
}

rows <- list()
record <- function(step, n, whe, pairs, m) {
    rows[[length(rows) + 1L]] <<- data.frame(
        step = step, samples = n, files = 2L * n, sites = nrow(whe),
        calls = sum(!is.na(SummarizedExperiment::assay(whe, "altFreq"))),
        pairs = pairs, seconds = round(m$seconds, 2),
        peak_mb = round(m$peak_mb), stringsAsFactors = FALSE)
    message(sprintf("  %-46s %8.1f s", step, m$seconds))
}

set.seed(SEED)
for (n in sizes) {
    message("Samples: ", n)
    dir <- tempfile("scaling_")
    dir.create(dir)
    files <- write_study(n, dir)
    ids <- sub("\\.tsv$", "", basename(files))
    cd <- S4Vectors::DataFrame(sample_id = ids,
                               replicate_group = sub("_rep[12]$", "", ids))

    m <- timed(readWithinHostTable(files, format = "ivar", colData = cd))
    whe <- m$value
    record("read the tables", n, whe, NA_integer_, m)
    rows[[length(rows)]]$object_mb <-
        round(as.numeric(utils::object.size(whe)) / 2^20, 1)
    unlink(dir, recursive = TRUE)

    m <- timed(flagISNV(whe, ISNVFilter(minDepth = 100L, minFreq = LIMIT)))
    record("flagISNV, thresholds only", n, whe, NA_integer_, m)

    m <- timed(flagReplicateDiscordance(whe))
    record("replicates, fixed tolerance", n, whe, NA_integer_, m)

    m <- timed(calcReplicateConcordance(whe, overdispersion = RHO,
                                        detectionLimit = LIMIT))
    record("replicates, beta-binomial, both reported", n, whe,
           sum(!is.na(m$value$p_value)), m)

    m <- timed(calcReplicateConcordance(whe, overdispersion = RHO,
        detectionLimit = LIMIT, requireBothDetected = FALSE))
    record("replicates, beta-binomial, one may be silent", n, whe,
           sum(!is.na(m$value$p_value)), m)

    if (n <= estimate_up_to) {
        m <- timed(estimateOverdispersion(whe, detectionLimit = LIMIT,
                                          nBoot = 0))
        record("estimateOverdispersion, no interval", n, whe,
               m$value$n_pairs, m)
        set.seed(SEED + n)
        m <- timed(estimateOverdispersion(whe, detectionLimit = LIMIT,
                                          nBoot = 200))
        record("estimateOverdispersion, 200 resamples", n, whe,
               m$value$n_pairs, m)
    }
    rm(whe, m)
}
scaling <- do.call(rbind, lapply(rows, function(r) {
    if (is.null(r$object_mb)) r$object_mb <- NA_real_
    r
}))
scaling$seconds_per_1000_pairs <- round(1000 * scaling$seconds /
                                            scaling$pairs, 2)
utils::write.csv(scaling, file.path(VALUES, paste0(tag, "scaling.csv")),
                 row.names = FALSE)

## ---- The pair test against read depth ------------------------------------------

## The p-value of a pair sums two count distributions, so its cost grows
## with the depths. 'n_pairs' pairs of one sample at each depth.
message("The pair test against depth")
n_pairs <- if (quick) 200L else 2000L
by_depth <- do.call(rbind, lapply(c(1e2, 1e3, 1e4, 1e5), function(depth) {
    set.seed(SEED + depth)
    p <- exp(stats::runif(n_pairs, log(0.02), log(0.5)))
    k <- (1 - RHO) / RHO
    draw <- function() stats::rbinom(n_pairs, depth,
        stats::rbeta(n_pairs, p * k, (1 - p) * k))
    alt <- cbind(r1 = draw(), r2 = draw())
    whe <- WithinHostExperiment(
        assays = list(altFreq = alt / depth, altCount = alt,
                      totalDepth = array(depth, dim(alt),
                                         dimnames = dimnames(alt))),
        rowRanges = GenomicRanges::GRanges(
            "sim", IRanges::IRanges(seq_len(n_pairs), width = 1)),
        colData = S4Vectors::DataFrame(sample_id = c("r1", "r2"),
            replicate_group = "s", row.names = c("r1", "r2")))
    plain <- timed(calcReplicateConcordance(whe, overdispersion = RHO))
    limited <- timed(calcReplicateConcordance(whe, overdispersion = RHO,
                                              detectionLimit = LIMIT))
    message(sprintf("  depth %-8g %6.1f s, with the limit %6.1f s", depth,
                    plain$seconds, limited$seconds))
    data.frame(depth = depth, pairs = n_pairs,
               seconds_no_limit = round(plain$seconds, 2),
               seconds_with_limit = round(limited$seconds, 2))
}))
by_depth$per_1000_pairs_no_limit <- round(
    1000 * by_depth$seconds_no_limit / by_depth$pairs, 2)
by_depth$per_1000_pairs_with_limit <- round(
    1000 * by_depth$seconds_with_limit / by_depth$pairs, 2)
utils::write.csv(by_depth,
                 file.path(VALUES, paste0(tag, "scaling_by_depth.csv")),
                 row.names = FALSE)

## ---- Session ---------------------------------------------------------------------

mem <- tryCatch(sprintf("%.0f GB", ps::ps_system_memory()[["total"]] / 2^30),
                error = function(e) "not recorded")
writeLines(c(
    paste("script: inst/scripts/measure_scaling.R",
          if (quick) "--quick" else ""),
    paste("started:", format(started, "%Y-%m-%d %H:%M:%S")),
    paste("total minutes:", sprintf("%.1f",
        as.numeric(Sys.time() - started, units = "mins"))),
    "processes: 1",
    paste("processor:", Sys.getenv("PROCESSOR_IDENTIFIER", "not recorded")),
    paste("cores (physical/logical):",
          parallel::detectCores(logical = FALSE), "/",
          parallel::detectCores()),
    paste("memory:", mem),
    paste("seed:", SEED, "; sites per sample:", CALLS,
          "; overdispersion:", RHO, "; detection limit:", LIMIT),
    "", capture.output(sessionInfo())),
    file.path(VALUES, paste0(tag, "scaling_session.txt")))
message("Values written to ", VALUES)
