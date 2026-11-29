#!/usr/bin/env Rscript
## analyse_replicate_data.R
##
## The three replicate concordance criteria on measured duplicate
## sequencing: a fixed tolerance, a binomial test and a beta-binomial test.
##
## Part 1  Dilution controls of Farjo et al. (2024). RNA of an Alpha sample
##         spiked into a second sample at five proportions and three
##         template levels, each mixture sequenced twice. The sixteen
##         single-nucleotide markers of the spiked-in sample are known to
##         be genuine and to have one frequency in both replicates, so the
##         share of them a criterion flags is its error rate on genuine
##         variants. The other calls have no known truth; whether the same
##         call turns up in the other mixtures of the template level, which
##         no test of this mixture used, is taken as independent evidence.
## Part 2  Duplicate sequencing of Bendall et al. (2023): 159 calls kept
##         because both replicates reported them. No truth is known. The
##         number of calls flagged is reported as a function of the
##         overdispersion; the N gene Ct of the samples and the household
##         transmission pairs, neither of which any QC step used, serve as
##         independent checks.
##
## Run from the package root of a clone, after prepare_validation_data.R:
##   Rscript inst/scripts/analyse_replicate_data.R
##   Rscript inst/scripts/analyse_replicate_data.R --workers=8
##
## Outputs, in inst/scripts/concordance_benchmark and not in the built
## package:
##   benchmark_values/real_values.csv   every number that
##                                      benchmark_results.md quotes
##   benchmark_values/real_*.csv        the tables behind them
##   benchmark_values/real_session.txt  inputs' checksums, hardware,
##                                      sessionInfo()
## The figures of these data, figures/real_*.png, are drawn from the tables
## by plot_concordance_benchmark.R.

suppressPackageStartupMessages({
    library(parallel)
    library(S4Vectors)
    library(SummarizedExperiment)
    library(GenomicRanges)
})
if (!file.exists("DESCRIPTION") ||
    read.dcf("DESCRIPTION", fields = "Package")[1, 1] !=
        "WithinHostExperiment")
    stop("Run this script from the WithinHostExperiment package root.")
pkgload::load_all(".", quiet = TRUE)

args <- commandArgs(trailingOnly = TRUE)
hit <- grep("^--workers=", args, value = TRUE)
workers <- if (length(hit)) as.integer(sub("^--workers=", "", hit[1L])) else
    max(1L, min(detectCores(logical = FALSE) - 2L, 15L))

ROOT <- normalizePath(".")
DATA <- file.path("inst", "scripts", "real_data")
DIL <- file.path(DATA, "dilution_controls")
VALUES <- file.path("inst", "scripts", "concordance_benchmark",
                    "benchmark_values")
dir.create(VALUES, showWarnings = FALSE, recursive = TRUE)
SEED <- 20261128L
started <- Sys.time()

## ---- Inputs and their checksums ---------------------------------------------

## The checksum of a text file is taken with carriage returns removed, as
## reproduce_all.R takes it
md5_text <- function(files) {
    vapply(files, function(f) {
        b <- readBin(f, "raw", file.size(f))
        tf <- tempfile()
        on.exit(unlink(tf))
        writeBin(b[b != as.raw(13L)], tf)
        unname(tools::md5sum(tf))
    }, character(1), USE.NAMES = FALSE)
}
recorded <- rbind(
    utils::read.csv(file.path(DATA, "validation_inputs_md5.csv"),
                    stringsAsFactors = FALSE)[, c("file", "md5")],
    utils::read.csv(file.path("inst", "scripts", "readme_values",
                              "input_md5.csv"), stringsAsFactors = FALSE))
design <- utils::read.csv(file.path(DIL, "design.csv"),
                          stringsAsFactors = FALSE)
inputs <- c(file.path(DIL, design$file),
            file.path(DATA, c("ct_values.csv", "Nextclade_hhid.csv",
                              "all_variants_filtered.tsv",
                              "Transmission_pairs.csv")))
inputs <- gsub("\\\\", "/", inputs)
if (!all(file.exists(inputs)))
    stop("Missing input data: ",
         paste(inputs[!file.exists(inputs)], collapse = ", "),
         ". Run inst/scripts/prepare_validation_data.R first.")
m <- match(inputs, recorded$file)
if (anyNA(m) || any(md5_text(inputs) != recorded$md5[m]))
    stop("An input differs from its recorded checksum: ",
         paste(inputs[is.na(m) | md5_text(inputs) != recorded$md5[m]],
               collapse = ", "))

values <- data.frame(part = character(), quantity = character(),
                     value = character(), stringsAsFactors = FALSE)
record <- function(part, quantity, value) {
    values[nrow(values) + 1L, ] <<- list(part, quantity,
                                         format(value, digits = 12))
    invisible(value)
}
save_csv <- function(x, name)
    utils::write.csv(x, file.path(VALUES, paste0("real_", name, ".csv")),
                     row.names = FALSE)

## ---- A cluster for the deep libraries ------------------------------------------

## The dilution libraries are tens of thousands of reads deep, and a
## p-value there sums over that many counts, so replicate groups are
## handled side by side
cl <- makeCluster(workers)
on.exit(stopCluster(cl), add = TRUE)
clusterExport(cl, "ROOT")
invisible(clusterEvalQ(cl, {
    suppressPackageStartupMessages(pkgload::load_all(ROOT, quiet = TRUE))
    NULL
}))

## One replicate group of an object: its samples, and the sites they called
one_group <- function(whe, g) {
    sub <- whe[, whe$replicate_group == g]
    sub[rowSums(!is.na(assay(sub, "altFreq"))) > 0, ]
}
## calcReplicateConcordance() group by group, on the workers; 'rho' is one
## value or a vector named by replicate group. The adjustment is redone
## across all groups.
concordance <- function(whe, rho, limit = NA_real_, both = TRUE) {
    groups <- unique(whe$replicate_group)
    if (is.null(names(rho))) rho <- stats::setNames(rep(rho,
        length(groups)), groups)
    parts <- lapply(groups, function(g) list(whe = one_group(whe, g),
                                             rho = rho[[g]]))
    ## a mixture in which neither replicate reports any of the sites
    parts <- parts[vapply(parts, function(p) nrow(p$whe) > 0L, logical(1))]
    res <- parLapplyLB(cl, parts, function(part, limit, both) {
        tab <- as.data.frame(calcReplicateConcordance(
            part$whe, overdispersion = part$rho, detectionLimit = limit,
            requireBothDetected = both))
        rr <- SummarizedExperiment::rowRanges(part$whe)
        tab$id <- paste0(rr$ref, tab$pos, rr$alt)[tab$site]
        tab
    }, limit = limit, both = both, chunk.size = 1L)
    tab <- do.call(rbind, res)
    tab$fdr <- NA_real_
    ok <- !is.na(tab$p_value)
    tab$fdr[ok] <- stats::p.adjust(tab$p_value[ok], "BH")
    tab$site <- NULL
    tab
}
## estimateOverdispersion() for several objects at once, on the workers
estimates <- function(objects, method, limit, both, n_boot) {
    res <- parLapplyLB(cl, seq_along(objects), function(i, objects, method,
                                                         limit, both,
                                                         n_boot, seed) {
        set.seed(seed + i)
        as.data.frame(estimateOverdispersion(
            objects[[i]], method = method, detectionLimit = limit,
            requireBothDetected = both, nBoot = n_boot))
    }, objects = objects, method = method, limit = limit, both = both,
    n_boot = n_boot, seed = SEED, chunk.size = 1L)
    out <- do.call(rbind, res)
    out$set <- names(objects)
    out
}
wilson <- function(x, n, conf = 0.95) {
    z <- stats::qnorm(1 - (1 - conf) / 2)
    phat <- x / n
    denom <- 1 + z^2 / n
    centre <- (phat + z^2 / (2 * n)) / denom
    half <- z * sqrt(phat * (1 - phat) / n + z^2 / (4 * n^2)) / denom
    data.frame(estimate = phat, lower = centre - half, upper = centre + half)
}

## =============================================================================
## Part 1: dilution controls
## =============================================================================

message("Part 1: dilution controls")
## The reporting limit of these tables: no row lies below 1%
DIL_LIMIT <- 0.01
markers <- c("C3267T", "C5388A", "T6954C", "A23063T", "C23271A", "C23604A",
             "C23709T", "T24506G", "G24914C", "C27972T", "G28048T",
             "A28111G", "G28280C", "A28281T", "T28282A", "C28977T")
design$mixture <- sprintf("ct%s_spike%s", design$ct, design$spike_in)
design$library <- paste0(design$mixture, "_", design$replicate)
dil <- readWithinHostTable(
    file.path(DIL, design$file), format = "ivar",
    colData = DataFrame(sample_id = design$library,
                        replicate_group = design$mixture,
                        replicate_id = design$replicate, ct = design$ct,
                        spike_in = design$spike_in,
                        row.names = design$library))
rr <- rowRanges(dil)
record("dilution", "rows imported, substitutions and indels", nrow(dil))
dil <- dil[nchar(rr$ref) == 1L & nchar(rr$alt) == 1L, ]
rr <- rowRanges(dil)
rr$id <- paste0(rr$ref, start(rr), rr$alt)
rowRanges(dil) <- rr
record("dilution", "substitution sites", nrow(dil))
record("dilution", "lowest reported frequency",
       min(assay(dil, "altFreq"), na.rm = TRUE))
record("dilution", "median depth of the calls",
       stats::median(assay(dil, "totalDepth"), na.rm = TRUE))
stopifnot(all(markers %in% rr$id),
          min(assay(dil, "altFreq"), na.rm = TRUE) >= DIL_LIMIT)
dil_markers <- dil[rr$id %in% markers, ]
ct_of <- function(mixture) design$ct[match(mixture, design$mixture)]
spike_of <- function(mixture) design$spike_in[match(mixture,
                                                    design$mixture)]
ct_levels <- sort(unique(design$ct))

## ---- 1a. The markers under the three criteria ---------------------------------

## Overdispersion of the markers at each template level: genuine variants
## at one frequency in both replicates, so every pair agrees and the plain
## likelihood applies. A marker one replicate did not report enters as a
## count below the limit. The five mixtures of a level are its replicate
## groups, too few to resample well, so the intervals are wide.
by_ct <- lapply(ct_levels, function(ct) dil_markers[, dil_markers$ct == ct])
names(by_ct) <- paste0("Ct ", ct_levels)
rho_markers <- estimates(c(by_ct, list(`all levels` = dil_markers)),
                         "likelihood", DIL_LIMIT, FALSE, 1000L)
rho_markers$ct <- c(ct_levels, NA)
save_csv(rho_markers, "dilution_marker_overdispersion")
for (i in seq_len(nrow(rho_markers))) {
    record("dilution", paste("marker overdispersion,", rho_markers$set[i]),
           rho_markers$overdispersion[i])
    record("dilution", paste("marker overdispersion lower,",
                             rho_markers$set[i]), rho_markers$lower[i])
    record("dilution", paste("marker overdispersion upper,",
                             rho_markers$set[i]), rho_markers$upper[i])
    record("dilution", paste("marker pairs,", rho_markers$set[i]),
           rho_markers$n_pairs[i])
}
rho_ct <- stats::setNames(rho_markers$overdispersion[seq_along(ct_levels)],
                          as.character(ct_levels))

## Leave one mixture out: the overdispersion a mixture's markers are tested
## with comes from the other four mixtures of its template level
loo_sets <- list()
for (mx in unique(design$mixture)) {
    others <- dil_markers[, dil_markers$ct == ct_of(mx) &
                              dil_markers$replicate_group != mx]
    loo_sets[[mx]] <- others[rowSums(!is.na(assay(others, "altFreq"))) > 0, ]
}
rho_loo <- estimates(loo_sets, "likelihood", DIL_LIMIT, FALSE, 0L)
rho_loo_by_mixture <- stats::setNames(rho_loo$overdispersion, rho_loo$set)
save_csv(rho_loo, "dilution_marker_overdispersion_leave_one_out")

groups <- unique(dil_markers$replicate_group)
rho_in <- stats::setNames(rho_ct[as.character(ct_of(groups))], groups)
tab_bin <- concordance(dil_markers, 0, DIL_LIMIT, FALSE)
tab_in <- concordance(dil_markers, rho_in, DIL_LIMIT, FALSE)
tab_loo <- concordance(dil_markers, rho_loo_by_mixture[groups], DIL_LIMIT,
                       FALSE)
stopifnot(identical(tab_bin$id, tab_in$id), identical(tab_bin$id, tab_loo$id))
mk <- data.frame(
    mixture = tab_bin$replicate_group, ct = ct_of(tab_bin$replicate_group),
    spike_in = spike_of(tab_bin$replicate_group), id = tab_bin$id,
    reported = tab_bin$reported, alt1 = tab_bin$alt1,
    depth1 = tab_bin$depth1, alt2 = tab_bin$alt2, depth2 = tab_bin$depth2,
    freq1 = tab_bin$alt1 / tab_bin$depth1,
    freq2 = tab_bin$alt2 / tab_bin$depth2,
    p_binomial = tab_bin$p_value, fdr_binomial = tab_bin$fdr,
    p_betabinom_in = tab_in$p_value, fdr_betabinom_in = tab_in$fdr,
    p_betabinom_loo = tab_loo$p_value, fdr_betabinom_loo = tab_loo$fdr,
    stringsAsFactors = FALSE)
mk$diff <- abs(mk$freq1 - mk$freq2)
save_csv(mk, "dilution_markers")
both <- mk$reported == "both"
record("dilution", "marker comparisons", nrow(mk))
record("dilution", "markers reported by both replicates", sum(both))
record("dilution", "markers reported by one replicate only", sum(!both))

## Every marker is genuine and shared: a flag is a false one
criteria <- function(d, label) {
    b <- d$reported == "both"
    rows <- list(
        "fixed 2 points" = c(sum(d$diff[b] > 0.02 + 1e-9), sum(b)),
        "fixed 5 points" = c(sum(d$diff[b] > 0.05 + 1e-9), sum(b)),
        "binomial, p <= 0.05" = c(sum(d$p_binomial[b] <= 0.05), sum(b)),
        "binomial, FDR 5%" = c(sum(d$fdr_binomial[b] <= 0.05), sum(b)),
        "beta-binomial, p <= 0.05" =
            c(sum(d$p_betabinom_loo[b] <= 0.05), sum(b)),
        "beta-binomial, FDR 5%" =
            c(sum(d$fdr_betabinom_loo[b] <= 0.05), sum(b)),
        "beta-binomial in-sample, p <= 0.05" =
            c(sum(d$p_betabinom_in[b] <= 0.05), sum(b)),
        ## a marker one replicate did not report
        "intersection rule, one replicate silent" = c(sum(!b), sum(!b)),
        "binomial, one replicate silent, p <= 0.05" =
            c(sum(d$p_binomial[!b] <= 0.05), sum(!b)),
        "beta-binomial, one replicate silent, p <= 0.05" =
            c(sum(d$p_betabinom_loo[!b] <= 0.05), sum(!b)))
    out <- do.call(rbind, lapply(names(rows), function(nm) {
        x <- rows[[nm]]
        cbind(data.frame(stratum = label, criterion = nm, flagged = x[1L],
                         of = x[2L]),
              if (x[2L] > 0) wilson(x[1L], x[2L])
              else data.frame(estimate = NA, lower = NA, upper = NA))
    }))
    out
}
marker_rates <- rbind(
    criteria(mk, "all"),
    do.call(rbind, lapply(ct_levels, function(ct)
        criteria(mk[mk$ct == ct, ], paste0("Ct ", ct)))),
    do.call(rbind, lapply(sort(unique(mk$spike_in)), function(s)
        criteria(mk[mk$spike_in == s, ], paste0("spike-in ", s)))))
save_csv(marker_rates, "dilution_marker_rates")
for (i in which(marker_rates$stratum == "all")) {
    record("dilution", paste("markers flagged:", marker_rates$criterion[i]),
           marker_rates$flagged[i])
    record("dilution", paste("markers compared:", marker_rates$criterion[i]),
           marker_rates$of[i])
}
record("dilution", "median binomial z squared of the markers",
       stats::median(stats::qchisq(pmax(mk$p_binomial[both], 1e-300), 1,
                                   lower.tail = FALSE)))

## The binomial method against the reference test of two proportions,
## Fisher's exact test, on the same counts. The two condition differently,
## so their p-values are not identical; what is compared is their order and
## the decisions they lead to.
fisher_p <- function(x1, n1, x2, n2)
    mapply(function(a, na, b, nb)
        stats::fisher.test(matrix(c(a, na - a, b, nb - b), 2L))$p.value,
        x1, n1, x2, n2)
against_fisher <- function(part, label, own, x1, n1, x2, n2) {
    ref <- fisher_p(x1, n1, x2, n2)
    record(part, paste("pairs compared with Fisher's exact test,", label),
           length(ref))
    record(part, paste("Spearman correlation with Fisher's p-values,", label),
           stats::cor(own, ref, method = "spearman"))
    record(part, paste("same decision as Fisher at 0.05,", label),
           sum((own <= 0.05) == (ref <= 0.05)))
    record(part, paste("largest ratio of p-values above 1e-10,", label), {
        keep <- own > 1e-10 & ref > 1e-10
        max(pmax(own[keep] / ref[keep], ref[keep] / own[keep]))
    })
}
plain_markers <- concordance(dil_markers, 0)
plain_markers <- plain_markers[plain_markers$reported == "both", ]
against_fisher("dilution", "markers", plain_markers$p_value,
               plain_markers$alt1, plain_markers$depth1,
               plain_markers$alt2, plain_markers$depth2)

## Do the markers of a library move together? The share of marker pairs
## within a mixture whose replicate difference has the same sign
same_sign <- unlist(lapply(split(mk[both, ], mk$mixture[both]), function(d) {
    s <- sign(d$freq1 - d$freq2)
    if (length(s) < 2L) return(NULL)
    pr <- utils::combn(length(s), 2L)
    s[pr[1L, ]] == s[pr[2L, ]]
}))
record("dilution", "marker pairs within a mixture", length(same_sign))
record("dilution", "share of them differing in the same direction",
       mean(same_sign))

## How far the markers of one library lie from one another, although they
## share one frequency, against how far the two replicates lie apart
lib <- rbind(data.frame(mixture = mk$mixture, id = mk$id, f = mk$freq1),
             data.frame(mixture = mk$mixture, id = mk$id, f = mk$freq2))
full <- both & mk$mixture %in% names(which(table(mk$mixture[both]) >= 10L))
between_site <- tapply(c(mk$freq1[full], mk$freq2[full]),
                       paste(rep(mk$mixture[full], 2L),
                             rep(1:2, each = sum(full))),
                       function(f) stats::sd(f) / mean(f))
between_rep <- tapply(seq_len(sum(full)), mk$mixture[full], function(i) {
    d <- mk[full, ][i, ]
    sqrt(mean((d$freq1 - d$freq2)^2) / 2) / mean(c(d$freq1, d$freq2))
})
record("dilution", "median coefficient of variation between markers",
       stats::median(between_site))
record("dilution", "median coefficient of variation between replicates",
       stats::median(between_rep))
dev1 <- unlist(tapply(mk$freq1[full], mk$mixture[full],
                      function(f) f / mean(f) - 1))
dev2 <- unlist(tapply(mk$freq2[full], mk$mixture[full],
                      function(f) f / mean(f) - 1))
record("dilution", "correlation of a marker's deviation in the two replicates",
       stats::cor(dev1, dev2))

## ---- 1b. The other calls: support in the other mixtures -------------------------

## A call's support: the number of libraries of the other four mixtures of
## its template level that report the same variant. None of them was used
## to test the call.
reported <- !is.na(assay(dil, "altFreq"))
support <- function(mixture, id) {
    vapply(seq_along(id), function(i) {
        cols <- dil$ct == ct_of(mixture[i]) & dil$replicate_group != mixture[i]
        sum(reported[match(id[i], rr$id), cols])
    }, numeric(1))
}
groups_all <- unique(dil$replicate_group)
rho_all <- stats::setNames(rho_ct[as.character(ct_of(groups_all))],
                           groups_all)
## overdispersion from the markers of the template level, which are not
## among the calls tested here
calls_bb <- concordance(dil, rho_all, DIL_LIMIT, FALSE)
calls_bin <- concordance(dil, 0, DIL_LIMIT, FALSE)
stopifnot(identical(calls_bb$id, calls_bin$id))
calls <- data.frame(
    mixture = calls_bb$replicate_group, ct = ct_of(calls_bb$replicate_group),
    id = calls_bb$id, marker = calls_bb$id %in% markers,
    reported = calls_bb$reported,
    freq1 = calls_bb$alt1 / calls_bb$depth1,
    freq2 = calls_bb$alt2 / calls_bb$depth2,
    p_betabinom = calls_bb$p_value, p_binomial = calls_bin$p_value,
    stringsAsFactors = FALSE)
calls$top <- pmax(calls$freq1, calls$freq2, na.rm = TRUE)
calls$diff <- abs(calls$freq1 - calls$freq2)
calls$support <- support(calls$mixture, calls$id)
stopifnot(max(calls$support) <= 8)
## consensus differences from the reference are reported near 100% by every
## library and say nothing about minority variants
calls <- calls[calls$top < 0.9 & !calls$marker, ]
ok <- !is.na(calls$p_betabinom)
calls$fdr_betabinom <- calls$fdr_binomial <- NA_real_
calls$fdr_betabinom[ok] <- stats::p.adjust(calls$p_betabinom[ok], "BH")
calls$fdr_binomial[ok] <- stats::p.adjust(calls$p_binomial[ok], "BH")
save_csv(calls, "dilution_other_calls")
record("dilution", "other calls below 90%", nrow(calls))
record("dilution", "of them reported by both replicates",
       sum(calls$reported == "both"))
record("dilution", "of them reported by one replicate only",
       sum(calls$reported != "both"))

## Supported: reported by at least two libraries of the other mixtures.
## Sites are resampled whole, since one variant recurs across mixtures.
supported <- calls$support >= 2
classes <- list(
    "both replicates, beta-binomial passes" =
        calls$reported == "both" & calls$fdr_betabinom > 0.05,
    "both replicates, beta-binomial flags" =
        calls$reported == "both" & calls$fdr_betabinom <= 0.05,
    "one replicate, beta-binomial passes" =
        calls$reported != "both" & calls$fdr_betabinom > 0.05,
    "one replicate, beta-binomial flags" =
        calls$reported != "both" & calls$fdr_betabinom <= 0.05,
    "both replicates, binomial passes" =
        calls$reported == "both" & calls$fdr_binomial > 0.05,
    "both replicates, binomial flags" =
        calls$reported == "both" & calls$fdr_binomial <= 0.05,
    "both replicates, within 2 points" =
        calls$reported == "both" & calls$diff <= 0.02 + 1e-9,
    "both replicates, beyond 2 points" =
        calls$reported == "both" & calls$diff > 0.02 + 1e-9,
    "both replicates, within 5 points" =
        calls$reported == "both" & calls$diff <= 0.05 + 1e-9,
    "both replicates, beyond 5 points" =
        calls$reported == "both" & calls$diff > 0.05 + 1e-9,
    "one replicate only" = calls$reported != "both",
    "both replicates" = calls$reported == "both")
set.seed(SEED)
sites <- unique(calls$id)
boot_share <- replicate(2000L, {
    pick <- sample(sites, replace = TRUE)
    w <- as.vector(table(factor(pick, levels = sites)))[match(calls$id,
                                                             sites)]
    vapply(classes, function(k) sum(w[k & supported]) / sum(w[k]),
           numeric(1))
})
support_tab <- data.frame(
    class = names(classes),
    calls = vapply(classes, sum, numeric(1)),
    supported = vapply(classes, function(k) sum(k & supported), numeric(1)))
support_tab$share <- support_tab$supported / support_tab$calls
support_tab$lower <- apply(boot_share, 1L, stats::quantile, 0.025,
                           na.rm = TRUE)
support_tab$upper <- apply(boot_share, 1L, stats::quantile, 0.975,
                           na.rm = TRUE)
rownames(support_tab) <- NULL
save_csv(support_tab, "dilution_support")
for (i in seq_len(nrow(support_tab))) {
    record("dilution", paste("calls:", support_tab$class[i]),
           support_tab$calls[i])
    record("dilution", paste("supported elsewhere:", support_tab$class[i]),
           support_tab$supported[i])
}
## the difference the test is asked to make, with its interval
contrast <- function(a, b) {
    d <- boot_share[a, ] - boot_share[b, ]
    c(support_tab$share[support_tab$class == a] -
          support_tab$share[support_tab$class == b],
      stats::quantile(d, c(0.025, 0.975), na.rm = TRUE))
}
for (pair in list(
    c("both replicates, beta-binomial passes",
      "both replicates, beta-binomial flags"),
    c("both replicates, within 5 points",
      "both replicates, beyond 5 points"),
    c("both replicates", "one replicate only"))) {
    d <- contrast(pair[1L], pair[2L])
    record("dilution", paste("support difference:", pair[1L], "minus",
                             pair[2L]), d[1L])
    record("dilution", paste("support difference lower:", pair[1L]), d[2L])
    record("dilution", paste("support difference upper:", pair[1L]), d[3L])
}

## The overdispersion the default rule would estimate for itself, from all
## the calls of a template level and with no knowledge of the markers
below90 <- function(whe) {
    top <- apply(assay(whe, "altFreq"), 1L, function(f)
        if (all(is.na(f))) NA else max(f, na.rm = TRUE))
    whe[!is.na(top) & top < 0.9, ]
}
self_sets <- lapply(ct_levels, function(ct) below90(dil[, dil$ct == ct]))
names(self_sets) <- paste0("Ct ", ct_levels)
rho_self <- estimates(self_sets, "robust", DIL_LIMIT, TRUE, 200L)
rho_self$ct <- ct_levels
save_csv(rho_self, "dilution_self_overdispersion")
for (i in seq_len(nrow(rho_self))) {
    record("dilution", paste("self-estimated overdispersion,",
                             rho_self$set[i]), rho_self$overdispersion[i])
    record("dilution", paste("self-estimated unrelated share,",
                             rho_self$set[i]), rho_self$unrelated_share[i])
}

## =============================================================================
## Part 2: Bendall et al. (2023)
## =============================================================================

message("Part 2: Bendall et al. duplicate sequencing")
## Calls were kept when both replicates reported a frequency of at least
## 2% and below 98%
BEN_LIMIT <- 0.02
vars <- utils::read.delim(file.path(DATA, "all_variants_filtered.tsv"),
                          stringsAsFactors = FALSE)
record("bendall", "calls", nrow(vars))
record("bendall", "samples", length(unique(vars$sample)))
stopifnot(min(vars$ALT_FREQ_1, vars$ALT_FREQ_2) >= BEN_LIMIT,
          max(vars$ALT_FREQ_1, vars$ALT_FREQ_2) < 0.98)
## Above 50% the reference allele is the minority one, and the limit that
## binds it is the upper one, 98%. Counting the reference allele there
## turns it into the same lower limit of 2%.
fold <- (vars$ALT_DP_1 + vars$ALT_DP_2) / (vars$TOTAL_DP_1 + vars$TOTAL_DP_2) >
    0.5
vars$x1 <- ifelse(fold, vars$TOTAL_DP_1 - vars$ALT_DP_1, vars$ALT_DP_1)
vars$x2 <- ifelse(fold, vars$TOTAL_DP_2 - vars$ALT_DP_2, vars$ALT_DP_2)
record("bendall", "calls above 50%, counted by their minority allele",
       sum(fold))
vars$diff <- abs(vars$ALT_FREQ_1 - vars$ALT_FREQ_2)
site <- paste0(vars$REF, vars$POS, vars$ALT)
sites <- unique(site)
samples <- unique(vars$sample)
alt <- depth <- matrix(NA_real_, length(sites), 2L * length(samples),
    dimnames = list(NULL, paste0(rep(samples, each = 2L), "_", 1:2)))
r <- match(site, sites)
k <- match(vars$sample, samples)
alt[cbind(r, 2L * k - 1L)] <- vars$x1
alt[cbind(r, 2L * k)] <- vars$x2
depth[cbind(r, 2L * k - 1L)] <- vars$TOTAL_DP_1
depth[cbind(r, 2L * k)] <- vars$TOTAL_DP_2
ben <- WithinHostExperiment(
    assays = list(altFreq = alt / depth, altCount = alt, totalDepth = depth),
    rowRanges = GRanges("MN908947.3", IRanges(
        vars$POS[match(sites, site)], width = 1)),
    colData = DataFrame(sample_id = colnames(alt),
                        replicate_group = rep(samples, each = 2L),
                        row.names = colnames(alt)))
## the row of 'vars' behind each row of a concordance table
ben_row <- function(tab)
    match(paste(tab$replicate_group, tab$pos),
          paste(vars$sample, vars$POS))
stopifnot(!anyDuplicated(paste(vars$sample, vars$POS)))
ben_p <- function(rho) {
    tab <- as.data.frame(calcReplicateConcordance(
        ben, overdispersion = rho, detectionLimit = BEN_LIMIT,
        requireBothDetected = TRUE))
    p <- numeric(nrow(vars))
    p[ben_row(tab)] <- tab$p_value
    p
}

## ---- 2a. The overdispersion the data give themselves --------------------------

set.seed(SEED)
ben_robust <- as.data.frame(estimateOverdispersion(
    ben, method = "robust", detectionLimit = BEN_LIMIT,
    requireBothDetected = TRUE, nBoot = 2000L))
set.seed(SEED)
ben_lik <- as.data.frame(estimateOverdispersion(
    ben, method = "likelihood", detectionLimit = BEN_LIMIT,
    requireBothDetected = TRUE, nBoot = 2000L))
save_csv(rbind(ben_robust, ben_lik), "bendall_overdispersion")
record("bendall", "robust overdispersion", ben_robust$overdispersion)
record("bendall", "robust overdispersion lower", ben_robust$lower)
record("bendall", "robust overdispersion upper", ben_robust$upper)
record("bendall", "robust unrelated share", ben_robust$unrelated_share)
record("bendall", "likelihood overdispersion", ben_lik$overdispersion)
record("bendall", "likelihood overdispersion lower", ben_lik$lower)
record("bendall", "likelihood overdispersion upper", ben_lik$upper)

## ---- 2b. Flags as a function of the overdispersion -----------------------------

fixed2 <- vars$diff > 0.02 + 1e-9
fixed5 <- vars$diff > 0.05 + 1e-9
record("bendall", "calls beyond 2 points", sum(fixed2))
record("bendall", "calls beyond 5 points", sum(fixed5))
## The column names and quantity labels below carry the counts 53, 21 and
## 106 of this table of calls; stop if the input no longer gives them.
stopifnot(sum(fixed2) == 53L, sum(fixed5) == 21L, sum(!fixed2) == 106L)
rho_grid <- sort(unique(c(0, 10^seq(-4, log10(0.05), length.out = 24L),
                          ben_robust$overdispersion, ben_robust$lower,
                          ben_robust$upper, ben_lik$overdispersion,
                          rho_ct)))
clusterExport(cl, c("ben", "BEN_LIMIT"))
p_by_rho <- parSapply(cl, rho_grid, function(rho) {
    tab <- as.data.frame(calcReplicateConcordance(
        ben, overdispersion = rho, detectionLimit = BEN_LIMIT,
        requireBothDetected = TRUE))
    stats::setNames(tab$p_value, paste(tab$replicate_group, tab$pos))
})
p_by_rho <- p_by_rho[paste(vars$sample, vars$POS), , drop = FALSE]
flag_by_rho <- apply(p_by_rho, 2L, function(p)
    stats::p.adjust(p, "BH") <= 0.05)
curve <- data.frame(
    overdispersion = rho_grid,
    flagged = colSums(flag_by_rho),
    flagged_unadjusted = colSums(p_by_rho <= 0.05),
    of_53_still_flagged = colSums(flag_by_rho & fixed2),
    of_53_passed = colSums(!flag_by_rho & fixed2),
    of_21_still_flagged = colSums(flag_by_rho & fixed5),
    of_106_newly_flagged = colSums(flag_by_rho & !fixed2))
save_csv(curve, "bendall_flags_by_overdispersion")
at_rho <- function(rho) curve[which.min(abs(curve$overdispersion - rho)), ]
for (nm in c("binomial", "robust", "robust lower", "robust upper",
             "likelihood", paste("dilution Ct", names(rho_ct)))) {
    rho <- switch(nm, binomial = 0, robust = ben_robust$overdispersion,
                  `robust lower` = ben_robust$lower,
                  `robust upper` = ben_robust$upper,
                  likelihood = ben_lik$overdispersion,
                  rho_ct[[sub("dilution Ct ", "", nm)]])
    row <- at_rho(rho)
    record("bendall", paste0("flagged at FDR 5%, ", nm), row$flagged)
    record("bendall", paste0("of the 53 beyond 2 points, passed, ", nm),
           row$of_53_passed)
    record("bendall", paste0("of the 21 beyond 5 points, still flagged, ",
                             nm), row$of_21_still_flagged)
    record("bendall", paste0("of the 106 within 2 points, flagged, ", nm),
           row$of_106_newly_flagged)
}
vars$p_binomial <- ben_p(0)
vars$p_betabinom <- ben_p(ben_robust$overdispersion)
vars$fdr_binomial <- stats::p.adjust(vars$p_binomial, "BH")
vars$fdr_betabinom <- stats::p.adjust(vars$p_betabinom, "BH")
## the binomial test with the selection by the limit left out, as a plain
## test of two proportions would run it
plain <- as.data.frame(calcReplicateConcordance(ben, overdispersion = 0))
record("bendall", "flagged at FDR 5%, binomial without the limit",
       sum(stats::p.adjust(plain$p_value, "BH") <= 0.05))
record("bendall", "median binomial z squared",
       stats::median(stats::qchisq(pmax(plain$p_value, 1e-300), 1,
                                   lower.tail = FALSE)))
against_fisher("bendall", "all calls", plain$p_value, plain$alt1,
               plain$depth1, plain$alt2, plain$depth2)
worst <- order(-vars$diff)[1:12]
record("bendall", "share of the squared differences in the 12 largest",
       sum(vars$diff[worst]^2) / sum(vars$diff^2))
record("bendall", "samples holding the 12 largest differences",
       length(unique(vars$sample[worst])))

## ---- 2c. Ct, which no QC step used -----------------------------------------------

ct <- utils::read.csv(file.path(DATA, "ct_values.csv"),
                      stringsAsFactors = FALSE)
## entries that are not numbers are samples without a Ct
ct$N_gene_ct <- suppressWarnings(as.numeric(ct$N_gene_ct))
record("bendall", "samples in the Ct table without a numeric Ct",
       sum(is.na(ct$N_gene_ct)))
## four samples are listed under two study identifiers with one Ct
stopifnot(all(tapply(ct$N_gene_ct, ct$sample, function(v)
    length(unique(v))) == 1L))
ct <- ct[!duplicated(ct$sample), ]
vars$ct <- ct$N_gene_ct[match(vars$sample, ct$sample)]
record("bendall", "calls in samples with a Ct", sum(!is.na(vars$ct)))
record("bendall", "samples with calls and a Ct",
       length(unique(vars$sample[!is.na(vars$ct)])))
## one value per sample: the mean squared standardised difference of its
## calls under binomial sampling
z2 <- stats::qchisq(pmax(plain$p_value[match(paste(vars$sample, vars$POS),
    paste(plain$replicate_group, plain$pos))], 1e-300), 1,
    lower.tail = FALSE)
per_sample <- stats::aggregate(
    data.frame(z2 = z2, beyond2 = fixed2, n = 1),
    list(sample = vars$sample), sum)
per_sample$mean_z2 <- per_sample$z2 / per_sample$n
per_sample$ct <- ct$N_gene_ct[match(per_sample$sample, ct$sample)]
per_sample <- per_sample[!is.na(per_sample$ct), ]
save_csv(per_sample, "bendall_per_sample")
rho_s <- stats::cor(per_sample$ct, per_sample$mean_z2, method = "spearman")
set.seed(SEED)
perm <- replicate(10000L, stats::cor(sample(per_sample$ct),
                                     per_sample$mean_z2,
                                     method = "spearman"))
record("bendall", "Spearman correlation of Ct with replicate spread", rho_s)
record("bendall", "its permutation p-value, two-sided",
       (1 + sum(abs(perm) >= abs(rho_s))) / (1 + length(perm)))
## its interval, from resampling samples
boot <- replicate(10000L, {
    i <- sample.int(nrow(per_sample), replace = TRUE)
    stats::cor(per_sample$ct[i], per_sample$mean_z2[i], method = "spearman")
})
record("bendall", "Spearman correlation lower",
       unname(stats::quantile(boot, 0.025)))
record("bendall", "Spearman correlation upper",
       unname(stats::quantile(boot, 0.975)))
record("bendall", "Ct range of the samples with calls",
       paste(range(per_sample$ct), collapse = " to "))
third <- cut(per_sample$ct, stats::quantile(per_sample$ct, c(0, 1 / 3,
    2 / 3, 1)), include.lowest = TRUE, labels = c("low", "middle", "high"))
for (lv in levels(third)) {
    record("bendall", paste("calls in the", lv, "Ct third"),
           sum(per_sample$n[third == lv]))
    record("bendall", paste("of them beyond 2 points, Ct third", lv),
           sum(per_sample$beyond2[third == lv]))
}

## An overdispersion for each sample from its Ct, by the line through the
## three dilution estimates on the log scale. The dilution series is
## another laboratory's protocol, and the line is not carried beyond the
## template levels it was measured at.
fit <- stats::lm(log(rho_ct) ~ ct_levels)
record("bendall", "log overdispersion per cycle, dilution markers",
       unname(stats::coef(fit)[2L]))
ct_clamped <- pmin(pmax(ct$N_gene_ct, min(ct_levels)), max(ct_levels))
rho_by_sample <- exp(stats::coef(fit)[1L] + stats::coef(fit)[2L] *
                         ct_clamped)
names(rho_by_sample) <- ct$sample
has_ct <- samples %in% ct$sample[!is.na(ct$N_gene_ct)]
record("bendall", "samples with calls inside the dilution Ct range",
       sum(per_sample$ct >= min(ct_levels) & per_sample$ct <= max(ct_levels)))
ben_ct <- ben[, ben$replicate_group %in% samples[has_ct]]
tab_ct <- as.data.frame(calcReplicateConcordance(
    ben_ct, overdispersion = rho_by_sample[samples[has_ct]],
    detectionLimit = BEN_LIMIT, requireBothDetected = TRUE))
flag_ct <- stats::p.adjust(tab_ct$p_value, "BH") <= 0.05
idx <- ben_row(tab_ct)
record("bendall", "calls tested with a Ct-based overdispersion",
       nrow(tab_ct))
record("bendall", "flagged at FDR 5%, Ct-based overdispersion",
       sum(flag_ct))
record("bendall", "of those beyond 2 points among them, passed, Ct-based",
       sum(!flag_ct & fixed2[idx]))
record("bendall", "beyond 2 points among the calls with a Ct",
       sum(fixed2[idx]))
vars$p_betabinom_ct <- NA_real_
vars$p_betabinom_ct[idx] <- tab_ct$p_value
vars$overdispersion_ct <- rho_by_sample[vars$sample]
save_csv(vars[, c("sample", "POS", "REF", "ALT", "ALT_FREQ_1", "TOTAL_DP_1",
                  "ALT_FREQ_2", "TOTAL_DP_2", "diff", "ct", "p_binomial",
                  "fdr_binomial", "p_betabinom", "fdr_betabinom",
                  "p_betabinom_ct", "overdispersion_ct")], "bendall_calls")

## ---- 2d. Transmission pairs, which no QC step used --------------------------------

## Variants shared by the two members of a household transmission pair,
## among the calls each rule lets pass, against pairs whose members are
## shuffled within their clade
pairs <- utils::read.csv(file.path(DATA, "Transmission_pairs.csv"),
                         stringsAsFactors = FALSE)
clade <- utils::read.csv(file.path(DATA, "Nextclade_hhid.csv"),
                         stringsAsFactors = FALSE)
wide <- merge(pairs[pairs$Transmission_indiv == "A", c("pair_id", "sample")],
              pairs[pairs$Transmission_indiv == "B", c("pair_id", "sample")],
              by = "pair_id", suffixes = c("_a", "_b"))
record("pairs", "transmission pairs in the metadata", nrow(wide))
## the metadata lists a pair once for each direction transmission could
## have taken; sharing has no direction, so each two people count once
wide <- wide[!duplicated(paste(pmin(wide$sample_a, wide$sample_b),
                               pmax(wide$sample_a, wide$sample_b))), ]
record("pairs", "pairs of two people, either direction", nrow(wide))
wide$clade_a <- clade$clade[match(wide$sample_a, clade$sample)]
wide$clade_b <- clade$clade[match(wide$sample_b, clade$sample)]
record("pairs", "pairs with a clade for both members",
       sum(!is.na(wide$clade_a) & !is.na(wide$clade_b)))
wide <- wide[!is.na(wide$clade_a) & !is.na(wide$clade_b), ]
record("pairs", "of them with both members in one clade",
       sum(wide$clade_a == wide$clade_b))
people <- unique(c(wide$sample_a, wide$sample_b))
person_clade <- clade$clade[match(people, clade$sample)]
record("pairs", "individuals in those pairs", length(people))
record("pairs", "clades among them", length(unique(person_clade)))
record("pairs", "individuals with at least one call",
       sum(people %in% vars$sample))
rules <- list(
    "no replicate rule" = rep(TRUE, nrow(vars)),
    "fixed 2 points" = !fixed2,
    "fixed 5 points" = !fixed5,
    "binomial, FDR 5%" = vars$fdr_binomial > 0.05,
    "beta-binomial, FDR 5%" = vars$fdr_betabinom > 0.05)
mutation <- paste0(vars$REF, vars$POS, vars$ALT)
shared_total <- function(pass, a, b) {
    held <- split(mutation[pass], factor(vars$sample[pass], levels = people))
    sum(vapply(seq_along(a), function(i)
        length(intersect(held[[a[i]]], held[[b[i]]])), numeric(1)))
}
set.seed(SEED)
n_perm <- 10000L
## one set of relabellings for every rule: each individual takes the place
## of another of its clade
relabel <- replicate(n_perm, {
    new <- people
    for (cl_name in unique(person_clade)) {
        i <- which(person_clade == cl_name)
        new[i] <- people[i][sample.int(length(i))]
    }
    new
})
pair_tab <- do.call(rbind, lapply(names(rules), function(nm) {
    pass <- rules[[nm]]
    obs <- shared_total(pass, wide$sample_a, wide$sample_b)
    null <- vapply(seq_len(n_perm), function(j) {
        map <- stats::setNames(relabel[, j], people)
        shared_total(pass, map[wide$sample_a], map[wide$sample_b])
    }, numeric(1))
    data.frame(rule = nm, calls_passing = sum(pass),
               calls_passing_in_pairs = sum(pass & vars$sample %in% people),
               shared_true_pairs = obs, shared_shuffled_mean = mean(null),
               shared_shuffled_q975 = unname(stats::quantile(null, 0.975)),
               excess = obs - mean(null),
               p_value = (1 + sum(null >= obs)) / (1 + n_perm))
}))
save_csv(pair_tab, "bendall_pair_sharing")
for (i in seq_len(nrow(pair_tab))) {
    record("pairs", paste("shared in true pairs,", pair_tab$rule[i]),
           pair_tab$shared_true_pairs[i])
    record("pairs", paste("shared in shuffled pairs, mean,",
                          pair_tab$rule[i]),
           pair_tab$shared_shuffled_mean[i])
    record("pairs", paste("permutation p-value,", pair_tab$rule[i]),
           pair_tab$p_value[i])
}

## ---- Session ---------------------------------------------------------------------

stopCluster(cl)
on.exit()
save_csv(values, "values")
mem <- tryCatch(sprintf("%.0f GB", ps::ps_system_memory()[["total"]] / 2^30),
                error = function(e) "not recorded")
writeLines(c(
    "script: inst/scripts/analyse_replicate_data.R",
    paste("started:", format(started, "%Y-%m-%d %H:%M:%S")),
    paste("total minutes:", sprintf("%.1f",
        as.numeric(Sys.time() - started, units = "mins"))),
    paste("workers:", workers),
    paste("processor:", Sys.getenv("PROCESSOR_IDENTIFIER", "not recorded")),
    paste("cores (physical/logical):", detectCores(logical = FALSE), "/",
          detectCores()),
    paste("memory:", mem),
    paste("seed:", SEED),
    "", "inputs (md5 with carriage returns removed):",
    paste(inputs, md5_text(inputs)),
    "", capture.output(sessionInfo())),
    file.path(VALUES, "real_session.txt"))
message("Values written to ", VALUES)
