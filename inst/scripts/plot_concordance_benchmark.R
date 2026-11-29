#!/usr/bin/env Rscript
## plot_concordance_benchmark.R
##
## Draws the figures of the replicate concordance benchmark from the values
## that benchmark_concordance.R (simulation) and analyse_replicate_data.R
## (measured data) wrote to benchmark_values in
## inst/scripts/concordance_benchmark. It simulates and tests nothing, so
## the figures can be redrawn without repeating either.
##
## Run from the package root of a clone:
##   Rscript inst/scripts/plot_concordance_benchmark.R
##
## Output: figures/*.png in the same directory, at 300 dpi, with a vector
## copy beside each that is not tracked. A figure whose values are missing
## is skipped with a message.

suppressPackageStartupMessages({
    library(ggplot2)
    library(patchwork)
})
stopifnot(packageVersion("ggplot2") >= "3.5.0")
if (!file.exists("DESCRIPTION") ||
    read.dcf("DESCRIPTION", fields = "Package")[1, 1] !=
        "WithinHostExperiment")
    stop("Run this script from the WithinHostExperiment package root.")

BENCH <- file.path("inst", "scripts", "concordance_benchmark")
VALUES <- file.path(BENCH, "benchmark_values")
FIGDIR <- file.path(BENCH, "figures")
dir.create(FIGDIR, showWarnings = FALSE, recursive = TRUE)
## benchmark_concordance.R sets BENCH_TAG to "quick_" for a smoke test
tag <- if (exists("BENCH_TAG")) BENCH_TAG else "sim_"

## Okabe-Ito colours, applied by position
okabe_ito <- c("#0072B2", "#D55E00", "#009E73", "#E69F00", "#56B4E9",
               "#CC79A7", "#000000", "#F0E442")
DOUBLE <- 180 / 25.4    # double column width, inches
theme_bench <- function() {
    theme_classic(base_size = 7, base_family = "sans") +
        theme(text = element_text(size = 7, colour = "black"),
              axis.title = element_text(size = 7),
              axis.text = element_text(size = 7, colour = "black"),
              axis.line = element_line(linewidth = 0.4),
              axis.ticks = element_line(linewidth = 0.3),
              legend.title = element_text(size = 7, face = "bold"),
              legend.text = element_text(size = 7),
              legend.key.size = unit(3, "mm"),
              legend.position = "bottom",
              legend.background = element_blank(),
              strip.background = element_blank(),
              strip.text = element_text(size = 7, face = "bold"),
              plot.title = element_text(size = 8, face = "bold"),
              plot.tag = element_text(size = 8, face = "bold"),
              panel.grid.major.y = element_line(linewidth = 0.3,
                                                colour = "grey90"))
}
wilson <- function(x, n, conf = 0.95) {
    z <- stats::qnorm(1 - (1 - conf) / 2)
    phat <- x / n
    denom <- 1 + z^2 / n
    centre <- (phat + z^2 / (2 * n)) / denom
    half <- z * sqrt(phat * (1 - phat) / n + z^2 / (4 * n^2)) / denom
    data.frame(estimate = phat, lower = centre - half, upper = centre + half)
}
pct <- function(x) paste0(format(100 * x, trim = TRUE), "%")
have <- function(...) {
    f <- file.path(VALUES, paste0(c(...), ".csv"))
    if (all(file.exists(f))) return(TRUE)
    message("skipped: no ", paste(basename(f[!file.exists(f)]),
                                  collapse = ", "))
    FALSE
}
read_values <- function(name)
    utils::read.csv(file.path(VALUES, paste0(name, ".csv")),
                    stringsAsFactors = FALSE)
pdf_device <- tryCatch({
    grDevices::cairo_pdf
}, error = function(e) grDevices::pdf)
save_figure <- function(plot, name, height) {
    ## grDevices::png, as for the README figures: ggsave()'s default
    ## changes with the library
    ggsave(file.path(FIGDIR, paste0(name, ".png")), plot, width = DOUBLE,
           height = height / 25.4, dpi = 300, bg = "white",
           device = grDevices::png)
    ggsave(file.path(FIGDIR, paste0(name, ".pdf")), plot, width = DOUBLE,
           height = height / 25.4, device = pdf_device)
    message("saved ", name)
}
tagged <- function(p) p + plot_annotation(tag_levels = "a") &
    theme(plot.tag = element_text(size = 8, face = "bold"))

## ---- Calibration over depth and frequency ------------------------------------
## panels: a no detection limit; b limit of 2%, both replicates report

if (have(paste0(tag, "calibration_grid"))) {
    g <- read_values(paste0(tag, "calibration_grid"))
    g <- g[g$rho == 0.003 & g$n1 == g$n2 & g$design %in% c("none", "both"), ]
    long <- do.call(rbind, lapply(list(
        c("fixed2_rate", "Fixed tolerance, 2 points"),
        c("fixed5_rate", "Fixed tolerance, 5 points"),
        c("binomial_05", "Binomial test, 5% level"),
        c("betabinom_05", "Beta-binomial test, 5% level")),
        function(k) data.frame(g[, c("n1", "p", "design", "filled")],
                               rate = g[[k[1L]]], criterion = k[2L])))
    long$rate[!long$filled] <- NA
    long$criterion <- factor(long$criterion, levels = unique(long$criterion))
    long$depth <- factor(format(long$n1, big.mark = ",", trim = TRUE),
                         levels = format(sort(unique(long$n1)),
                                         big.mark = ",", trim = TRUE))
    long$freq <- factor(pct(long$p), levels = pct(sort(unique(long$p))))
    long$label <- ifelse(is.na(long$rate), "",
                         ifelse(long$rate < 0.0005, "0",
                                sprintf("%.1f", 100 * long$rate)))
    panel <- function(design, title) {
        d <- long[long$design == design, ]
        ggplot(d, aes(freq, depth, fill = rate)) +
            geom_tile(colour = "white", linewidth = 0.3) +
            geom_text(aes(label = label,
                          colour = !is.na(rate) & rate > 0.25),
                      size = 7 / .pt, show.legend = FALSE) +
            scale_colour_manual(values = c("white", "black")) +
            facet_wrap(~criterion, nrow = 1) +
            scale_fill_viridis_c(
                limits = c(0, 1), trans = "sqrt", na.value = "grey85",
                breaks = c(0.01, 0.05, 0.25, 0.5, 1),
                labels = function(x) paste0(100 * x, "%"),
                name = "Concordant pairs flagged") +
            labs(x = "Frequency of the variant", y = "Read depth",
                 title = title) +
            theme_bench() +
            theme(panel.grid.major.y = element_blank(),
                  legend.key.width = unit(12, "mm"))
    }
    fig <- (panel("none", paste("Replicates drawn with overdispersion",
                                "0.003, no detection limit")) /
            panel("both", paste("The same, detection limit of 2%, both",
                                "replicates report"))) +
        plot_layout(guides = "collect")
    save_figure(tagged(fig) & theme(legend.position = "bottom"),
                paste0(tag, "calibration"), 125)
}

## ---- Calibration with the overdispersion estimated ---------------------------
## panels: one per design; rows: no discordant pairs, 15% unrelated

if (have(paste0(tag, "estimate_calibration_grid"))) {
    g <- read_values(paste0(tag, "estimate_calibration_grid"))
    g <- g[g$rho == 0.003 & g$rho_spread == 1 &
               (g$contam == 0 | g$kind == "unrelated"), ]
    g$design <- factor(g$design, levels = c("none", "both", "either"),
        labels = c("No detection limit", "Limit 2%, both report",
                   "Limit 2%, at least one reports"))
    g$data <- factor(g$contam, levels = c(0, 0.15),
        labels = c("No discordant pairs", "15% of pairs unrelated"))
    band <- function(from, to, fmt) paste0(fmt(from), " to\n", fmt(to))
    depth_fmt <- function(x) format(x, big.mark = ",", trim = TRUE)
    g$depth <- band(g$depth_from, g$depth_to, depth_fmt)
    g$depth <- factor(g$depth, levels = unique(g$depth[order(g$depth_from)]))
    g$freq <- paste0(pct(g$freq_from), " to\n", pct(g$freq_to))
    g$freq <- factor(g$freq, levels = unique(g$freq[order(g$freq_from)]))
    ## a rate from fewer than 200 pairs is not shown
    g$rate <- ifelse(g$tested >= 200, g$rate_05, NA)
    g$label <- ifelse(is.na(g$rate), "", sprintf("%.1f", 100 * g$rate))
    fig <- ggplot(g, aes(freq, depth, fill = rate)) +
        geom_tile(colour = "white", linewidth = 0.3) +
        geom_text(aes(label = label), colour = "white", size = 7 / .pt) +
        facet_grid(data ~ design) +
        scale_fill_viridis_c(
            limits = c(0, 0.15), na.value = "grey85", end = 0.8,
            labels = function(x) paste0(100 * x, "%"),
            name = "Concordant pairs rejected at a nominal 5%") +
        labs(x = "Frequency of the variant",
             y = "Read depth (harmonic mean)") +
        theme_bench() +
        theme(panel.grid.major.y = element_blank(),
              legend.key.width = unit(12, "mm"),
              legend.title.position = "top")
    save_figure(fig, paste0(tag, "calibration_estimated"), 105)
}

## ---- Distribution of p-values under the null ---------------------------------

if (have(paste0(tag, "calibration_pvalue_ecdf"))) {
    e <- read_values(paste0(tag, "calibration_pvalue_ecdf"))
    e <- e[e$threshold >= 1e-4, ]
    long <- rbind(
        data.frame(e[, c("design", "rho", "threshold")],
                   observed = e$binomial, test = "Binomial"),
        data.frame(e[, c("design", "rho", "threshold")],
                   observed = e$betabinom, test = "Beta-binomial"))
    long <- long[!(long$rho == 0 & long$test == "Beta-binomial"), ]
    long$test <- factor(long$test, levels = c("Binomial", "Beta-binomial"))
    long$design <- factor(long$design, levels = c("none", "both", "either"),
        labels = c("No detection limit", "Limit 2%, both report",
                   "Limit 2%, at least one reports"))
    long$data <- factor(long$rho, levels = c(0, 0.003),
        labels = c("Binomial replicates", "Overdispersion 0.003"))
    long$observed[long$observed <= 0] <- NA
    fig <- ggplot(long, aes(threshold, observed, colour = test)) +
        geom_abline(linetype = "dashed", linewidth = 0.3,
                    colour = "grey40") +
        geom_line(linewidth = 0.5, na.rm = TRUE) +
        facet_grid(data ~ design) +
        scale_x_log10(labels = function(x) format(x, scientific = FALSE,
                                                  drop0trailing = TRUE)) +
        scale_y_log10(labels = function(x) format(x, scientific = FALSE,
                                                  drop0trailing = TRUE)) +
        scale_colour_manual(values = okabe_ito[c(2, 1)], name = NULL) +
        labs(x = "Nominal level", y = "Share of concordant pairs rejected") +
        theme_bench()
    save_figure(fig, paste0(tag, "pvalues"), 95)
}

## ---- Discrimination ----------------------------------------------------------
## panels: a ROC; b sensitivity at 5% by frequency; c by depth

if (have(paste0(tag, "roc_curves"), paste0(tag, "roc_summary"))) {
    rule_labels <- c(
        fixed_fail = "Fixed difference, silent replicate fails",
        fixed_zero = "Fixed difference, silent replicate as 0",
        binomial = "Binomial test",
        betabinom = "Beta-binomial test",
        betabinom_fail = "Beta-binomial, silent replicate fails")
    cv <- read_values(paste0(tag, "roc_curves"))
    cv <- cv[cv$rule %in% names(rule_labels), ]
    cv$rule <- factor(rule_labels[cv$rule], levels = rule_labels)
    p_roc <- ggplot(cv, aes(fpr, tpr, colour = rule)) +
        geom_abline(linetype = "dashed", linewidth = 0.3,
                    colour = "grey40") +
        geom_line(linewidth = 0.5) +
        scale_colour_manual(values = okabe_ito[c(4, 5, 2, 1, 3)],
                            name = NULL) +
        scale_x_continuous(labels = function(x) paste0(100 * x, "%")) +
        scale_y_continuous(labels = function(x) paste0(100 * x, "%")) +
        labs(x = "Genuine variants flagged", y = "Artefacts flagged") +
        guides(colour = guide_legend(ncol = 1)) +
        theme_bench()
    s <- read_values(paste0(tag, "roc_summary"))
    s <- s[s$rule %in% names(rule_labels), ]
    s$rule <- factor(rule_labels[s$rule], levels = rule_labels)
    strata <- function(prefix, xlab) {
        d <- s[startsWith(s$stratum, prefix), ]
        ## two lines per label, so that neighbours do not run together
        d$band <- sub(paste0("^", prefix, " "), "", d$stratum)
        d$band <- sub("-", " to\n", sub(" and above", "\nand above",
                                        d$band))
        d$band <- factor(d$band, levels = unique(d$band))
        ggplot(d, aes(band, tpr_at_05, colour = rule, group = rule)) +
            geom_line(linewidth = 0.4) +
            geom_point(size = 1.2) +
            scale_colour_manual(values = okabe_ito[c(4, 5, 2, 1, 3)],
                                name = NULL, guide = "none") +
            scale_y_continuous(limits = c(0, 1),
                               labels = function(x) paste0(100 * x, "%")) +
            labs(x = xlab,
                 y = "Artefacts flagged when 5%\nof genuine variants are") +
            theme_bench()
    }
    fig <- p_roc + strata("frequency", "Higher of the two frequencies") +
        strata("depth", "Read depth (harmonic mean)") +
        plot_layout(widths = c(1.15, 1, 1), guides = "collect")
    save_figure(tagged(fig) & theme(legend.position = "bottom"),
                paste0(tag, "roc"), 85)
}

## ---- Calls reported by one replicate only ------------------------------------
## panels: a share of genuine variants one replicate misses; b share of
## those flagged, by reading of the silent replicate; c the overdispersion
## estimated under each reading

if (have(paste0(tag, "silent_replicate_flags"),
         paste0(tag, "silent_replicate_estimates"))) {
    d <- read_values(paste0(tag, "silent_replicate_flags"))
    d <- d[d$rho == 0.003, ]
    d$depth <- factor(paste("Depth about",
                            format(d$n, big.mark = ",", trim = TRUE)))
    p_share <- ggplot(d, aes(p, one_only_share, colour = depth)) +
        geom_vline(xintercept = 0.02, linetype = "dashed", linewidth = 0.3,
                   colour = "grey40") +
        geom_line(linewidth = 0.5) + geom_point(size = 1.2) +
        scale_x_log10(breaks = c(0.01, 0.02, 0.03, 0.05, 0.1),
                      labels = pct) +
        scale_y_continuous(limits = c(0, 1),
                           labels = function(x) paste0(100 * x, "%")) +
        scale_colour_manual(values = okabe_ito[c(1, 2)], name = NULL) +
        guides(colour = guide_legend(ncol = 1)) +
        labs(x = "Frequency of the variant",
             y = "Genuine variants reported\nby one replicate only") +
        theme_bench()
    readings <- c(fail_rule_rate = "Fails: both must report",
                  zero_fixed2_rate = "Read as 0, tolerance 2 points",
                  censored_rate = "Count below the limit",
                  censored_depth_unknown_rate =
                      "Count below the limit, depth unrecorded")
    ## cells with fewer than 50 such variants say little
    keep <- d[d$one_only >= 50, ]
    long <- do.call(rbind, lapply(names(readings), function(k)
        data.frame(keep[, c("p", "depth", "one_only")],
                   rate = keep[[k]], reading = readings[[k]])))
    long$reading <- factor(long$reading, levels = readings)
    p_flag <- ggplot(long, aes(p, rate, colour = reading,
                               linetype = depth)) +
        geom_line(linewidth = 0.5) + geom_point(size = 1.2) +
        scale_x_log10(breaks = c(0.01, 0.02, 0.03, 0.05, 0.1),
                      labels = pct) +
        scale_y_continuous(limits = c(0, 1),
                           labels = function(x) paste0(100 * x, "%")) +
        scale_colour_manual(values = okabe_ito[c(4, 5, 1, 3)], name = NULL) +
        scale_linetype_manual(values = c("solid", "22"), guide = "none") +
        guides(colour = guide_legend(ncol = 1)) +
        labs(x = "Frequency of the variant", y = "Of those, flagged") +
        theme_bench()
    est <- read_values(paste0(tag, "silent_replicate_estimates"))
    labels <- c(censored = "Below\nthe\nlimit",
                dropped_modelled = "Dropped,\nselection\nmodelled",
                dropped_ignored = "Dropped,\nselection\nignored",
                as_zero = "Read\nas 0")
    est$reading <- factor(labels[est$reading], levels = labels)
    est$truth <- factor(est$rho)
    p_est <- ggplot(est, aes(reading, median / rho, colour = truth)) +
        geom_hline(yintercept = 1, linetype = "dashed", linewidth = 0.3,
                   colour = "grey40") +
        geom_pointrange(aes(ymin = q10 / rho, ymax = q90 / rho),
                        position = position_dodge(width = 0.5),
                        linewidth = 0.4, size = 0.15) +
        scale_y_log10(breaks = c(0.5, 1, 2, 4)) +
        scale_colour_manual(values = okabe_ito[c(1, 2, 3)],
                            name = "Overdispersion") +
        labs(x = "Reading of the silent replicate",
             y = "Estimate / truth") +
        theme_bench()
    fig <- p_share + p_flag + p_est + plot_layout(widths = c(1, 1, 1.15))
    save_figure(tagged(fig), paste0(tag, "silent"), 90)
}

## ---- The overdispersion estimated from the data ------------------------------
## panels: a estimate over truth; b coverage of the 95% interval; c share
## of concordant pairs rejected at 0.05 with the estimate

if (have(paste0(tag, "estimate_summary"), paste0(tag, "estimate_datasets"))) {
    s <- read_values(paste0(tag, "estimate_summary"))
    ds <- read_values(paste0(tag, "estimate_datasets"))
    s <- s[s$rho > 0 & s$rho_spread == 1, ]
    s$data <- factor(ifelse(s$contam == 0, "No discordant pairs",
                            ifelse(s$kind == "unrelated",
                                   "15% unrelated", "15% shifted")),
                     levels = c("No discordant pairs", "15% unrelated",
                                "15% shifted"))
    s$design <- factor(s$design, levels = c("none", "both", "either"),
        labels = c("No limit", "Both\nreport", "One\nreports"))
    s$truth <- factor(s$rho)
    long <- rbind(
        data.frame(s[, c("design", "data", "truth", "rho")],
                   median = s$robust_median, lo = s$robust_q10,
                   hi = s$robust_q90, estimator = "Robust"),
        data.frame(s[, c("design", "data", "truth", "rho")],
                   median = s$likelihood_median, lo = s$likelihood_q10,
                   hi = s$likelihood_q90, estimator = "Likelihood"))
    long$estimator <- factor(long$estimator, levels = c("Robust",
                                                        "Likelihood"))
    p_bias <- ggplot(long, aes(design, median / rho, colour = truth,
                               shape = estimator)) +
        geom_hline(yintercept = 1, linetype = "dashed", linewidth = 0.3,
                   colour = "grey40") +
        geom_pointrange(aes(ymin = lo / rho, ymax = hi / rho),
                        position = position_dodge(width = 0.7),
                        linewidth = 0.3, size = 0.15) +
        facet_wrap(~data, nrow = 1) +
        scale_y_log10(breaks = c(0.5, 1, 2, 5, 10, 20)) +
        scale_colour_manual(values = okabe_ito[c(1, 2, 3)],
                            name = "Overdispersion") +
        scale_shape_manual(values = c(16, 1), name = "Estimate") +
        labs(x = NULL, y = "Estimate / truth") +
        theme_bench()
    s$cover <- wilson(round(s$robust_cover * s$datasets), s$datasets)
    p_cover <- ggplot(s, aes(design, cover$estimate, colour = truth)) +
        geom_hline(yintercept = 0.95, linetype = "dashed", linewidth = 0.3,
                   colour = "grey40") +
        geom_pointrange(aes(ymin = cover$lower, ymax = cover$upper),
                        position = position_dodge(width = 0.7),
                        linewidth = 0.3, size = 0.15) +
        facet_wrap(~data, nrow = 1) +
        scale_y_continuous(limits = c(0, 1),
                           labels = function(x) paste0(100 * x, "%")) +
        scale_colour_manual(values = okabe_ito[c(1, 2, 3)], guide = "none") +
        labs(x = NULL, y = "Coverage of the 95% interval\n(robust)") +
        theme_bench()
    tot <- stats::aggregate(ds[c("bb_null_05", "bin_null_05",
                                 "null_tested")],
                            list(scenario = ds$scenario), sum)
    tot <- merge(s, tot, by = "scenario")
    tot$w <- wilson(tot$bb_null_05.y, tot$null_tested)
    p_size <- ggplot(tot, aes(design, w$estimate, colour = truth)) +
        geom_hline(yintercept = 0.05, linetype = "dashed", linewidth = 0.3,
                   colour = "grey40") +
        geom_pointrange(aes(ymin = w$lower, ymax = w$upper),
                        position = position_dodge(width = 0.7),
                        linewidth = 0.3, size = 0.15) +
        facet_wrap(~data, nrow = 1) +
        scale_y_continuous(limits = c(0, NA),
                           labels = function(x) paste0(100 * x, "%")) +
        scale_colour_manual(values = okabe_ito[c(1, 2, 3)], guide = "none") +
        labs(x = "Which pairs the data hold",
             y = "Concordant pairs rejected\nat a nominal 5%") +
        theme_bench()
    fig <- p_bias / p_cover / p_size + plot_layout(guides = "collect")
    save_figure(tagged(fig) & theme(legend.position = "bottom"),
                paste0(tag, "estimate"), 150)
}

## ---- Sensitivity to the overdispersion ---------------------------------------
## panels: a concordant pairs rejected; b pairs 1.6-fold apart rejected

if (have(paste0(tag, "sensitivity"))) {
    d <- read_values(paste0(tag, "sensitivity"))
    d$cell <- factor(sprintf("Depth %s, frequency %s",
                             format(d$n, big.mark = ",", trim = TRUE),
                             pct(d$p)))
    ## the binomial test is the factor 0, drawn at the left of a log axis
    d$x <- ifelse(d$factor == 0, 0.125, d$factor)
    panel <- function(col, ylab, hline) {
        ggplot(d, aes(x, .data[[col]], colour = cell)) +
            (if (is.na(hline)) NULL else
                geom_hline(yintercept = hline, linetype = "dashed",
                           linewidth = 0.3, colour = "grey40")) +
            geom_line(linewidth = 0.5) + geom_point(size = 1.2) +
            scale_x_log10(breaks = c(0.125, 0.25, 0.5, 1, 2, 4),
                          labels = c("0\n(binomial)", "1/4", "1/2", "1",
                                     "2", "4")) +
            scale_y_continuous(limits = c(0, 1),
                               labels = function(x) paste0(100 * x, "%")) +
            scale_colour_manual(values = okabe_ito[c(1, 5, 2, 4)],
                                name = NULL) +
            guides(colour = guide_legend(nrow = 2)) +
            labs(x = "Overdispersion used / overdispersion of the data",
                 y = ylab) +
            theme_bench()
    }
    fig <- panel("null_rate", "Concordant pairs rejected at 5%", 0.05) +
        panel("shifted_rate", "Pairs 1.6-fold apart rejected at 5%", NA) +
        plot_layout(guides = "collect")
    save_figure(tagged(fig) & theme(legend.position = "bottom"),
                paste0(tag, "sensitivity"), 80)
}

## ---- Dilution controls --------------------------------------------------------
## panels: a marker frequencies in the two replicates; b markers flagged by
## each criterion; c overdispersion by template level

if (have("real_dilution_markers", "real_dilution_marker_rates",
         "real_dilution_marker_overdispersion")) {
    mk <- read_values("real_dilution_markers")
    both <- mk[mk$reported == "both", ]
    both$level <- factor(paste("Ct", both$ct))
    band <- data.frame(x = 10^seq(log10(0.01), log10(0.9),
                                  length.out = 200))
    p_scatter <- ggplot(both, aes(freq1, freq2)) +
        geom_abline(linewidth = 0.3, colour = "grey40") +
        geom_line(data = band, aes(x, x + 0.02), linetype = "dashed",
                  linewidth = 0.3, colour = "grey40") +
        geom_line(data = band[band$x > 0.021, , drop = FALSE],
                  aes(x, x - 0.02), linetype = "dashed", linewidth = 0.3,
                  colour = "grey40") +
        geom_point(aes(colour = level), size = 0.9, alpha = 0.8) +
        scale_x_log10(breaks = c(0.01, 0.03, 0.1, 0.3, 0.8), labels = pct) +
        scale_y_log10(breaks = c(0.01, 0.03, 0.1, 0.3, 0.8), labels = pct) +
        scale_colour_manual(values = okabe_ito[c(1, 2, 3)], name = NULL) +
        labs(x = "Marker frequency, replicate A",
             y = "Marker frequency, replicate B") +
        theme_bench()
    rates <- read_values("real_dilution_marker_rates")
    show <- c("fixed 2 points" = "Fixed,\n2 points",
              "fixed 5 points" = "Fixed,\n5 points",
              "binomial, p <= 0.05" = "Binomial",
              "beta-binomial, p <= 0.05" = "Beta-\nbinomial")
    r <- rates[rates$criterion %in% names(show) &
                   grepl("^(all|Ct)", rates$stratum), ]
    r$criterion <- factor(show[r$criterion], levels = show)
    r$stratum <- factor(ifelse(r$stratum == "all", "All levels", r$stratum),
                        levels = c("All levels", "Ct 23.6", "Ct 26",
                                   "Ct 28"))
    p_rates <- ggplot(r, aes(criterion, estimate, colour = stratum)) +
        geom_hline(yintercept = 0.05, linetype = "dashed", linewidth = 0.3,
                   colour = "grey40") +
        geom_pointrange(aes(ymin = lower, ymax = upper),
                        position = position_dodge(width = 0.6),
                        linewidth = 0.3, size = 0.15) +
        scale_y_continuous(limits = c(0, 1),
                           labels = function(x) paste0(100 * x, "%")) +
        scale_colour_manual(values = okabe_ito[c(7, 1, 2, 3)], name = NULL) +
        labs(x = NULL, y = "Genuine markers flagged") +
        theme_bench()
    rho <- read_values("real_dilution_marker_overdispersion")
    rho <- rho[!is.na(rho$ct), ]
    p_rho <- ggplot(rho, aes(ct, overdispersion)) +
        geom_pointrange(aes(ymin = lower, ymax = upper), linewidth = 0.4,
                        size = 0.2, colour = okabe_ito[1]) +
        scale_x_continuous(breaks = rho$ct) +
        scale_y_log10() +
        labs(x = "Cycle threshold of the mixture",
             y = "Overdispersion of the markers") +
        theme_bench()
    fig <- p_scatter + p_rates + p_rho + plot_layout(widths = c(1, 1.2, 0.8))
    save_figure(tagged(fig), "real_dilution", 80)
}

## ---- Bendall et al. ----------------------------------------------------------
## panels: a calls flagged against the overdispersion; b replicate spread
## against Ct; c variants shared within transmission pairs

if (have("real_bendall_flags_by_overdispersion", "real_bendall_overdispersion",
         "real_bendall_per_sample", "real_bendall_pair_sharing")) {
    cv <- read_values("real_bendall_flags_by_overdispersion")
    est <- read_values("real_bendall_overdispersion")
    rob <- est[est$method == "robust", ]
    ## the binomial test, overdispersion 0, is drawn at the left edge
    floor_x <- min(cv$overdispersion[cv$overdispersion > 0]) / 4
    cv$x <- pmax(cv$overdispersion, floor_x)
    long <- rbind(
        data.frame(x = cv$x, n = cv$flagged, what = "Flagged at FDR 5%"),
        data.frame(x = cv$x, n = cv$of_53_passed,
                   what = "Beyond 2 points, not flagged"))
    p_curve <- ggplot(long, aes(x, n, colour = what)) +
        annotate("rect", xmin = max(rob$lower, floor_x), xmax = rob$upper,
                 ymin = -Inf, ymax = Inf, fill = "grey85") +
        geom_vline(xintercept = rob$overdispersion, linewidth = 0.3,
                   colour = "grey40") +
        geom_line(linewidth = 0.5) + geom_point(size = 0.8) +
        scale_x_log10(breaks = c(floor_x, 1e-4, 1e-3, 1e-2, 0.05),
                      labels = c("0", "0.0001", "0.001", "0.01", "0.05")) +
        scale_colour_manual(values = okabe_ito[c(2, 1)], name = NULL) +
        guides(colour = guide_legend(ncol = 1)) +
        labs(x = "Overdispersion used", y = "Calls, of 159") +
        theme_bench()
    ps <- read_values("real_bendall_per_sample")
    p_ct <- ggplot(ps, aes(ct, pmax(mean_z2, 0.01))) +
        geom_point(size = 0.9, colour = okabe_ito[1], alpha = 0.8) +
        scale_y_log10(breaks = c(0.01, 0.1, 1, 10, 100),
                      labels = c("0.01", "0.1", "1", "10", "100")) +
        labs(x = "N gene cycle threshold of the sample",
             y = "Mean squared standardised\nreplicate difference") +
        theme_bench()
    pr <- read_values("real_bendall_pair_sharing")
    labels <- c("no replicate rule" = "None",
                "fixed 2 points" = "Fixed,\n2\npoints",
                "fixed 5 points" = "Fixed,\n5\npoints",
                "binomial, FDR 5%" = "Bino-\nmial",
                "beta-binomial, FDR 5%" = "Beta-\nbino-\nmial")
    pr$rule <- factor(labels[pr$rule], levels = labels)
    kinds <- c("Transmission pairs", "Shuffled within clade (mean, 97.5%)")
    long <- rbind(
        data.frame(rule = pr$rule, n = pr$shared_true_pairs,
                   hi = NA_real_, what = kinds[1L]),
        data.frame(rule = pr$rule, n = pr$shared_shuffled_mean,
                   hi = pr$shared_shuffled_q975, what = kinds[2L]))
    long$what <- factor(long$what, levels = kinds)
    p_pairs <- ggplot(long, aes(rule, n, colour = what)) +
        geom_linerange(aes(ymin = n, ymax = hi), na.rm = TRUE,
                       linewidth = 0.4,
                       position = position_dodge(width = 0.5)) +
        geom_point(size = 1.4, position = position_dodge(width = 0.5)) +
        scale_colour_manual(values = okabe_ito[c(7, 2)], name = NULL) +
        scale_y_continuous(limits = c(0, NA),
                           breaks = function(l) seq(0, ceiling(l[2L]))) +
        guides(colour = guide_legend(ncol = 1)) +
        labs(x = "Replicate rule", y = "Shared variants, all pairs") +
        theme_bench()
    fig <- p_curve + p_ct + p_pairs + plot_layout(widths = c(1.1, 0.9, 1.1))
    save_figure(tagged(fig), "real_bendall", 85)
}
