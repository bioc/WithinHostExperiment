#!/usr/bin/env Rscript
## write_benchmark_notes.R
##
## Writes benchmark_results.md in inst/scripts/concordance_benchmark from
## benchmark_results_template.md beside it. Every placeholder {{name}} in
## the template is replaced by a value computed here from the tables in
## benchmark_values in that directory, and every {{table:name}} by a table
## built from them. It simulates and tests nothing. Run from the package
## root of a clone, after benchmark_concordance.R, analyse_replicate_data.R,
## measure_scaling.R, check_against_rmutil.R and check_against_deepsnv.R:
##   Rscript inst/scripts/write_benchmark_notes.R
##
## The script stops when a table it reads is missing, when a placeholder
## has no value, and when a result that the vignette or the help page of
## estimateOverdispersion() quotes from the benchmark is no longer the
## recorded one.

if (!file.exists("DESCRIPTION") ||
    read.dcf("DESCRIPTION", fields = "Package")[1, 1] !=
        "WithinHostExperiment")
    stop("Run this script from the WithinHostExperiment package root.")

## --values=DIR reads the tables from another directory and --to=DIR writes
## to another one, for trying the script out without touching the committed
## file. --also=DIR also fills every <name>_template.md in DIR from the
## same values, writing <name>.md next to each.
args <- commandArgs(trailingOnly = TRUE)
arg_value <- function(name, default) {
    hit <- grep(paste0("^--", name, "="), args, value = TRUE)
    if (length(hit)) sub("^[^=]*=", "", hit[1L]) else default
}
if (length(grep("^--(values|to|also)=", args, invert = TRUE)))
    stop("Unknown argument(s): ",
         paste(grep("^--(values|to|also)=", args, invert = TRUE,
                    value = TRUE), collapse = " "))
BENCH <- file.path("inst", "scripts", "concordance_benchmark")
VALUES <- arg_value("values", file.path(BENCH, "benchmark_values"))
OUT_DIR <- arg_value("to", NA_character_)
ALSO <- arg_value("also", NA_character_)
TEMPLATES <- file.path(BENCH, "benchmark_results_template.md")
if (!is.na(ALSO)) {
    more <- list.files(ALSO, pattern = "_template\\.md$", full.names = TRUE)
    if (!length(more)) stop("no <name>_template.md in ", ALSO)
    TEMPLATES <- c(TEMPLATES, more)
}

rd <- function(name) {
    f <- file.path(VALUES, paste0(name, ".csv"))
    if (!file.exists(f)) stop("missing ", f)
    utils::read.csv(f, stringsAsFactors = FALSE, check.names = FALSE)
}

## ---- Formats ------------------------------------------------------------------

## a share as a percentage, without the sign and with it
pp <- function(x, d = 1) formatC(100 * x, format = "f", digits = d)
pct <- function(x, d = 1) paste0(pp(x, d), "%")
pct_range <- function(x, d = 1) {
    x <- x[!is.na(x)]
    if (pp(min(x), d) == pp(max(x), d)) return(pct(min(x), d))
    paste0(pct(min(x), d), " to ", pct(max(x), d))
}
## whole numbers with thousands separators
n0 <- function(x) format(round(x), big.mark = ",", scientific = FALSE,
                         trim = TRUE)
## k significant digits, never in scientific notation
sg <- function(x, k = 2) vapply(x, function(z)
    if (is.na(z)) "--" else format(signif(z, k), scientific = FALSE,
                                   trim = TRUE), "")
sg_range <- function(x, k = 2) paste0(sg(min(x), k), " to ", sg(max(x), k))
fx <- function(x, d = 2) formatC(x, format = "f", digits = d)
fx_range <- function(x, d = 2) paste0(fx(min(x), d), " to ", fx(max(x), d))
## a p-value: never printed as 0
pv <- function(x) if (x < 0.001) "< 0.001" else fx(x, 3)

md_table <- function(d, align = NULL) {
    if (is.null(align)) align <- c("l", rep("r", ncol(d) - 1L))
    rule <- ifelse(align == "l", "---", "---:")
    rows <- apply(as.matrix(d), 1L, function(r)
        paste0("| ", paste(r, collapse = " | "), " |"))
    paste(c(paste0("| ", paste(names(d), collapse = " | "), " |"),
            paste0("|", paste(rule, collapse = "|"), "|"), rows),
          collapse = "\n")
}

v <- list()      # values, by placeholder name
tab <- list()    # tables, by placeholder name
design_label <- c(none = "No limit", both = "Limit, both report",
                  either = "Limit, at least one reports")

## ---- Simulation A: calibration with the overdispersion known ------------------

g <- rd("sim_calibration_grid")
eq <- g[g$n1 == g$n2, ]
v$a.per_cell <- n0(max(eq$kept))
v$a.se05 <- fx(100 * sqrt(0.05 * 0.95 / max(eq$kept)), 2)
v$a.cells <- nrow(eq)
v$a.unfilled <- sum(!eq$filled)
## the cells that never reached their number of pairs, by kind
unfilled <- eq[!eq$filled, ]
and <- function(x) if (length(x) < 2L) x else
    paste(paste(x[-length(x)], collapse = ", "), "and", x[length(x)])
v$a.unfilled.what <- if (!nrow(unfilled)) "none" else {
    kind <- sprintf("%s replicates at a frequency of %s, %s",
                    ifelse(unfilled$rho > 0, "overdispersed", "binomial"),
                    pct(unfilled$p, 0),
                    ifelse(unfilled$design == "both",
                           "both replicates to reach the limit",
                           "one replicate to reach the limit"))
    paste(vapply(unique(kind), function(k) sprintf(
        "%s (depth%s %s)", k, if (sum(kind == k) > 1L) "s" else "",
        and(n0(sort(unfilled$n1[kind == k])))), ""), collapse = "; ")
}
if (any(unfilled$design == "none"))
    stop("a cell without a detection limit was not filled")

depth_names <- n0(sort(unique(eq$n1)))
freq_names <- pct(sort(unique(eq$p)), 0)
## depth by frequency, each cell built by 'cell' from the grid row
grid_table <- function(s, cell) {
    m <- matrix("--", length(depth_names), length(freq_names),
                dimnames = list(depth_names, freq_names))
    for (k in seq_len(nrow(s)))
        if (s$filled[k])
            m[n0(s$n1[k]), pct(s$p[k], 0)] <- cell(s[k, ])
    md_table(data.frame(Depth = rownames(m), m, check.names = FALSE))
}
bb <- function(design, rho = 0.003) eq[eq$rho == rho & eq$design == design, ]
for (d in c("none", "both", "either")) {
    s <- bb(d)
    f <- s[s$filled, ]
    tab[[paste0("a.bb.", d)]] <- grid_table(s, function(r) paste(
        pp(r$betabinom_01, 1), pp(r$betabinom_05, 1), pp(r$betabinom_10, 1),
        sep = " / "))
    for (lv in c("01", "05", "10"))
        v[[paste0("a.bb", lv, ".", d)]] <-
            pct_range(f[[paste0("betabinom_", lv)]], 1)
    top <- f[which.max(f$betabinom_05), ]
    v[[paste0("a.bb05.", d, ".max")]] <- pct(top$betabinom_05, 1)
    v[[paste0("a.bb05.", d, ".max_at")]] <- sprintf(
        "depth %s, frequency %s", n0(top$n1), pct(top$p, 0))
    ## the cells at 5% frequency or more and depth 300 or more, where
    ## neither the limit nor a handful of reads holds the test back
    core <- f[f$p >= 0.05 & f$n1 >= 300, ]
    v[[paste0("a.bb05.", d, ".core")]] <- pct_range(core$betabinom_05, 1)
}
all_bb <- eq[eq$rho == 0.003 & eq$filled, ]
for (lv in c("01", "05", "10"))
    v[[paste0("a.bb", lv, ".max")]] <-
        pct(max(all_bb[[paste0("betabinom_", lv)]]), 1)
v$a.bb.cells <- nrow(all_bb)
v$a.bb05.max_se <- fx((max(all_bb$betabinom_05) - 0.05) /
                          sqrt(0.05 * 0.95 / max(eq$kept)), 1)
## binomial replicates: the two tests are one
b0 <- eq[eq$rho == 0 & eq$filled, ]
for (lv in c("01", "05", "10"))
    v[[paste0("a.bin0.", lv)]] <- pct_range(b0[[paste0("binomial_", lv)]], 1)
## the binomial test and the fixed rules on overdispersed replicates
s <- bb("none")
tab$a.bin.none <- grid_table(s, function(r) pp(r$binomial_05, 1))
tab$a.fixed2.none <- grid_table(s, function(r) pp(r$fixed2_rate, 1))
tab$a.fixed5.none <- grid_table(s, function(r) pp(r$fixed5_rate, 1))
for (n in c(100, 1000, 10000))
    v[[paste0("a.bin05.depth", n)]] <- pct_range(s$binomial_05[s$n1 == n], 0)
v$a.fixed2.range <- pct_range(s$fixed2_rate, 0)
v$a.fixed5.range <- pct_range(s$fixed5_rate, 0)
v$a.fixed2.p50 <- pct_range(s$fixed2_rate[s$p == 0.5], 0)
v$a.fixed5.p50 <- pct_range(s$fixed5_rate[s$p == 0.5], 0)
v$a.fixed2.p01 <- pct_range(s$fixed2_rate[s$p == 0.01], 0)
v$a.fixed2.p05 <- pct_range(s$fixed2_rate[s$p == 0.05], 0)
s0 <- eq[eq$rho == 0 & eq$design == "none", ]
v$a.fixed2.binomial <- pct_range(s0$fixed2_rate, 0)
v$a.fixed2.binomial.deep <- pct_range(s0$fixed2_rate[s0$n1 >= 3000], 1)
## unequal depths
un <- g[g$n1 != g$n2, ]
v$a.unequal.depths <- paste(n0(un$n1[1L]), "and", n0(un$n2[1L]))
v$a.unequal.bb05 <- pct_range(un$betabinom_05[un$rho > 0], 1)
v$a.unequal.bin0 <- pct_range(un$binomial_05[un$rho == 0], 1)
v$a.unequal.bin <- pct_range(un$binomial_05[un$rho > 0], 0)
## the tail of the pooled distribution of p-values
e <- rd("sim_calibration_pvalue_ecdf")
tail_at <- function(th) {
    r <- e[e$rho == 0.003 & abs(e$threshold - th) < th * 1e-6, ]
    if (nrow(r) != 3L) stop("threshold ", th, " not tabulated")
    paste0(sg(min(r$betabinom), 2), " to ", sg(max(r$betabinom), 2))
}
v$a.tail.001 <- tail_at(1e-3)
v$a.tail.0001 <- tail_at(1e-4)

## ---- Simulation B: the overdispersion estimated ----------------------------------

s <- rd("sim_estimate_summary")
s$ratio <- s$robust_median / s$rho
s$ratio_lo <- s$robust_q10 / s$rho
s$ratio_hi <- s$robust_q90 / s$rho
s$lik_ratio <- s$likelihood_median / s$rho
v$b.datasets <- n0(max(s$datasets))
v$b.pairs <- n0(stats::median(s$pairs))
clean <- s[s$contam == 0 & s$rho_spread == 1 & s$rho > 0, ]
zero <- s[s$rho == 0, ]
dirty <- s[s$contam > 0, ]
vary <- s[s$rho_spread > 1, ]
by_design <- function(d, x) d[order(match(d$design, names(design_label)),
                                    d$rho), x, drop = FALSE]
cl <- by_design(clean, names(clean))
tab$b.clean <- md_table(data.frame(
    `Pairs kept` = design_label[cl$design],
    Overdispersion = sg(cl$rho, 1),
    `Estimate / truth, median` = fx(cl$ratio),
    `10% to 90%` = paste(fx(cl$ratio_lo), "to", fx(cl$ratio_hi)),
    `Interval covers` = pct(cl$robust_cover, 1),
    `Rejected at 1%` = pct(cl$bb_null_01, 2),
    `at 5%` = pct(cl$bb_null_05, 1),
    `at 10%` = pct(cl$bb_null_10, 1),
    check.names = FALSE))
for (d in names(design_label))
    v[[paste0("b.clean.ratio.", d)]] <- fx_range(clean$ratio[clean$design == d])
v$b.clean.ratio <- fx_range(clean$ratio)
v$b.clean.cover <- pct_range(clean$robust_cover, 0)
v$b.clean.cover.none <- pct_range(clean$robust_cover[clean$design == "none"], 0)
v$b.clean.cover.limit <- pct_range(clean$robust_cover[clean$design != "none"], 0)
v$b.clean.null01 <- pct_range(clean$bb_null_01, 2)
v$b.clean.null05 <- pct_range(clean$bb_null_05, 1)
v$b.clean.null10 <- pct_range(clean$bb_null_10, 1)
v$b.zero.q90 <- sg(max(zero$robust_q90), 1)
v$b.zero.null05 <- pct_range(zero$bb_null_05, 1)
v$b.zero.cover <- pct_range(zero$robust_cover, 1)
## three criteria on the concordant pairs of the same data sets
nul <- by_design(s[s$contam == 0 & s$rho_spread == 1, ], names(s))
tab$b.null <- md_table(data.frame(
    `Pairs kept` = design_label[nul$design],
    Overdispersion = sg(nul$rho, 1),
    `Fixed, 2 points` = pct(nul$fixed2_null_rate, 1),
    `Fixed, 5 points` = pct(nul$fixed5_null_rate, 1),
    `Binomial, 5% level` = pct(nul$bin_null_05, 1),
    `Beta-binomial, 5% level` = pct(nul$bb_null_05, 1),
    check.names = FALSE))
for (r in c(0, 0.001, 0.003, 0.01)) {
    k <- nul[nul$rho == r, ]
    nm <- sub("0\\.", "", format(r, scientific = FALSE))
    v[[paste0("b.fixed2.null.", nm)]] <- pct_range(k$fixed2_null_rate, 0)
    v[[paste0("b.fixed5.null.", nm)]] <- pct_range(k$fixed5_null_rate, 1)
    v[[paste0("b.bin.null.", nm)]] <- pct_range(k$bin_null_05, 0)
}
## data sets with discordant pairs
dr <- dirty[order(dirty$kind == "shifted",
                  match(dirty$design, names(design_label)), dirty$rho), ]
kind_label <- c(unrelated = "Unrelated", shifted = "2.5-fold apart")
tab$b.dirty <- md_table(data.frame(
    `Discordant pairs` = kind_label[dr$kind],
    `Pairs kept` = design_label[dr$design],
    Overdispersion = sg(dr$rho, 1),
    `Robust / truth` = fx(dr$ratio),
    `Interval covers` = pct(dr$robust_cover, 1),
    `Share set aside` = pct(dr$share_mean, 0),
    `Likelihood / truth` = fx(dr$lik_ratio, 1),
    `Concordant rejected at 5%` = pct(dr$bb_null_05, 1),
    check.names = FALSE), align = c("l", "l", rep("r", 6)))
tab$b.decide <- md_table(data.frame(
    `Discordant pairs` = kind_label[dr$kind],
    `Pairs kept` = design_label[dr$design],
    Overdispersion = sg(dr$rho, 1),
    `Beta-binomial` = paste(pct(dr$bb_fdp, 0), "/", pct(dr$bb_power, 0)),
    Binomial = paste(pct(dr$bin_fdp, 0), "/", pct(dr$bin_power, 0)),
    `Fixed, 2 points` = paste(pct(dr$fixed2_fdp, 0), "/",
                              pct(dr$fixed2_power, 0)),
    `Fixed, 5 points` = paste(pct(dr$fixed5_fdp, 0), "/",
                              pct(dr$fixed5_power, 0)),
    check.names = FALSE), align = c("l", "l", rep("r", 5)))
v$b.dirty.share <- "15%"
v$b.dirty.ratio <- fx_range(dirty$ratio)
## the two scenarios in which the robust estimate was furthest off
scenario_of <- function(k) sprintf(
    "%s pairs, %s, overdispersion %s",
    c(unrelated = "unrelated", shifted = "shifted")[[k$kind]],
    tolower(design_label[[k$design]]), sg(k$rho, 1))
low <- dirty[which.min(dirty$ratio), ]
high <- dirty[which.max(dirty$ratio), ]
v$b.dirty.low <- sprintf("%s times the truth (%s)", fx(low$ratio),
                         scenario_of(low))
v$b.dirty.high <- sprintf("%s times (%s)", fx(high$ratio),
                          scenario_of(high))
v$b.dirty.lik <- paste0(fx(min(dirty$lik_ratio), 1), " to ",
                        fx(max(dirty$lik_ratio), 0))
v$b.dirty.cover <- pct_range(dirty$robust_cover, 0)
v$b.dirty.lik.cover <- pct_range(dirty$likelihood_cover, 1)
v$b.dirty.setaside <- pct_range(dirty$share_mean, 0)
v$b.dirty.null05 <- pct_range(dirty$bb_null_05, 1)
v$b.dirty.fdp.bb <- pct_range(dirty$bb_fdp, 1)
v$b.dirty.power.bb <- pct_range(dirty$bb_power, 0)
v$b.dirty.fdp.bin <- pct_range(dirty$bin_fdp, 0)
v$b.dirty.power.bin <- pct_range(dirty$bin_power, 0)
v$b.dirty.fdp.fixed2 <- pct_range(dirty$fixed2_fdp, 0)
v$b.dirty.power.fixed2 <- pct_range(dirty$fixed2_power, 0)
v$b.dirty.fdp.fixed5 <- pct_range(dirty$fixed5_fdp, 0)
v$b.dirty.power.fixed5 <- pct_range(dirty$fixed5_power, 0)
steady <- s[s$rho_spread == 1, ]
v$b.all.null05 <- pct_range(steady$bb_null_05, 1)
v$b.all.null01 <- pct_range(steady$bb_null_01, 2)
v$b.all.null10 <- pct_range(steady$bb_null_10, 1)
v$b.all.cover <- pct_range(steady$robust_cover[steady$rho > 0], 0)
worst <- steady[which.max(steady$bb_null_05), ]
v$b.all.null05.max_at <- sprintf(
    "overdispersion %s, %s, %s", sg(worst$rho, 1),
    tolower(design_label[worst$design]),
    if (worst$contam > 0) paste("15% of pairs", worst$kind) else
        "no discordant pairs")
v$b.all.null05.max_ratio <- fx(worst$ratio)
v$b.seconds.none <- fx(stats::median(s$seconds_median[s$design == "none"]), 0)
v$b.seconds.limit <- fx(stats::median(s$seconds_median[s$design != "none"]), 0)
## the overdispersion differing between samples
for (d in vary$design) {
    k <- vary[vary$design == d, ]
    v[[paste0("b.vary.null05.", d)]] <- pct(k$bb_null_05, 1)
    v[[paste0("b.vary.null01.", d)]] <- pct(k$bb_null_01, 1)
    v[[paste0("b.vary.ratio.", d)]] <- fx(k$ratio)
}
third <- rd("sim_estimate_varying_overdispersion")
for (lv in c("low", "middle", "high"))
    v[[paste0("b.vary.", lv)]] <- pct_range(third$rate_05[third$third == lv], 1)
v$b.vary.spread <- n0(max(s$rho_spread)^2)
## rejections by depth and frequency with the estimate
gr <- rd("sim_estimate_calibration_grid")
gr <- gr[gr$rho == 0.003 & gr$rho_spread == 1 & gr$contam == 0, ]
MIN_CELL <- 500
depth_band <- function(d) paste(n0(d$depth_from), "to", n0(d$depth_to))
freq_band <- function(d) paste(pct(d$freq_from, 0), "to", pct(d$freq_to, 0))
for (d in names(design_label)) {
    k <- gr[gr$design == d, ]
    k <- k[order(-k$depth_from, k$freq_from), ]
    cols <- unique(freq_band(k[order(k$freq_from), ]))
    rows <- unique(depth_band(k))
    m <- matrix("--", length(rows), length(cols), dimnames = list(rows, cols))
    ok <- k$tested >= MIN_CELL
    m[cbind(depth_band(k)[ok], freq_band(k)[ok])] <- pp(k$rate_05[ok], 1)
    tab[[paste0("b.grid.", d)]] <-
        md_table(data.frame(Depth = rownames(m), m, check.names = FALSE))
}
v$b.grid.min <- n0(MIN_CELL)
v$b.grid.range <- pct_range(gr$rate_05[gr$tested >= MIN_CELL], 1)
v$b.grid.cells <- sum(gr$tested >= MIN_CELL)
v$b.grid.tested <- paste(n0(min(gr$tested[gr$tested >= MIN_CELL])), "to",
                         n0(max(gr$tested)))
v$b.grid.se <- fx(100 * sqrt(0.05 * 0.95 /
                                 min(gr$tested[gr$tested >= MIN_CELL])), 1)

## ---- Simulation E: the overdispersion misjudged ---------------------------------

d <- rd("sim_sensitivity")
d$cell_label <- sprintf("depth %s, %s", n0(d$n), pct(d$p, 0))
factors <- sort(unique(d$factor))
factor_label <- c("0" = "0 (binomial)", "0.25" = "1/4", "0.5" = "1/2",
                  "1" = "1", "2" = "2", "4" = "4")
wide <- function(col) {
    m <- sapply(unique(d$cell_label), function(cl)
        pct(d[[col]][d$cell_label == cl][order(d$factor[d$cell_label == cl])],
            1))
    md_table(data.frame(`Used / true` = factor_label[as.character(factors)],
                        m, check.names = FALSE))
}
tab$e.null <- wide("null_rate")
tab$e.shifted <- wide("shifted_rate")
for (f in factors) {
    nm <- sub("\\.", "", as.character(f))
    v[[paste0("e.null.f", nm)]] <- pct_range(d$null_rate[d$factor == f], 1)
    v[[paste0("e.shift.f", nm)]] <- pct_range(d$shifted_rate[d$factor == f], 0)
}
v$e.per_cell <- n0(max(d$tested))

## ---- Simulation C: discrimination -------------------------------------------------

r <- rd("sim_roc_summary")
rule_label <- c(
    fixed_fail = "Fixed difference, a silent replicate fails",
    fixed_zero = "Fixed difference, a silent replicate read as 0",
    fixed_skip = "Fixed difference, a silent replicate not compared",
    binomial = "Binomial test",
    betabinom = "Beta-binomial test",
    betabinom_low = "Beta-binomial, a third of the overdispersion",
    betabinom_high = "Beta-binomial, three times the overdispersion",
    betabinom_fail = "Beta-binomial, a silent replicate fails")
all_rows <- r[r$stratum == "all", ]
all_rows <- all_rows[match(names(rule_label), all_rows$rule), ]
tab$c.overall <- md_table(data.frame(
    Ranking = rule_label[all_rows$rule],
    `Area under the curve` = fx(all_rows$auc, 3),
    `Artefacts flagged at 1%` = pct(all_rows$tpr_at_01, 0),
    `at 5%` = pct(all_rows$tpr_at_05, 0),
    `at 10%` = pct(all_rows$tpr_at_10, 0), check.names = FALSE))
v$c.pairs <- n0(all_rows$pairs[1L])
v$c.genuine <- n0(all_rows$genuine[1L])
v$c.artefacts <- n0(all_rows$artefacts[1L])
at <- function(stratum, rule, col = "tpr_at_05")
    r[[col]][r$stratum == stratum & r$rule == rule]
for (k in c("fixed_fail", "fixed_zero", "fixed_skip", "binomial", "betabinom",
            "betabinom_low", "betabinom_high", "betabinom_fail")) {
    v[[paste0("c.auc.", k)]] <- fx(at("all", k, "auc"), 3)
    v[[paste0("c.at05.", k)]] <- pct(at("all", k), 0)
    v[[paste0("c.at01.", k)]] <- pct(at("all", k, "tpr_at_01"), 0)
}
shown <- c("fixed_fail", "fixed_zero", "binomial", "betabinom",
           "betabinom_fail")
strata_table <- function(prefix, first) {
    st <- unique(r$stratum[startsWith(r$stratum, prefix)])
    m <- sapply(shown, function(k) vapply(st, function(x)
        pct(at(x, k), 0), ""))
    label <- sub(paste0("^", prefix, " "), "", st)
    known <- c(one_library = "In one library only",
               unrelated = "At unrelated frequencies")
    label <- ifelse(label %in% names(known), known[label], label)
    out <- data.frame(label, m, check.names = FALSE)
    names(out) <- c(first, c("Fixed, silent fails", "Fixed, silent as 0",
                             "Binomial", "Beta-binomial",
                             "Beta-binomial, silent fails"))
    md_table(out)
}
tab$c.freq <- strata_table("frequency", "Higher of the two frequencies")
tab$c.depth <- strata_table("depth", "Depth (harmonic mean)")
tab$c.kind <- strata_table("artefact", "Artefact")
tab$c.error <- strata_table("error", "Error rate of the clean library")
for (band in c("2-5%", "5-10%", "10-25%", "25% and above")) {
    nm <- sub("%.*$", "", sub("-.*$", "", band))
    for (k in shown)
        v[[paste0("c.band", nm, ".", k)]] <-
            pct(at(paste("frequency", band), k), 0)
}
for (k in shown) {
    v[[paste0("c.kind.one.", k)]] <- pct(at("artefact one_library", k), 0)
    v[[paste0("c.kind.unrel.", k)]] <- pct(at("artefact unrelated", k), 0)
    v[[paste0("c.depth.range.", k)]] <- pct_range(vapply(
        unique(r$stratum[startsWith(r$stratum, "depth")]),
        function(x) at(x, k), numeric(1)), 0)
}
v$c.error.auc <- fx_range(vapply(
    unique(r$stratum[startsWith(r$stratum, "error")]),
    function(x) at(x, "betabinom", "auc"), numeric(1)), 3)
op <- rd("sim_roc_operating_points")
op_label <- c(
    "fixed 2 points, silent replicate fails" =
        "Tolerance of 2 points, a silent replicate fails",
    "fixed 5 points, silent replicate fails" =
        "Tolerance of 5 points, a silent replicate fails (the default)",
    "fixed 5 points, silent replicate not compared" =
        "Tolerance of 5 points, a silent replicate not compared",
    "binomial, FDR 5%" =
        "Binomial test, FDR 5%, a silent replicate below the limit",
    "beta-binomial, FDR 5%" =
        "Beta-binomial test, FDR 5%, a silent replicate below the limit",
    "beta-binomial, FDR 5%, silent replicate fails" =
        "Beta-binomial test, FDR 5%, a silent replicate fails")
if (!setequal(op$rule, names(op_label)))
    stop("unexpected rules among the operating points")
tab$c.op <- md_table(data.frame(
    Rule = op_label[op$rule],
    `Genuine variants flagged` = pct(op$genuine_flagged, 1),
    `One-library artefacts flagged` = pct(op$one_library_flagged, 1),
    `Unrelated artefacts flagged` = pct(op$unrelated_flagged, 1),
    `Share of the flags on genuine variants` =
        pct(op$share_of_flags_genuine, 0), check.names = FALSE))
op_key <- c("fixed 2 points, silent replicate fails" = "fixed2",
            "fixed 5 points, silent replicate fails" = "fixed5",
            "fixed 5 points, silent replicate not compared" = "fixed5skip",
            "binomial, FDR 5%" = "bin",
            "beta-binomial, FDR 5%" = "bb",
            "beta-binomial, FDR 5%, silent replicate fails" = "bbfail")
if (!setequal(op$rule, names(op_key)))
    stop("unexpected rules among the operating points")
for (i in seq_len(nrow(op))) {
    k <- op_key[[op$rule[i]]]
    v[[paste0("c.op.", k, ".genuine")]] <- pct(op$genuine_flagged[i], 1)
    v[[paste0("c.op.", k, ".one")]] <- pct(op$one_library_flagged[i], 1)
    v[[paste0("c.op.", k, ".unrel")]] <- pct(op$unrelated_flagged[i], 1)
}
one <- rd("sim_roc_one_only_share")
for (k in c("genuine", "one_library", "unrelated"))
    v[[paste0("c.one.", k)]] <- pct(one$Freq[one$kind == k & one$one_only], 0)

## ---- Simulation D: calls reported by one replicate --------------------------------

f <- rd("sim_silent_replicate_flags")
f <- f[f$rho == 0.003, ]
show <- f[f$one_only >= 50, ]
show <- show[order(show$n, show$p), ]
tab$d.flags <- md_table(data.frame(
    Depth = paste("about", n0(show$n)),
    Frequency = pct(show$p, 1),
    `Reported by one replicate` = pct(show$one_only_share, 0),
    `Intersection rule` = pct(show$fail_rule_rate, 0),
    `As 0, tolerance 2 points` = pct(show$zero_fixed2_rate, 0),
    `As 0, tolerance 5 points` = pct(show$zero_fixed5_rate, 0),
    `As 0, beta-binomial` = pct(show$zero_model_rate, 0),
    `Below the limit` = pct(show$censored_rate, 1),
    `Below the limit, depth unrecorded` =
        pct(show$censored_depth_unknown_rate, 1), check.names = FALSE))
for (p in c(0.01, 0.015, 0.02, 0.03, 0.05)) {
    k <- f[abs(f$p - p) < 1e-9, ]
    nm <- sub("\\.", "", format(100 * p))
    v[[paste0("d.share.p", nm)]] <- pct_range(k$one_only_share, 0)
    v[[paste0("d.cens.p", nm)]] <- pct_range(k$censored_rate, 1)
}
low <- f[f$p <= 0.02 + 1e-9, ]
v$d.cens.low <- pct_range(low$censored_rate, 1)
v$d.zero2.low <- pct_range(low$zero_fixed2_rate, 0)
v$d.zeromodel.low <- pct_range(low$zero_model_rate, 0)
v$d.both.censored <- pct_range(f$both_censored_rate[f$both_n >= 1000], 1)
v$d.per_cell <- n0(max(f$kept))
est <- rd("sim_silent_replicate_estimates")
reading_label <- c(censored = "A count below the limit",
                   dropped_modelled = "Dropped, the selection modelled",
                   dropped_ignored = "Dropped, the selection ignored",
                   as_zero = "Read as a count of 0")
m <- sapply(sort(unique(est$rho)), function(rho)
    fx(est$ratio[est$rho == rho][match(names(reading_label),
                                       est$reading[est$rho == rho])]))
colnames(m) <- paste("Overdispersion", sg(sort(unique(est$rho)), 1))
tab$d.est <- md_table(data.frame(
    `Reading of the silent replicate` = unname(reading_label), m,
    check.names = FALSE))
for (k in names(reading_label))
    v[[paste0("d.est.", k)]] <- fx_range(est$ratio[est$reading == k])
v$d.est.one_only <- pct_range(est$one_only_share, 0)
v$d.est.datasets <- n0(max(est$datasets))

## ---- Measured data ------------------------------------------------------------------

real <- rd("real_values")
val <- function(part, quantity) {
    hit <- real$value[real$part == part & real$quantity == quantity]
    if (length(hit) != 1L)
        stop("real_values.csv: ", length(hit), " values for '", part, " / ",
             quantity, "'")
    hit
}
num <- function(part, quantity) {
    x <- suppressWarnings(as.numeric(val(part, quantity)))
    if (is.na(x)) stop("not a number: ", part, " / ", quantity)
    x
}
dil <- function(q) num("dilution", q)
ben <- function(q) num("bendall", q)

v$r.rows <- n0(dil("rows imported, substitutions and indels"))
v$r.sites <- n0(dil("substitution sites"))
v$r.limit <- pct(dil("lowest reported frequency"), 0)
v$r.depth <- n0(dil("median depth of the calls"))
v$r.comparisons <- n0(dil("marker comparisons"))
v$r.both <- n0(dil("markers reported by both replicates"))
v$r.one <- n0(dil("markers reported by one replicate only"))
rates <- rd("real_dilution_marker_rates")
crit <- c("fixed 2 points" = "Fixed tolerance, 2 points",
          "fixed 5 points" = "Fixed tolerance, 5 points",
          "binomial, p <= 0.05" = "Binomial test, p at most 0.05",
          "binomial, FDR 5%" = "Binomial test, FDR 5%",
          "beta-binomial, p <= 0.05" = "Beta-binomial test, p at most 0.05",
          "beta-binomial, FDR 5%" = "Beta-binomial test, FDR 5%",
          "beta-binomial in-sample, p <= 0.05" =
              "Beta-binomial, overdispersion fitted to the same markers")
strata <- c("all", "Ct 23.6", "Ct 26", "Ct 28")
cell <- function(st, cr, interval = FALSE) {
    k <- rates[rates$stratum == st & rates$criterion == cr, ]
    if (nrow(k) != 1L) stop("marker rates: ", st, " / ", cr)
    out <- sprintf("%d of %d (%s)", k$flagged, k$of, pct(k$estimate, 0))
    if (interval)
        out <- sprintf("%s, %s to %s", out, pct(k$lower, 0), pct(k$upper, 0))
    out
}
m <- sapply(strata, function(st) vapply(names(crit), function(cr)
    cell(st, cr, st == "all"), ""))
colnames(m) <- c("All mixtures, with 95% interval", "Ct 23.6", "Ct 26",
                 "Ct 28")
tab$r.markers <- md_table(data.frame(Criterion = unname(crit), m,
                                     check.names = FALSE))
rate_of <- function(cr, st = "all")
    rates[rates$stratum == st & rates$criterion == cr, ]
for (k in list(c("fixed2", "fixed 2 points"), c("fixed5", "fixed 5 points"),
               c("bin", "binomial, p <= 0.05"),
               c("binfdr", "binomial, FDR 5%"),
               c("bb", "beta-binomial, p <= 0.05"),
               c("bbfdr", "beta-binomial, FDR 5%"),
               c("bbin", "beta-binomial in-sample, p <= 0.05"))) {
    x <- rate_of(k[2L])
    v[[paste0("r.", k[1L], ".n")]] <- n0(x$flagged)
    v[[paste0("r.", k[1L], ".pct")]] <- pct(x$estimate, 0)
    v[[paste0("r.", k[1L], ".pct1")]] <- pct(x$estimate, 1)
    v[[paste0("r.", k[1L], ".ci")]] <- paste(pct(x$lower, 1), "to",
                                             pct(x$upper, 1))
    v[[paste0("r.", k[1L], ".byct")]] <- paste(vapply(
        strata[-1L], function(st) pct(rate_of(k[2L], st)$estimate, 0), ""),
        collapse = ", ")
}
for (k in list(c("rule", "intersection rule, one replicate silent"),
               c("bin", "binomial, one replicate silent, p <= 0.05"),
               c("bb", "beta-binomial, one replicate silent, p <= 0.05")))
    v[[paste0("r.one.", k[1L])]] <- n0(rate_of(k[2L])$flagged)
mo <- rd("real_dilution_marker_overdispersion")
self <- rd("real_dilution_self_overdispersion")
capital <- function(x) paste0(toupper(substr(x, 1L, 1L)),
                              substr(x, 2L, nchar(x)))
tab$r.rho <- md_table(data.frame(
    Mixtures = capital(mo$set), `Marker pairs` = n0(mo$n_pairs),
    `Mixtures used` = n0(mo$n_groups),
    `Overdispersion of the markers` = sg(mo$overdispersion, 2),
    `95% interval` = paste(sg(mo$lower, 2), "to", sg(mo$upper, 2)),
    `From all calls of the level, robust` = ifelse(
        is.na(mo$ct), "--", sg(self$overdispersion[match(mo$ct, self$ct)],
                                2)),
    check.names = FALSE))
for (ct in c(23.6, 26, 28)) {
    nm <- sub("\\.", "", as.character(ct))
    k <- mo[!is.na(mo$ct) & mo$ct == ct, ]
    v[[paste0("r.rho.ct", nm)]] <- sg(k$overdispersion, 2)
    v[[paste0("r.rho.ct", nm, ".ci")]] <- paste(sg(k$lower, 2), "to",
                                                sg(k$upper, 2))
    v[[paste0("r.self.ct", nm)]] <-
        sg(self$overdispersion[self$ct == ct], 2)
}
v$r.rho.all <- sg(mo$overdispersion[is.na(mo$ct)], 2)
v$r.rho.fold <- fx(max(mo$overdispersion[!is.na(mo$ct)]) /
                       min(mo$overdispersion[!is.na(mo$ct)]), 1)
v$r.self.ratio <- fx_range(self$overdispersion /
    mo$overdispersion[match(self$ct, mo$ct)])
v$r.z2 <- fx(dil("median binomial z squared of the markers"), 1)
v$r.same_sign <- pct(dil("share of them differing in the same direction"), 0)
v$r.within_pairs <- n0(dil("marker pairs within a mixture"))
v$r.cv.markers <- fx(dil("median coefficient of variation between markers"))
v$r.cv.replicates <-
    fx(dil("median coefficient of variation between replicates"))
v$r.cor <- fx(dil("correlation of a marker's deviation in the two replicates"))
v$r.other <- n0(dil("other calls below 90%"))
v$r.other.both <- n0(dil("of them reported by both replicates"))
v$r.other.one <- n0(dil("of them reported by one replicate only"))
sup <- rd("real_dilution_support")
tab$r.support <- md_table(data.frame(
    Calls = capital(sup$class), Number = n0(sup$calls),
    `Reported in other mixtures` = n0(sup$supported),
    Share = ifelse(sup$calls >= 20, pct(sup$share, 0), "--"),
    check.names = FALSE))
sup_of <- function(cl) sup[sup$class == cl, ]
for (k in list(c("both", "both replicates"), c("one", "one replicate only"),
               c("bbpass", "both replicates, beta-binomial passes"),
               c("bbflag", "both replicates, beta-binomial flags"),
               c("onepass", "one replicate, beta-binomial passes"),
               c("oneflag", "one replicate, beta-binomial flags"),
               c("binpass", "both replicates, binomial passes"),
               c("binflag", "both replicates, binomial flags"),
               c("in2", "both replicates, within 2 points"),
               c("out2", "both replicates, beyond 2 points"),
               c("in5", "both replicates, within 5 points"),
               c("out5", "both replicates, beyond 5 points"))) {
    x <- sup_of(k[2L])
    v[[paste0("r.sup.", k[1L], ".n")]] <- n0(x$calls)
    v[[paste0("r.sup.", k[1L], ".yes")]] <- n0(x$supported)
    v[[paste0("r.sup.", k[1L], ".pct")]] <- pct(x$share, 0)
}
v$r.sup.diff <- sprintf("%s (%s to %s)",
    fx(dil("support difference: both replicates minus one replicate only")),
    fx(dil("support difference lower: both replicates")),
    fx(dil("support difference upper: both replicates")))
v$r.sup.diff5 <- sprintf("%s (%s to %s)",
    fx(dil(paste("support difference: both replicates, within 5 points",
                 "minus both replicates, beyond 5 points"))),
    fx(dil("support difference lower: both replicates, within 5 points")),
    fx(dil("support difference upper: both replicates, within 5 points")))

## Bendall et al.
v$n.calls <- n0(ben("calls"))
v$n.samples <- n0(ben("samples"))
v$n.folded <- n0(ben("calls above 50%, counted by their minority allele"))
v$n.out2 <- n0(ben("calls beyond 2 points"))
v$n.out5 <- n0(ben("calls beyond 5 points"))
v$n.in2 <- n0(ben("calls") - ben("calls beyond 2 points"))
v$n.rho.robust <- sg(ben("robust overdispersion"), 2)
v$n.rho.robust.ci <- paste(sg(ben("robust overdispersion lower"), 2), "to",
                           sg(ben("robust overdispersion upper"), 2))
v$n.rho.robust.fold <- fx(ben("robust overdispersion upper") /
                              ben("robust overdispersion lower"), 0)
v$n.share <- pct(ben("robust unrelated share"), 0)
v$n.rho.lik <- sg(ben("likelihood overdispersion"), 2)
v$n.rho.lik.ci <- paste(sg(ben("likelihood overdispersion lower"), 2), "to",
                        sg(ben("likelihood overdispersion upper"), 2))
v$n.rho.lik.fold <- fx(ben("likelihood overdispersion") /
                           ben("robust overdispersion"), 0)
sources <- list(
    c("binomial", "None: the binomial test", "0"),
    c("robust lower", "Robust estimate, lower end of its interval",
      sg(ben("robust overdispersion lower"), 2)),
    c("robust", paste("Robust estimate from the", v$n.calls, "calls"),
      sg(ben("robust overdispersion"), 2)),
    c("robust upper", "Robust estimate, upper end of its interval",
      sg(ben("robust overdispersion upper"), 2)),
    c("dilution Ct 23.6", "Dilution markers, Ct 23.6",
      sg(dil("marker overdispersion, Ct 23.6"), 2)),
    c("dilution Ct 26", "Dilution markers, Ct 26",
      sg(dil("marker overdispersion, Ct 26"), 2)),
    c("dilution Ct 28", "Dilution markers, Ct 28",
      sg(dil("marker overdispersion, Ct 28"), 2)),
    c("likelihood", paste("Likelihood estimate from the", v$n.calls, "calls"),
      sg(ben("likelihood overdispersion"), 2)))
## The 53, 21 and 106 in the quantity labels of real_values.csv are counts
## of the Bendall calls, which analyse_replicate_data.R checks; the column
## headings are built from the recorded counts.
count_of <- function(what) vapply(sources, function(k)
    n0(ben(paste0(what, k[1L]))), "")
tab$n.sources <- md_table(stats::setNames(data.frame(
    vapply(sources, `[`, "", 2L), vapply(sources, `[`, "", 3L),
    count_of("flagged at FDR 5%, "),
    count_of("of the 53 beyond 2 points, passed, "),
    count_of("of the 21 beyond 5 points, still flagged, "),
    count_of("of the 106 within 2 points, flagged, ")),
    c("Overdispersion taken from", "Value", "Flagged at FDR 5%",
      paste("Of the", v$n.out2, "beyond 2 points, not flagged"),
      paste("Of the", v$n.out5, "beyond 5 points, flagged"),
      paste("Of the", v$n.in2, "within 2 points, flagged"))))
for (k in sources) {
    nm <- gsub("[ .]", "", k[1L])
    v[[paste0("n.flag.", nm)]] <- n0(ben(paste0("flagged at FDR 5%, ", k[1L])))
    v[[paste0("n.pass53.", nm)]] <-
        n0(ben(paste0("of the 53 beyond 2 points, passed, ", k[1L])))
    v[[paste0("n.keep21.", nm)]] <-
        n0(ben(paste0("of the 21 beyond 5 points, still flagged, ", k[1L])))
}
v$n.z2 <- fx(ben("median binomial z squared"), 2)
v$n.top12 <- pct(ben("share of the squared differences in the 12 largest"), 0)
v$n.top12.samples <- n0(ben("samples holding the 12 largest differences"))
v$n.ct.missing <- n0(ben("samples in the Ct table without a numeric Ct"))
v$n.ct.calls <- n0(ben("calls in samples with a Ct"))
v$n.ct.samples <- n0(ben("samples with calls and a Ct"))
v$n.ct.rho <- fx(ben("Spearman correlation of Ct with replicate spread"))
v$n.ct.rho.ci <- paste(fx(ben("Spearman correlation lower")), "to",
                       fx(ben("Spearman correlation upper")))
v$n.ct.p <- pv(ben("its permutation p-value, two-sided"))
v$n.ct.range <- val("bendall", "Ct range of the samples with calls")
for (k in c("low", "middle", "high")) {
    n <- ben(sprintf("calls in the %s Ct third", k))
    x <- ben(sprintf("of them beyond 2 points, Ct third %s", k))
    v[[paste0("n.ct.", k)]] <- sprintf("%s of %s", n0(x), n0(n))
}
v$n.ct.slope <- fx(ben("log overdispersion per cycle, dilution markers"))
v$n.ct.fold <- fx(exp(ben("log overdispersion per cycle, dilution markers")),
                  1)
v$n.ct.inside <- n0(ben("samples with calls inside the dilution Ct range"))
v$n.ct.tested <- n0(ben("calls tested with a Ct-based overdispersion"))
v$n.ct.flagged <- n0(ben("flagged at FDR 5%, Ct-based overdispersion"))
v$n.ct.out2 <- n0(ben("beyond 2 points among the calls with a Ct"))
v$n.ct.out2.pass <-
    n0(ben("of those beyond 2 points among them, passed, Ct-based"))
## transmission pairs
pr <- rd("real_bendall_pair_sharing")
tab$n.pairs <- md_table(data.frame(
    `Replicate rule` = capital(pr$rule),
    `Calls passing` = n0(pr$calls_passing),
    `Shared within true pairs` = n0(pr$shared_true_pairs),
    `Shared within shuffled pairs, mean` = fx(pr$shared_shuffled_mean),
    `Permutation p-value` = fx(pr$p_value), check.names = FALSE))
v$n.pairs.listed <- n0(num("pairs", "transmission pairs in the metadata"))
v$n.pairs.unique <- n0(num("pairs", "pairs of two people, either direction"))
v$n.pairs.same_clade <-
    n0(num("pairs", "of them with both members in one clade"))
v$n.pairs.people <- n0(num("pairs", "individuals in those pairs"))
v$n.pairs.clades <- n0(num("pairs", "clades among them"))
v$n.pairs.with_calls <- n0(num("pairs", "individuals with at least one call"))
v$n.pairs.shared.none <- n0(pr$shared_true_pairs[pr$rule == "no replicate rule"])
v$n.pairs.null.none <- fx(pr$shared_shuffled_mean[pr$rule == "no replicate rule"])
v$n.pairs.p.none <- fx(pr$p_value[pr$rule == "no replicate rule"])
other <- pr[pr$rule != "no replicate rule", ]
v$n.pairs.shared.rules <- paste(unique(n0(other$shared_true_pairs)),
                                collapse = " or ")
v$n.pairs.p.rules <- paste(unique(fx(other$p_value)), collapse = " or ")

## agreement with Fisher's exact test
for (k in list(c("markers", "dilution", "markers"),
               c("calls", "bendall", "all calls"))) {
    q <- function(what) num(k[2L], paste0(what, ", ", k[3L]))
    v[[paste0("f.", k[1L], ".n")]] <-
        n0(q("pairs compared with Fisher's exact test"))
    v[[paste0("f.", k[1L], ".same")]] <- n0(q("same decision as Fisher at 0.05"))
    v[[paste0("f.", k[1L], ".rho")]] <-
        fx(q("Spearman correlation with Fisher's p-values"), 3)
    v[[paste0("f.", k[1L], ".ratio")]] <-
        fx(q("largest ratio of p-values above 1e-10"), 1)
}

## agreement with rmutil's beta-binomial
ref <- rd("reference_values")
ref_num <- function(q) {
    x <- suppressWarnings(as.numeric(ref$value[ref$quantity == q]))
    if (length(x) != 1L || is.na(x)) stop("reference_values.csv: ", q)
    x
}
sci <- function(x) formatC(x, format = "e", digits = 0)
designs <- c("no limit", "limit, both report", "limit, one may be silent")
v$ref.pmf.n <- n0(ref_num("count probabilities compared"))
v$ref.pmf.diff <-
    sci(ref_num("largest relative difference of a count probability"))
v$ref.tail.n <- n0(ref_num("detection probabilities compared"))
v$ref.tail.silent <-
    sci(ref_num("largest relative difference, replicate silent"))
v$ref.tail.report <-
    sci(ref_num("largest relative difference, replicate reports"))
v$ref.p.n <- n0(sum(vapply(designs, function(d)
    ref_num(paste0("pairs compared, ", d)), numeric(1))))
v$ref.p.abs <- sci(max(vapply(designs, function(d)
    ref_num(paste0("largest absolute difference of p-values, ", d)),
    numeric(1))))
v$ref.p.rel <- sci(max(vapply(designs, function(d)
    ref_num(paste0("largest relative difference of p-values, ", d)),
    numeric(1))))
v$ref.far.n <- n0(ref_num("far-apart pairs compared"))
v$ref.far.big <- n0(ref_num("of them with a p-value of at least 1e-12"))
v$ref.far.rel <- sci(ref_num("largest relative difference among those"))
v$ref.far.tiny <- n0(ref_num("of them with a p-value below 1e-12"))
v$ref.far.min <-
    sci(ref_num("smallest p-value by the full sum among those"))
v$ref.far.abs <- sci(ref_num("largest absolute difference among those"))
v$ref.far.max <-
    sci(ref_num("largest p-value the package gives among those"))
ref_session <- readLines(file.path(VALUES, "reference_session.txt"),
                         warn = FALSE)
v$ref.rmutil <- sub("^rmutil: ", "", grep("^rmutil: ", ref_session,
                                          value = TRUE))
v$ref.r <- sub("^(R version [0-9.]+).*$", "\\1",
               grep("^R version", ref_session, value = TRUE)[1L])

## against deepSNV's two-sample test
dsv <- rd("deepsnv_values")
ds <- function(q) {
    x <- suppressWarnings(as.numeric(dsv$value[dsv$quantity == q]))
    if (length(x) != 1L || is.na(x)) stop("deepsnv_values.csv: ", q)
    x
}
## the same pairs, the overdispersion matched
for (k in list(c("markers", "dilution markers"),
               c("calls", "Bendall calls"))) {
    q <- function(what, how = "no limit")
        ds(paste0(what, ", ", k[2L], ", ", how))
    key <- paste0("d.", k[1L])
    v[[paste0(key, ".n")]] <- n0(q("pairs"))
    v[[paste0(key, ".same")]] <- n0(q("same decision at 0.05"))
    v[[paste0(key, ".rho")]] <- fx(q("Spearman correlation"), 3)
    r3 <- q("largest ratio of p-values above 0.001")
    r10 <- q("largest ratio of p-values above 1e-10")
    v[[paste0(key, ".ratios")]] <- if (fx(r3, 2) == fx(r10, 2))
        sprintf("by at most a factor of %s where both exceeded 1e-10",
                fx(r10, 2)) else
        sprintf(paste("by at most a factor of %s where both exceeded 0.001,",
                      "and of %s where both exceeded 1e-10"),
                fx(r3, 2), fx(r10, 1))
    v[[paste0(key, ".median")]] <-
        fx(q("median ratio of deepSNV's p-value to the package's"), 2)
    ours <- q("flagged at 0.05 by the package")
    theirs <- q("flagged at 0.05 by deepSNV")
    v[[paste0(key, ".flags")]] <- if (ours == theirs)
        sprintf("both tests flagged %s", n0(ours)) else
            sprintf("this package flagged %s and deepSNV %s", n0(ours),
                    n0(theirs))
    v[[paste0(key, ".lim.same")]] <-
        n0(q("same decision at 0.05", "the package with the limit"))
}
## level under the null, on the pairs of part A without a limit
dc <- rd("deepsnv_calibration")
dc$filled <- TRUE
dq <- dc[dc$n1 == dc$n2 & dc$rho == 0.003, ]
tab$d.cal <- grid_table(dq, function(r)
    paste(pp(r$package_05, 1), pp(r$deepsnv_05, 1), sep = " / "))
v$d.cal.cells <- n0(ds("cells of the calibration grid compared"))
v$d.cal.per_cell <- n0(ds("pairs per cell"))
od3 <- dc[dc$rho == 0.003, ]
v$d.cal.ours <- pct_range(od3$package_05, 1)
v$d.cal.theirs <- pct_range(od3$deepsnv_05, 1)
v$d.cal.over6 <- n0(sum(od3$deepsnv_05 > 0.06))
low <- dq[dq$p == min(dq$p) & dq$n1 >= 1000, ]
v$d.cal.low.theirs <- pct_range(low$deepsnv_05, 1)
v$d.cal.low.ours <- pct_range(low$package_05, 1)
v$d.cal.low.p <- pct(min(dq$p), 0)
uneq <- od3[od3$n1 != od3$n2, ]
## the text places deepSNV's highest rates in these cells
top <- od3[order(-od3$deepsnv_05), ][seq_len(nrow(low) + nrow(uneq)), ]
if (!all((top$p == min(dq$p) & top$n1 >= 1000 & top$n1 == top$n2) |
         top$n1 != top$n2))
    stop("deepSNV's highest rejection rates are no longer in the cells ",
         "the text names")
v$d.cal.uneq.theirs <- pct_range(uneq$deepsnv_05, 1)
v$d.cal.uneq.ours <- pct_range(uneq$package_05, 1)
v$d.cal.uneq.depths <- sprintf("%s and %s", n0(uneq$n1[1L]), n0(uneq$n2[1L]))
v$d.cal.bin.ours <- pct_range(dc$package_05[dc$rho == 0], 1)
v$d.cal.bin.theirs <- pct_range(dc$deepsnv_05[dc$rho == 0], 1)
v$d.cal.agree <-
    pct(ds("pairs with the same decision at 0.05, share, rho 0.003"), 1)
v$d.cal.agree.bin <-
    pct(ds("pairs with the same decision at 0.05, share, rho 0"), 1)
## each with its own overdispersion
cts <- c("23.6", "26", "28")
v$d.own.alpha <- and(sg(vapply(cts, function(ct)
    ds(paste("deepSNV's estimate, dilution markers, Ct", ct)), 1), 2))
v$d.own.rho.lo <- sg(min(vapply(cts, function(ct) ds(paste(
    "its overdispersion at the markers' frequencies, lowest, Ct", ct)), 1)), 2)
v$d.own.rho.hi <- sg(max(vapply(cts, function(ct) ds(paste(
    "its overdispersion at the markers' frequencies, highest, Ct", ct)), 1)),
    2)
for (k in list(c("own", "estimated from the same markers"),
               c("loo", "estimated from the other mixtures"))) {
    q <- function(what) ds(paste0(what, ", dilution markers, ", k[2L]))
    v[[paste0("d.", k[1L], ".ours")]] <- n0(q("flagged at 0.05 by the package"))
    v[[paste0("d.", k[1L], ".theirs")]] <- n0(q("flagged at 0.05 by deepSNV"))
    v[[paste0("d.", k[1L], ".ours.fdr")]] <-
        n0(q("flagged at FDR 5% by the package"))
    v[[paste0("d.", k[1L], ".theirs.fdr")]] <-
        n0(q("flagged at FDR 5% by deepSNV"))
}
v$d.loo.alpha <- paste(
    sg(ds("deepSNV's estimates from the other mixtures, lowest"), 2), "to",
    sg(ds("deepSNV's estimates from the other mixtures, highest"), 2))
spikes <- sort(as.numeric(sub("^markers, spike-in ", "", grep(
    "^markers, spike-in ", dsv$quantity, value = TRUE))))
by_spike <- function(what) vapply(spikes, function(s)
    ds(paste0(what, s)), 1)
sp_n <- by_spike("markers, spike-in ")
sp_theirs <- by_spike("flagged at 0.05 by deepSNV, other mixtures, spike-in ")
tab$d.spike <- md_table(data.frame(
    `Spiked-in share` = pct(spikes, 0), Markers = n0(sp_n),
    `Flagged by this package` = n0(by_spike(
        "flagged at 0.05 by the package, other mixtures, spike-in ")),
    `Flagged by deepSNV` = n0(sp_theirs), check.names = FALSE))
## the text says that deepSNV's share of flags falls as the share rises
if (is.unsorted(rev(sp_theirs / sp_n)) || tail(sp_theirs, 1L) != 0)
    stop("deepSNV's flags no longer fall with the spiked-in share")
## which relation of overdispersion to frequency the markers support
v$d.lik.pairs <- n0(ds("likelihood comparison, pairs, each level its own"))
v$d.lik.f <- paste(
    pct(ds("likelihood comparison, lowest frequency, each level its own"), 1),
    "to",
    pct(ds("likelihood comparison, highest frequency, each level its own"), 1))
v$d.lik.levels <- and(fx(vapply(cts, function(ct) ds(paste(
    "log-likelihood difference, rho minus deepSNV's, Ct", ct)), 1), 1))
v$d.lik.total <- fx(ds(paste("log-likelihood difference, rho minus",
                             "deepSNV's, each level its own")), 1)
if (any(vapply(cts, function(ct) ds(paste(
    "log-likelihood difference, rho minus deepSNV's, Ct", ct)), 1) <= 0))
    stop("deepsnv_values.csv: rho is no longer the better fit at every level")
## the Bendall calls
v$d.calls.alpha <- sg(ds("deepSNV's estimate, Bendall calls"), 3)
v$d.calls.rho.lo <-
    sg(ds("its overdispersion at the calls' frequencies, lowest"), 2)
v$d.calls.rho.hi <-
    sg(ds("its overdispersion at the calls' frequencies, highest"), 2)
q <- function(what) ds(paste0(what, ", Bendall calls, each its own estimate"))
v$d.calls.own.ours <- n0(q("flagged at 0.05 by the package"))
v$d.calls.own.theirs <- n0(q("flagged at 0.05 by deepSNV"))
v$d.calls.own.ours.fdr <- n0(q("flagged at FDR 5% by the package"))
v$d.calls.own.theirs.fdr <- n0(q("flagged at FDR 5% by deepSNV"))
## a replicate without a call
v$d.silent.n <- n0(ds("markers one replicate did not report"))
for (k in list(c("lvl", "of the template level"),
               c("loo", "from the other mixtures"))) {
    v[[paste0("d.silent.", k[1L], ".ours")]] <- n0(ds(paste(
        "of them flagged at 0.05 by the package, overdispersion", k[2L])))
    v[[paste0("d.silent.", k[1L], ".matched")]] <- n0(ds(paste(
        "of them flagged at 0.05 by deepSNV, matched, overdispersion",
        k[2L])))
    v[[paste0("d.silent.", k[1L], ".own")]] <- n0(ds(paste(
        "of them flagged at 0.05 by deepSNV, its own estimate,",
        "overdispersion", k[2L])))
}

## ---- Cost --------------------------------------------------------------------------

sc <- rd("scaling")
step <- function(name, col = "seconds") {
    k <- sc[sc$step == name, ]
    stats::setNames(k[[col]], k$samples)
}
sizes <- sort(unique(sc$samples))
pick <- function(x) x[as.character(sizes)]
secs <- function(name) {
    x <- pick(step(name))
    ifelse(is.na(x), "--", ifelse(x < 10, fx(x, 1), n0(x)))
}
read <- sc[sc$step == "read the tables", ]
read <- read[match(sizes, read$samples), ]
tab$s.steps <- md_table(data.frame(
    Samples = n0(sizes), Files = n0(read$files), Sites = n0(read$sites),
    Calls = n0(read$calls),
    `Object, MB` = format(round(read$object_mb, 1), big.mark = ",",
                          nsmall = 1, trim = TRUE),
    `Reading, s` = secs("read the tables"),
    `flagISNV(), s` = secs("flagISNV, thresholds only"),
    `Fixed rule, s` = secs("replicates, fixed tolerance"),
    `Beta-binomial test, s` =
        secs("replicates, beta-binomial, both reported"),
    `with one-replicate calls, s` =
        secs("replicates, beta-binomial, one may be silent"),
    `Estimate, s` = secs("estimateOverdispersion, no interval"),
    check.names = FALSE), align = rep("r", 11))
v$s.sizes <- paste(n0(range(sizes)), collapse = " to ")
big <- read[which.max(read$samples), ]
## bytes for a site in a sample, from the largest object, in which the
## row and column data weigh least
v$s.bytes <- fx(big$object_mb * 2^20 / (big$sites * big$files), 0)
v$s.big.samples <- n0(big$samples)
v$s.big.files <- n0(big$files)
v$s.big.sites <- n0(big$sites)
v$s.big.mb <- n0(big$object_mb)
v$s.big.read <- n0(big$seconds)
v$s.big.read.peak <- n0(big$peak_mb / 1024)
## the peak of R's memory over every step on the largest object
v$s.big.peak <- n0(max(sc$peak_mb[sc$samples == max(sizes)]) / 1024)
v$s.big.peak.ratio <- fx(max(sc$peak_mb[sc$samples == max(sizes)]) /
                             big$object_mb, 1)
per <- function(name) {
    k <- sc[sc$step == name & !is.na(sc$seconds_per_1000_pairs), ]
    fx_range(k$seconds_per_1000_pairs, 1)
}
v$s.test.per1000 <- per("replicates, beta-binomial, both reported")
v$s.test.one.per1000 <- per("replicates, beta-binomial, one may be silent")
v$s.est.per1000 <- per("estimateOverdispersion, no interval")
est_rows <- sc[sc$step == "estimateOverdispersion, no interval", ]
v$s.est.pairs <- paste(n0(est_rows$pairs), collapse = " and ")
v$s.est.seconds <- paste(n0(est_rows$seconds), collapse = " and ")
boot_rows <- sc[sc$step == "estimateOverdispersion, 200 resamples", ]
v$s.est.boot.extra <- fx_range(
    boot_rows$seconds / est_rows$seconds[match(boot_rows$samples,
                                               est_rows$samples)], 2)
big_test <- sc[sc$step == "replicates, beta-binomial, both reported" &
                   sc$samples == max(sizes), ]
v$s.big.pairs <- n0(big_test$pairs)
v$s.big.test <- n0(big_test$seconds / 60)
v$s.big.est.hours <- fx(big_test$pairs / 1000 *
    mean(est_rows$seconds_per_1000_pairs) / 3600, 1)
bd <- rd("scaling_by_depth")
tab$s.depth <- md_table(data.frame(
    Depth = n0(bd$depth),
    `Seconds per 1,000 pairs, no limit` = fx(bd$per_1000_pairs_no_limit, 1),
    `with a detection limit` = fx(bd$per_1000_pairs_with_limit, 1),
    check.names = FALSE), align = rep("r", 3))
v$s.depth.pairs <- n0(bd$pairs[1L])

## ---- Sessions ------------------------------------------------------------------------

session <- function(file) {
    f <- file.path(VALUES, file)
    if (!file.exists(f)) stop("missing ", f)
    x <- readLines(f, warn = FALSE)
    field <- function(key) {
        hit <- grep(paste0("^", key, ": "), x, value = TRUE)
        if (length(hit) != 1L) stop(file, ": no single '", key, "' line")
        sub(paste0("^", key, ": "), "", hit)
    }
    list(lines = x, field = field)
}
sim <- session("sim_session.txt")
v$run.sim.minutes <- fx(as.numeric(sim$field("total minutes")), 0)
v$run.sim.parts <- sim$field("minutes by part")
v$run.sim.workers <- sim$field("workers")
v$run.cores <- sub(" / .*$", "", sim$field("cores \\(physical/logical\\)"))
v$run.memory <- sim$field("memory")
v$run.seed <- sub(" ;.*$", "", sim$field("seed"))
v$run.sim.limit <- pct(as.numeric(sub("^.*detection limit: ", "",
                                      sim$field("seed"))), 0)
v$run.r <- sub("^(R version [0-9.]+).*$", "\\1",
               grep("^R version", sim$lines, value = TRUE)[1L])
v$run.os <- sub("^Running under: ", "",
                grep("^Running under: ", sim$lines, value = TRUE)[1L])
if (sim$field("parts run") != "A,B,C,D,E")
    stop("sim_session.txt is not of a run of all five parts")
realrun <- session("real_session.txt")
v$run.real.minutes <- fx(as.numeric(realrun$field("total minutes")), 0)
v$run.real.workers <- realrun$field("workers")
scale <- session("scaling_session.txt")
v$run.scaling.minutes <- fx(as.numeric(scale$field("total minutes")), 0)
dsr <- session("deepsnv_session.txt")
v$run.deepsnv.minutes <- fx(as.numeric(dsr$field("total minutes")), 1)
v$run.deepsnv.workers <- dsr$field("workers")
v$d.version <- dsr$field("deepSNV")
## the processor as the operating system identifies it
v$run.cpu <- sim$field("processor")
for (other in list(realrun, scale, dsr))
    if (other$field("processor") != v$run.cpu)
        stop("the runs were not made on one machine")

## ---- The evaluated chunks of the vignette, by section ---------------------------------

## Which chunks run when the vignette is built, and under which top-level
## heading. A line that opens with "# " is a heading only outside a chunk.
rmd <- readLines(file.path("vignettes", "WithinHostExperiment.Rmd"),
                 encoding = "UTF-8", warn = FALSE)
heading <- "(before the first heading)"
in_chunk <- FALSE
chunks <- list()
for (line in rmd) {
    if (startsWith(line, "```")) {
        label <- regmatches(line, regexec(
            "^```\\{r ([A-Za-z0-9_-]+)([^}]*)\\}", line))[[1L]]
        if (length(label) && label[2L] != "setup" &&
            !grepl("eval\\s*=\\s*FALSE", label[3L]))
            chunks[[heading]] <- c(chunks[[heading]], label[2L])
        in_chunk <- !in_chunk
    } else if (!in_chunk && grepl("^# ", line)) {
        heading <- sub("^# ", "", line)
    }
}
tab$vignette.chunks <- md_table(data.frame(
    Section = names(chunks),
    `Evaluated chunks` = vapply(chunks, function(x)
        paste0("`", x, "`", collapse = ", "), ""),
    check.names = FALSE), align = c("l", "l"))
v$vignette.n_chunks <- sum(lengths(chunks))

## ---- Fill the template ---------------------------------------------------------------

used <- character(0)
for (template in TEMPLATES) {
    output <- file.path(
        if (is.na(OUT_DIR)) dirname(template) else OUT_DIR,
        sub("_template\\.md$", ".md", basename(template)))
    text <- paste(readLines(template, encoding = "UTF-8", warn = FALSE),
                  collapse = "\n")
    found <- unique(regmatches(text, gregexpr("\\{\\{[^{}]+\\}\\}",
                                              text))[[1L]])
    for (ph in found) {
        key <- sub("^\\{\\{(.*)\\}\\}$", "\\1", ph)
        value <- if (startsWith(key, "table:"))
            tab[[sub("^table:", "", key)]] else v[[key]]
        if (is.null(value) || length(value) != 1L || is.na(value))
            stop(template, ": no value for the placeholder ", ph)
        text <- gsub(ph, value, text, fixed = TRUE)
        used <- c(used, key)
    }
    if (grepl("{{", text, fixed = TRUE) || grepl("}}", text, fixed = TRUE))
        stop(template, ": a placeholder is left unfilled")
    con <- file(output, open = "wb")
    writeBin(charToRaw(enc2utf8(paste0(text, "\n"))), con)
    close(con)
    message(sprintf("Wrote %s: %d placeholders filled.", output,
                    length(found)))
}
unused <- setdiff(c(names(v), paste0("table:", names(tab))), used)
message(length(unused), " values and tables were computed and not quoted.")

## ---- Numbers quoted elsewhere ----------------------------------------------------------

## The vignette and one help page quote results of the benchmark. Each
## entry below is a passage of their text, built from the recorded values
## where it holds a number, and a condition on the recorded values where
## the passage puts a result in words. The script stops if a passage is
## missing or its condition fails, since the text and the recorded values
## then disagree.
squash <- function(x) gsub("\\s+", " ", paste(x, collapse = " "))
read_text <- function(...) squash(readLines(file.path(...),
                                            encoding = "UTF-8", warn = FALSE))
texts <- list(
    vignette = read_text("vignettes", "WithinHostExperiment.Rmd"),
    help = gsub("\\%", "%", read_text("man", "estimateOverdispersion.Rd"),
                fixed = TRUE))
quoted <- list()
quote_check <- function(where, passage, holds = TRUE)
    quoted[[length(quoted) + 1L]] <<- list(where = where, passage = passage,
                                           holds = isTRUE(holds))

## measured data
quote_check("vignette", sprintf(
    "Of the %s marker pairs that both replicates reported", v$r.both))
quote_check("vignette", sprintf("| Fixed tolerance, 2 points | %s (%s) |",
                                v$r.fixed2.n, v$r.fixed2.pct))
quote_check("vignette", sprintf(
    "| Fixed tolerance, 5 points, the default | %s (%s) |", v$r.fixed5.n,
    v$r.fixed5.pct))
quote_check("vignette", sprintf("| Binomial test, p at most 0.05 | %s (%s) |",
                                v$r.bin.n, v$r.bin.pct))
quote_check("vignette", sprintf(
    "| Beta-binomial test, p at most 0.05 | %s (%s) |", v$r.bb.n, v$r.bb.pct))
quote_check("vignette", sprintf("from %s at Ct 23.6 to %s at Ct 28",
                                v$r.rho.ct236, v$r.rho.ct28))
quote_check("vignette", sprintf("%s of those reported by both replicates",
                                v$r.sup.both.pct))
quote_check("vignette", sprintf("against %s of those reported by one",
                                v$r.sup.one.pct))
quote_check("vignette", "after adjustment across sites it flagged none",
            rate_of("beta-binomial, FDR 5%")$flagged == 0)
quote_check("vignette",
            "Twenty-three markers were reported by one replicate only",
            dil("markers reported by one replicate only") == 23)
quote_check("vignette", "and the limit the test flags one",
            rate_of("beta-binomial, one replicate silent, p <= 0.05")$flagged
            == 1)

## simulation: the interval of the estimate, and how closely 150 pairs
## fix the overdispersion
cover <- steady$robust_cover[steady$rho > 0]
nine_in_ten <- stats::median(cover) >= 0.85 && stats::median(cover) <= 0.95
quote_check("vignette", "in about nine data sets in ten", nine_in_ten)
quote_check("help", "in about nine data sets in ten", nine_in_ten)
quote_check("vignette", paste("150 pairs already put four estimates in five",
                              "within a third of the true value"),
            max(abs(c(clean$ratio_lo, clean$ratio_hi) - 1)) <= 1 / 3 &&
                abs(stats::median(clean$pairs) - 150) <= 5)

## cost: the table of the vignette and the sentences around it
size <- function(mb) if (mb >= 1024) sprintf("%.1f GB", mb / 1024) else
    if (mb >= 100) sprintf("%.0f MB", mb) else sprintf("%.1f MB", mb)
duration <- function(s) if (s >= 10) sprintf("%.0f s", s) else
    sprintf("%.1f s", s)
tested <- step("replicates, beta-binomial, both reported")
for (i in seq_len(nrow(read)))
    quote_check("vignette", sprintf(
        "| %s | %s | %s | %s | %s | %s |", n0(read$samples[i]),
        n0(read$files[i]), n0(read$sites[i]), size(read$object_mb[i]),
        duration(read$seconds[i]),
        duration(tested[[as.character(read$samples[i])]])))
quote_check("vignette", sprintf(
    "The object takes %s bytes for a site in a sample", v$s.bytes))
peak_mb <- max(sc$peak_mb[sc$samples == max(sizes)])
quote_check("vignette", sprintf(
    "took R to a peak of about %.0f GB, nearly three times its size",
    peak_mb / 1024),
    peak_mb / big$object_mb >= 2.5 && peak_mb / big$object_mb <= 3)
per_test <- sc$seconds_per_1000_pairs[
    sc$step == "replicates, beta-binomial, both reported"]
per_estimate <- est_rows$seconds_per_1000_pairs
quote_check("vignette", "took under three seconds for a thousand pairs",
            max(per_test) < 3)
quote_check("vignette", sprintf(
    "about %.0f seconds for a thousand pairs here, against under three",
    5 * round(mean(per_estimate) / 5)), max(per_test) < 3)
quote_check("help", "of the order of a minute for a thousand pairs",
            min(per_estimate) >= 30 && max(per_estimate) <= 120)

## the values of the README figures that the vignette repeats
figure_values <- utils::read.csv(file.path("inst", "scripts", "readme_values",
    "readme_figure_values.csv"), colClasses = "character",
    check.names = FALSE)
figure_value <- function(figure, panel, quantity) {
    hit <- figure_values$value[figure_values$figure == figure &
                                   figure_values$panel == panel &
                                   figure_values$quantity == quantity]
    if (length(hit) != 1L)
        stop("readme_figure_values.csv: ", figure, " / ", panel, " / ",
             quantity)
    as.numeric(hit)
}
quote_check("vignette", sprintf("four of the study's %.0f calls",
                                figure_value("data", "", "iSNV calls")))
quote_check("vignette", sprintf(
    "a pooled ratio of %.2f from %.0f nonsynonymous and %.0f synonymous calls",
    figure_value("fig5", "b", "pooled pN/pS"),
    figure_value("fig5", "b", "pooled nonsynonymous iSNVs"),
    figure_value("fig5", "b", "pooled synonymous iSNVs")))
quote_check("vignette", sprintf(
    "the naive median of %.3f that those figures report across the %.0f samples",
    figure_value("fig1", "b", "median pi naive (x1e-4)"),
    figure_value("fig1", "b", "samples")))
quote_check("vignette", sprintf(
    "not the median of %.3f after replicate quality control",
    figure_value("fig1", "b", "median pi QC (x1e-4)")))
quote_check("vignette", sprintf(
    "of the %.0f pairs whose donor carried at least one concordant iSNV, %.0f share none",
    figure_value("fig3", "d", "pairs with at least one concordant donor iSNV"),
    figure_value("fig3", "d", "pairs sharing no donor iSNV")))
quote_check("vignette", sprintf(
    "%.0f of those pairs the recipient carries no iSNV call at all",
    figure_value("fig3", "d",
                 "pairs whose recipient has no iSNV call at all")))
quote_check("vignette", "most concordant calls lie below 10%",
            figure_value("fig2", "",
                         "percentage of concordant calls below 10%") > 50)
quote_check("vignette",
            "most of the samples with enough calls have a negative D",
            figure_value("fig5", "a", "percentage of samples with D < 0") > 50)

## the comparison with deepSNV in the vignette's table of tools
n_pairs <- ds("pairs, dilution markers, no limit") +
    ds("pairs, Bendall calls, no limit")
n_differ <- n_pairs - ds("same decision at 0.05, dilution markers, no limit") -
    ds("same decision at 0.05, Bendall calls, no limit")
quote_check("vignette", sprintf(paste(
    "Given the same overdispersion and no detection limit, the two tests",
    "reached the same decision on all but %s of %s replicate pairs"),
    if (n_differ %in% 1:3) c("one", "two", "three")[n_differ] else
        n0(n_differ), n0(n_pairs)))
quote_check("vignette", sprintf(paste(
    "deepSNV flagged %s of the %s genuine markers at p at most 0.05, where",
    "this package flagged %s"), v$d.loo.theirs, v$d.markers.n, v$d.loo.ours))
quote_check("vignette",
            "a model that fits the dilution markers described below better",
            all(vapply(cts, function(ct) ds(paste(
                "log-likelihood difference, rho minus deepSNV's, Ct", ct)),
                1) > 0))

for (q in quoted) {
    if (!grepl(q$passage, texts[[q$where]], fixed = TRUE))
        stop("The ", q$where, " no longer has the passage:\n  ", q$passage,
             "\nwhich the recorded values give.")
    if (!q$holds)
        stop("The recorded values no longer bear out this passage of the ",
             q$where, ":\n  ", q$passage)
}
message(length(quoted), " passages of the vignette and the help page ",
        "agree with the recorded values.")
