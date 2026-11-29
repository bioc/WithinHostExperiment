## Replicate concordance judged against a sampling model: the pair test,
## the overdispersion estimate, and the rule, the flags and the table built
## on them.

## Replicates as columns: 'alt' holds alternative allele counts, NA where a
## replicate made no call, and 'depth' the read depths.
.conc_whe <- function(alt, depth, group, pos = seq_len(nrow(alt)) * 10L) {
    ids <- colnames(alt)
    dimnames(depth) <- dimnames(alt)
    gr <- GenomicRanges::GRanges("seg", IRanges::IRanges(pos, width = 1))
    S4Vectors::mcols(gr)$ref <- rep("A", length(pos))
    S4Vectors::mcols(gr)$alt <- rep("G", length(pos))
    WithinHostExperiment(
        assays = list(altFreq = alt / depth, altCount = alt,
                      totalDepth = depth),
        rowRanges = gr,
        colData = S4Vectors::DataFrame(sample_id = ids,
            replicate_group = group, row.names = ids))
}

## The two replicate fixtures, 16 sites: two discordant, one called in
## replicate 1 only
.conc_fixture <- function() {
    rep1 <- system.file("extdata", "test_donor_rep1.vcf",
                        package = "WithinHostExperiment")
    rep2 <- system.file("extdata", "test_donor_rep2.vcf",
                        package = "WithinHostExperiment")
    readWithinHost(c(rep1, rep2),
        colData = S4Vectors::DataFrame(sample_id = c("rep1", "rep2"),
            replicate_group = c("donor_reps", "donor_reps"),
            replicate_id = c("1", "2")),
        caller = "ivar")
}

## 'n_sites' sites in two replicates of each of 'n_groups' samples, drawn
## from the model with overdispersion 'rho'; a share 'unrelated' of the
## sites has a frequency of its own in each replicate
.conc_simulate <- function(n_groups, n_sites, rho, depth = 1500L,
                           unrelated = 0) {
    n <- n_groups * n_sites
    p1 <- exp(stats::runif(n, log(0.03), log(0.5)))
    p2 <- ifelse(stats::runif(n) < unrelated,
                 exp(stats::runif(n, log(0.03), log(0.5))), p1)
    draw <- function(p) {
        if (rho > 0) {
            k <- (1 - rho) / rho
            p <- stats::rbeta(n, p * k, (1 - p) * k)
        }
        stats::rbinom(n, depth, p)
    }
    ## one site per row; each sample's sites are its own rows, NA elsewhere
    alt <- matrix(NA_integer_, n, 2L * n_groups)
    x <- cbind(draw(p1), draw(p2))
    for (g in seq_len(n_groups)) {
        rows <- (g - 1L) * n_sites + seq_len(n_sites)
        alt[rows, 2L * g - 1L] <- x[rows, 1L]
        alt[rows, 2L * g] <- x[rows, 2L]
    }
    colnames(alt) <- paste0("s", rep(seq_len(n_groups), each = 2L), "_",
                            rep(1:2, n_groups))
    .conc_whe(alt, matrix(depth, n, 2L * n_groups),
              group = paste0("s", rep(seq_len(n_groups), each = 2L)))
}

## P(statistic >= observed | pair kept) by summing over every pair of
## counts, the definition the package's faster sum must reproduce
.conc_brute <- function(x1, n1, x2, n2, p, rho, limit, either) {
    g1 <- exp(.logPmf(0:n1, n1, p, rho))
    g2 <- exp(.logPmf(0:n2, n2, p, rho))
    t_obs <- .pairStatistic(x1, n1, x2, n2, limit)
    ## every pair of counts: its probability, which replicates report it,
    ## and its statistic
    w <- outer(g1, g2)
    f1 <- matrix(0:n1 / n1, n1 + 1L, n2 + 1L)
    f2 <- matrix(0:n2 / n2, n1 + 1L, n2 + 1L, byrow = TRUE)
    r1 <- f1 * n1 >= .detectCount(n1, limit)
    r2 <- f2 * n2 >= .detectCount(n2, limit)
    kept <- if (limit <= 0) r1 | TRUE else if (either) r1 | r2 else r1 & r2
    stat <- ifelse(r1 & r2, abs(f1 - f2),
                   ifelse(r1, pmax(f1 - limit, 0), pmax(f2 - limit, 0)))
    min(1, sum(w[kept & stat >= t_obs - 1e-9]) / sum(w[kept]))
}

# -- The pair test -------------------------------------------------------------

test_that("the pair p-value is the sum over all outcomes at least as far apart", {
    cases <- list(
        list(x1 = 5, n1 = 40, x2 = 14, n2 = 55, limit = 0, either = FALSE),
        list(x1 = 9, n1 = 40, x2 = 9, n2 = 55, limit = 0, either = FALSE),
        list(x1 = 6, n1 = 40, x2 = 15, n2 = 55, limit = 0.1, either = FALSE),
        list(x1 = 6, n1 = 40, x2 = 15, n2 = 55, limit = 0.1, either = TRUE),
        list(x1 = 11, n1 = 40, x2 = NA, n2 = 55, limit = 0.1, either = TRUE),
        list(x1 = NA, n1 = 40, x2 = 7, n2 = 55, limit = 0.1, either = TRUE))
    for (rho in c(0, 0.02, 0.2)) {
        for (k in cases) {
            got <- .pairPValue(k$x1, k$n1, k$x2, k$n2, 0.18, rho, k$limit,
                               k$either)
            want <- .conc_brute(k$x1, k$n1, k$x2, k$n2, 0.18, rho, k$limit,
                                k$either)
            expect_equal(got, want, tolerance = 1e-10)
        }
    }
    ## replicates in the other order give the same p-value
    expect_equal(.pairTest(60, 1000, 95, 1500, 0.003, 0.02, FALSE),
                 .pairTest(95, 1500, 60, 1000, 0.003, 0.02, FALSE),
                 tolerance = 1e-10)
    expect_equal(.pairTest(45, 1000, NA, 1500, 0.003, 0.02, TRUE),
                 .pairTest(NA, 1500, 45, 1000, 0.003, 0.02, TRUE),
                 tolerance = 1e-10)
})

test_that("the count distributions and their tails sum as they should", {
    for (rho in c(0, 1e-4, 0.01, 0.3)) {
        expect_equal(sum(exp(.logPmf(0:500, 500, 0.07, rho))), 1,
                     tolerance = 1e-10)
        ## vectorised over the overdispersion as well as the frequency
        expect_equal(.logPmf(12, 500, c(0.02, 0.07), c(rho, rho)),
                     .logPmf(12, 500, c(0.02, 0.07), rho))
        lg <- .logPmf(0:500, 500, 0.07, rho)
        sr <- .logSilentReport(500, 0.07, rho, 25L)
        expect_equal(exp(sr$silent), sum(exp(lg[1:25])), tolerance = 1e-10)
        expect_equal(exp(sr$report), sum(exp(lg[26:501])), tolerance = 1e-10)
        expect_equal(.logMass(500, 0.07, rho, 30, 60),
                     log(sum(exp(lg[31:61]))), tolerance = 1e-10)
    }
    ## a report far out in the tail keeps its digits
    deep <- .logSilentReport(2000, 1e-4, 0, 40L)$report
    expect_equal(deep, stats::pbinom(39, 2000, 1e-4, lower.tail = FALSE,
                                     log.p = TRUE))
    expect_lt(.logSilentReport(2000, 1e-4, 1e-4, 40L)$report, log(1e-20))
    ## the smallest count a caller reports
    expect_identical(.detectCount(1500, 0.02), 30L)
    expect_identical(.detectCount(1499, 0.02), 30L)
    expect_identical(.detectCount(1500, 0), 0L)
    expect_identical(.detectCount(1500, NA), 0L)
})

test_that("the same difference is judged by depth, frequency and overdispersion", {
    ## three points apart at about 20%: surprising at depth 5000, not at 500
    deep <- .pairTest(950, 5000, 1100, 5000, 0, 0, FALSE)
    shallow <- .pairTest(95, 500, 110, 500, 0, 0, FALSE)
    expect_lt(deep, 0.001)
    expect_gt(shallow, 0.2)
    ## three points apart at depth 2000: surprising at 3%, less so at 30%
    low <- .pairTest(60, 2000, 120, 2000, 0, 0, FALSE)
    middle <- .pairTest(600, 2000, 660, 2000, 0, 0, FALSE)
    expect_lt(low, 1e-4)
    expect_gt(middle, 0.03)
    ## overdispersion makes any difference less surprising
    p <- vapply(c(0, 0.001, 0.01, 0.1), function(rho)
        .pairTest(600, 2000, 720, 2000, rho, 0, FALSE), numeric(1))
    expect_true(all(diff(p) > 0))
    expect_lt(p[1], 1e-3)
    expect_gt(p[4], 0.5)
    ## identical frequencies are never surprising
    expect_identical(.pairTest(40, 1000, 80, 2000, 0.01, 0, FALSE), 1)
})

test_that("a silent replicate is a count below the limit, not a count of 0", {
    ## 2.2% in one replicate, nothing reported by the other at a limit of
    ## 2%: fully compatible with one frequency near the limit
    near <- .pairTest(22, 1000, NA, 1000, 0.003, 0.02, TRUE)
    expect_gt(near, 0.5)
    ## read as a count of 0 the same observation would look discordant
    as_zero <- .pairTest(22, 1000, 0, 1000, 0.003, 0, FALSE)
    expect_lt(as_zero, 0.01)
    ## far above the limit, silence in the other replicate is surprising
    far <- .pairTest(150, 1000, NA, 1000, 0.003, 0.02, TRUE)
    expect_lt(far, 1e-4)
    ## and the further above, the more
    p <- vapply(c(25, 40, 60, 90), function(x)
        .pairTest(x, 1000, NA, 1000, 0.003, 0.02, TRUE), numeric(1))
    expect_true(all(diff(p) < 0))
    ## the statistic is the smallest difference the observation allows
    expect_equal(.pairStatistic(22, 1000, NA, 1000, 0.02), 0.002)
    expect_equal(.pairStatistic(NA, 1000, 22, 1000, 0.02), 0.002)
    expect_equal(.pairStatistic(22, 1000, 30, 1000, 0.02), 0.008)
    expect_identical(.pairStatistic(NA, 1000, NA, 1000, 0.02), NA_real_)
})

test_that("the frequency a pair is tested at allows for the selection by the limit", {
    ## with no limit it lies between the two observed frequencies
    plain <- .pairMLE(30, 1000, 60, 1500, 0.003, 0L, 0L, FALSE, 0)
    expect_gt(plain, 0.03)
    expect_lt(plain, 0.04)
    ## two calls well above the limit are barely affected by it
    above <- .pairMLE(300, 1000, 480, 1500, 0.003, 20L, 30L, FALSE, 0.02)
    expect_equal(above, .pairMLE(300, 1000, 480, 1500, 0.003, 0L, 0L,
                                 FALSE, 0), tolerance = 1e-3)
    ## two calls just above it were selected for being there
    at_limit <- .pairMLE(21, 1000, 32, 1500, 0.003, 20L, 30L, FALSE, 0.02)
    expect_lt(at_limit, 0.021)
    ## a call with a silent partner is tested below its own frequency
    one <- .pairMLE(45, 1500, NA, 1500, 0.003, 30L, 30L, TRUE, 0.02)
    expect_lt(one, 0.03)
    expect_gt(one, 0.005)
})

test_that("under the model the test rejects at about its level, and the binomial does not", {
    set.seed(20261128)
    n <- 400
    rho <- 0.004
    p <- stats::runif(n, 0.05, 0.4)
    k <- (1 - rho) / rho
    x1 <- stats::rbinom(n, 2000, stats::rbeta(n, p * k, (1 - p) * k))
    x2 <- stats::rbinom(n, 2000, stats::rbeta(n, p * k, (1 - p) * k))
    bb <- vapply(seq_len(n), function(i)
        .pairTest(x1[i], 2000, x2[i], 2000, rho, 0, FALSE), numeric(1))
    bin <- vapply(seq_len(n), function(i)
        .pairTest(x1[i], 2000, x2[i], 2000, 0, 0, FALSE), numeric(1))
    ## 400 pairs: a level of 0.05 gives 20 rejections, give or take 9
    expect_gt(mean(bb <= 0.05), 0.02)
    expect_lt(mean(bb <= 0.05), 0.09)
    ## read depth alone leaves most of this spread unexplained
    expect_gt(mean(bin <= 0.05), 0.4)
})

# -- The rule ------------------------------------------------------------------

test_that("ConcordanceRule() makes a sampling rule for the two sampling methods", {
    fixed <- ConcordanceRule()
    expect_identical(class(fixed)[1], "ConcordanceRule")
    expect_identical(methods::slotNames(fixed),
                     c("freqTolerance", "requireBothDetected"))
    expect_identical(ConcordanceRule(method = "fixed"), fixed)

    r <- ConcordanceRule(method = "betabinom")
    expect_s4_class(r, "SamplingConcordanceRule")
    expect_false(methods::is(r, "ConcordanceRule"))
    expect_identical(r@method, "betabinom")
    expect_identical(r@alpha, 0.05)
    expect_identical(r@overdispersion, NA_real_)
    expect_identical(r@detectionLimit, NA_real_)
    expect_true(r@requireBothDetected)

    b <- ConcordanceRule(method = "binomial", alpha = 0.01,
                         detectionLimit = 0.03, requireBothDetected = FALSE)
    expect_identical(b@overdispersion, 0)
    expect_identical(b@alpha, 0.01)
    expect_identical(b@detectionLimit, 0.03)
    expect_false(b@requireBothDetected)
    expect_identical(ConcordanceRule(method = "binomial",
                                     overdispersion = 0)@overdispersion, 0)

    by_group <- ConcordanceRule(method = "betabinom",
                                overdispersion = c(a = 0.001, b = 0.01))
    expect_identical(by_group@overdispersion, c(a = 0.001, b = 0.01))
    ## an integer is stored as a double, as for freqTolerance
    expect_identical(ConcordanceRule(method = "betabinom",
                                     overdispersion = 0L)@overdispersion, 0)
})

test_that("ConcordanceRule() refuses an argument its method does not use", {
    expect_error(ConcordanceRule(method = "fixed", alpha = 0.1),
                 "does not use 'alpha'")
    expect_error(ConcordanceRule(overdispersion = 0.01),
                 "does not use 'overdispersion'")
    expect_error(ConcordanceRule(detectionLimit = 0.03, alpha = 0.1),
                 "does not use 'alpha', 'detectionLimit'")
    expect_error(ConcordanceRule(freqTolerance = 0.1, method = "betabinom"),
                 "does not use 'freqTolerance'")
    expect_error(ConcordanceRule(method = "binomial", overdispersion = 0.01),
                 "has no overdispersion")
    expect_error(ConcordanceRule(method = "poisson"), "should be one of")
})

test_that("a SamplingConcordanceRule holds only settings the test can use", {
    expect_error(ConcordanceRule(method = "betabinom", overdispersion = 0.5),
                 "must lie in \\[0, 1/3\\]")
    expect_error(ConcordanceRule(method = "betabinom", overdispersion = -0.1),
                 "must lie in \\[0, 1/3\\]")
    expect_error(ConcordanceRule(method = "betabinom",
                                 overdispersion = c(0.1, 0.2)),
                 "named by replicate group")
    expect_error(ConcordanceRule(method = "betabinom",
                                 overdispersion = c(a = 0.1, a = 0.2)),
                 "named by replicate group")
    expect_error(ConcordanceRule(method = "betabinom",
                                 overdispersion = c(a = 0.1, b = NA)),
                 "none of them NA")
    expect_error(ConcordanceRule(method = "betabinom", alpha = 0),
                 "'alpha' must be a single number between 0 and 1")
    expect_error(ConcordanceRule(method = "betabinom", alpha = c(0.05, 0.1)),
                 "'alpha' must be a single number between 0 and 1")
    expect_error(ConcordanceRule(method = "betabinom", alpha = "0.05"),
                 "'alpha' must be numeric, not character")
    expect_error(ConcordanceRule(method = "betabinom", detectionLimit = 1),
                 "'detectionLimit' must be a single frequency")
    expect_error(ConcordanceRule(method = "betabinom",
                                 requireBothDetected = NA),
                 "'requireBothDetected' must be a single non-NA logical")
    expect_error(ConcordanceRule(method = "betabinom",
                                 requireBothDetected = "yes"),
                 "must be TRUE or FALSE, not character")
    ## a slot changed after construction is caught where the rule is used
    r <- ConcordanceRule(method = "betabinom", overdispersion = 0.01)
    r@method <- "binomial"
    expect_error(validObject(r), "'overdispersion' is 0 for method")
    f <- ISNVFilter(replicateConc = ConcordanceRule(method = "betabinom"))
    f@replicateConc@alpha <- 2
    expect_error(validObject(f), "'replicateConc': .*alpha")
})

test_that("an ISNVFilter takes either kind of rule and shows it", {
    r <- ConcordanceRule(method = "betabinom", overdispersion = 0.003,
                         detectionLimit = 0.03, requireBothDetected = FALSE)
    f <- ISNVFilter(replicateConc = r)
    expect_identical(f@replicateConc, r)
    expect_output(show(r), "SamplingConcordanceRule object")
    expect_output(show(r), "overdispersion: +0.003")
    expect_output(show(r), "detectionLimit: +0.03")
    expect_output(show(ConcordanceRule(method = "betabinom")),
                  "overdispersion: +estimated from the data")
    expect_output(show(ConcordanceRule(method = "betabinom")),
                  "detectionLimit: +none")
    expect_output(show(ConcordanceRule(method = "betabinom",
        overdispersion = c(a = 0.001, b = 0.01))),
        "2 replicate group\\(s\\), 0.001 to 0.01")
    expect_output(show(f), paste0(
        "replicateConc: method betabinom, alpha 0.05, overdispersion ",
        "0.003, detectionLimit 0.03, requireBothDetected FALSE"))
    ## a fixed rule prints its tolerance and requireBothDetected
    expect_output(show(ISNVFilter(replicateConc = ConcordanceRule(0.1))),
                  "replicateConc: freqTolerance 0.1, requireBothDetected TRUE")
})

# -- The table -----------------------------------------------------------------

test_that("calcReplicateConcordance() returns one row per site and pair", {
    whe <- .conc_fixture()
    tab <- calcReplicateConcordance(whe, overdispersion = 0.002)
    expect_s4_class(tab, "DataFrame")
    expect_identical(colnames(tab), c(
        "site", "seqnames", "pos", "replicate_group", "sample1", "sample2",
        "alt1", "depth1", "alt2", "depth2", "reported", "depth_imputed",
        "freq_diff", "overdispersion", "p_value", "site_p", "fdr"))
    expect_identical(nrow(tab), 16L)
    expect_identical(sum(tab$reported == "both"), 15L)
    ## position 500 was called by replicate 1 only: listed, not tested
    one <- tab[tab$reported != "both", ]
    expect_identical(one$pos, 500L)
    expect_identical(one$reported, "first")
    expect_true(is.na(one$alt2))
    expect_true(is.na(one$p_value))
    ## the two sites built to disagree stand out, and nothing else does
    expect_identical(tab$pos[which(tab$fdr <= 0.05)], c(198L, 456L))
    expect_true(all(tab$fdr[tab$reported == "both" &
                            !tab$pos %in% c(198L, 456L)] > 0.5))
    ## with two replicates a site's p-value is its pair's, and the
    ## adjustment is Benjamini and Hochberg's across the sites tested
    tested <- !is.na(tab$p_value)
    expect_identical(tab$site_p, tab$p_value)
    expect_equal(tab$fdr[tested],
                 stats::p.adjust(tab$p_value[tested], "BH"))
    expect_equal(tab$freq_diff[tested],
                 abs(tab$alt1 / tab$depth1 - tab$alt2 / tab$depth2)[tested])
    expect_true(all(tab$overdispersion == 0.002))
    md <- S4Vectors::metadata(tab)
    expect_identical(md$method, "betabinom")
    expect_identical(md$overdispersion, "0.002")
    expect_true(is.na(md$detectionLimit))
    expect_true(md$requireBothDetected)
})

test_that("a site called in one replicate is tested against the limit when one is given", {
    whe <- .conc_fixture()
    tab <- calcReplicateConcordance(whe, overdispersion = 0.002,
        detectionLimit = 0.03, requireBothDetected = FALSE)
    one <- tab[tab$reported != "both", ]
    ## 40 of 1000 reads, 4%, against a limit of 3%: one point above it
    expect_equal(one$freq_diff, 0.01)
    expect_gt(one$p_value, 0.05)
    ## the silent replicate's depth is not in the file: the median depth
    ## of its own calls stands in
    expect_true(one$depth_imputed)
    expect_identical(one$depth2,
        stats::median(tab$depth2[tab$reported == "both"]))
    expect_false(any(tab$depth_imputed[tab$reported == "both"]))
    ## without a limit such a site cannot be tested
    expect_true(is.na(calcReplicateConcordance(whe, overdispersion = 0.002,
        requireBothDetected = FALSE)$p_value[8]))
})

test_that("the binomial method is the beta-binomial with no overdispersion", {
    whe <- .conc_fixture()
    bin <- calcReplicateConcordance(whe, method = "binomial")
    expect_identical(bin$p_value,
        calcReplicateConcordance(whe, overdispersion = 0)$p_value)
    expect_true(all(bin$overdispersion == 0))
    bb <- calcReplicateConcordance(whe, overdispersion = 0.01)
    ok <- !is.na(bin$p_value)
    expect_true(all(bb$p_value[ok] >= bin$p_value[ok]))
    expect_error(calcReplicateConcordance(whe, method = "binomial",
                                          overdispersion = 0.01),
                 "has no overdispersion")
    ## a 0 is a 0 whichever way it is written, here as for the rule
    expect_identical(calcReplicateConcordance(whe, method = "binomial",
                                              overdispersion = 0L)$p_value,
                     bin$p_value)
    expect_identical(slot(ConcordanceRule(method = "binomial",
                                          overdispersion = 0L),
                          "overdispersion"), 0)
    ## and a bare NA means no detection limit, as NA_real_ does
    expect_identical(calcReplicateConcordance(whe, overdispersion = 0.01,
                                              detectionLimit = NA),
                     bb)
})

test_that("three replicates give a site the smallest pairwise p-value times three", {
    alt <- cbind(a1 = c(200L, 150L), a2 = c(210L, 155L), a3 = c(320L, 149L))
    whe <- .conc_whe(alt, matrix(1000L, 2, 3), group = c("a", "a", "a"))
    tab <- calcReplicateConcordance(whe, overdispersion = 0.001)
    expect_identical(nrow(tab), 6L)
    expect_identical(paste(tab$sample1, tab$sample2)[tab$site == 1],
                     c("a1 a2", "a1 a3", "a2 a3"))
    for (s in 1:2) {
        rows <- tab$site == s
        expect_equal(unique(tab$site_p[rows]),
                     min(1, 3 * min(tab$p_value[rows])))
    }
    ## one adjusted value per site, from the two site p-values
    expect_equal(unique(tab$fdr[tab$site == 1]),
                 stats::p.adjust(c(tab$site_p[1], tab$site_p[4]), "BH")[1])
    flagged <- flagReplicateDiscordance(whe, method = "betabinom",
                                        overdispersion = 0.001)
    q <- SummarizedExperiment::assay(flagged, "qcPass")
    expect_identical(unname(q[1, ]), c(FALSE, FALSE, FALSE))
    expect_identical(unname(q[2, ]), c(TRUE, TRUE, TRUE))
})

test_that("an overdispersion can be given for each replicate group", {
    ## the same six-point difference in two samples
    alt <- cbind(a1 = c(200L, NA), a2 = c(260L, NA),
                 b1 = c(NA, 200L), b2 = c(NA, 260L))
    whe <- .conc_whe(alt, matrix(1000L, 2, 4), group = c("a", "a", "b", "b"))
    tab <- calcReplicateConcordance(whe,
        overdispersion = c(a = 0, b = 0.02))
    expect_identical(tab$overdispersion, c(0, 0.02))
    expect_lt(tab$p_value[1], 0.01)
    expect_gt(tab$p_value[2], 0.3)
    expect_error(calcReplicateConcordance(whe, overdispersion = c(a = 0)),
                 "names no value for replicate group\\(s\\): b")
    ## every value needs the name of its group
    expect_error(calcReplicateConcordance(whe,
                     overdispersion = c(a = 0, 0.02)),
                 "named by replicate group")
    expect_error(ConcordanceRule(method = "betabinom",
                                 overdispersion = c(a = 0, 0.02)),
                 "named by replicate group")
    flagged <- flagReplicateDiscordance(whe, method = "betabinom",
        overdispersion = c(a = 0, b = 0.02))
    q <- SummarizedExperiment::assay(flagged, "qcPass")
    expect_identical(unname(q[1, c("a1", "a2")]), c(FALSE, FALSE))
    expect_identical(unname(q[2, c("b1", "b2")]), c(TRUE, TRUE))
    expect_identical(qcLog(flagged)$value[3],
                     "per replicate group, 0 to 0.02")
})

test_that("a recorded frequency below the limit is a count, and lifts the limit for its pair", {
    ## replicate 2 recorded 0 of 1000 reads at site 1; at site 2 it made
    ## no call
    alt <- cbind(r1 = c(60L, 60L), r2 = c(0L, NA))
    whe <- .conc_whe(alt, matrix(1000L, 2, 2), group = c("g", "g"))
    tab <- calcReplicateConcordance(whe, overdispersion = 0.003,
        detectionLimit = 0.03, requireBothDetected = FALSE)
    expect_identical(tab$reported, c("both", "first"))
    ## 6% against a recorded 0%: tested as the two counts they are
    expect_equal(tab$freq_diff[1], 0.06)
    expect_equal(tab$p_value[1], .pairTest(60, 1000, 0, 1000, 0.003, 0,
                                           FALSE))
    ## 6% against silence at a limit of 3%: three points above the limit
    expect_equal(tab$freq_diff[2], 0.03)
    expect_gt(tab$p_value[2], tab$p_value[1])
})

test_that("the comparison needs depths, and says what it could not test", {
    freq <- cbind(r1 = c(0.10, 0.20), r2 = c(0.11, 0.35))
    gr <- GenomicRanges::GRanges("seg", IRanges::IRanges(c(10, 20), width = 1))
    cd <- S4Vectors::DataFrame(sample_id = c("r1", "r2"),
        replicate_group = c("g", "g"), row.names = c("r1", "r2"))
    no_depth <- WithinHostExperiment(assays = list(altFreq = freq),
                                     rowRanges = gr, colData = cd)
    expect_error(calcReplicateConcordance(no_depth, overdispersion = 0.01),
                 "no 'totalDepth' assay")
    expect_error(flagReplicateDiscordance(no_depth, method = "betabinom",
                                          overdispersion = 0.01),
                 "no 'totalDepth' assay")
    ## without counts the count is the frequency times the depth, rounded
    depth <- matrix(c(1000L, NA, 1000L, 1000L), 2, 2, dimnames = dimnames(freq))
    part <- WithinHostExperiment(
        assays = list(altFreq = freq, totalDepth = depth),
        rowRanges = gr, colData = cd)
    tab <- calcReplicateConcordance(part, overdispersion = 0.01)
    expect_identical(tab$alt1[1], 100)
    expect_identical(tab$alt2[1], 110)
    expect_true(is.na(tab$p_value[2]))
    expect_warning(
        flagged <- flagReplicateDiscordance(part, method = "betabinom",
                                            overdispersion = 0.01),
        "1 comparison\\(s\\) untested and unflagged: 1 without a usable count")
    expect_true(all(SummarizedExperiment::assay(flagged, "qcPass")))
    expect_error(calcReplicateConcordance(part, overdispersion = 0.5),
                 "'overdispersion' must be a single number in \\[0, 1/3\\]")
    expect_error(calcReplicateConcordance(part, detectionLimit = 1.5),
                 "'detectionLimit' must be a single frequency")
    expect_error(calcReplicateConcordance(part, requireBothDetected = NA),
                 "'requireBothDetected' must be TRUE or FALSE")
    expect_error(calcReplicateConcordance(freq), "must be a WithinHostExperiment")
    cd$replicate_group <- NULL
    lone <- WithinHostExperiment(
        assays = list(altFreq = freq, totalDepth = depth),
        rowRanges = gr, colData = cd)
    expect_error(calcReplicateConcordance(lone, overdispersion = 0.01),
                 "needs a 'replicate_group' column")
})

test_that("the shipped duplicate sequencing of two hosts is compared replicate by replicate", {
    ## four calls of Bendall et al. (2023), each reported by both replicates
    ## of its host, above the study's limit of 2%
    hosts <- c("MHM1143", "MHM1184")
    files <- system.file("extdata",
        paste0(rep(hosts, each = 2L), "_rep", 1:2, ".tsv"),
        package = "WithinHostExperiment")
    expect_true(all(nzchar(files)))
    whe <- readWithinHostTable(files, format = "ivar",
        colData = S4Vectors::DataFrame(
            sample_id = paste0(rep(hosts, each = 2L), "_rep", 1:2),
            replicate_group = rep(hosts, each = 2L)))
    tab <- calcReplicateConcordance(whe, overdispersion = 0.001,
                                    detectionLimit = 0.02)
    expect_identical(tab$pos, c(13571L, 24933L, 1684L, 26256L))
    expect_identical(tab$replicate_group, rep(hosts, each = 2L))
    expect_identical(tab$reported, rep("both", 4L))
    expect_identical(tab$alt1, c(52, 115, 66, 103))
    expect_identical(tab$depth1, c(1287, 2141, 1817, 3517))
    expect_identical(tab$alt2, c(40, 136, 18, 25))
    expect_identical(tab$depth2, c(744, 1830, 869, 839))
    ## one call differs by more than two points: a two-point tolerance
    ## flags it in both replicates, the default of five points flags none
    expect_identical(which(tab$freq_diff > 0.02), 2L)
    two <- flagReplicateDiscordance(whe, freqTolerance = 0.02)
    expect_identical(sum(!SummarizedExperiment::assay(two, "qcPass")), 2L)
    five <- flagReplicateDiscordance(whe)
    expect_true(all(SummarizedExperiment::assay(five, "qcPass")))
    ## the binomial test sides with the two-point tolerance; an
    ## overdispersion of 0.001 leaves the difference unremarkable
    bin <- calcReplicateConcordance(whe, method = "binomial",
                                    detectionLimit = 0.02)
    expect_lt(bin$p_value[2], 0.01)
    expect_gt(tab$p_value[2], 0.1)
    expect_true(all(tab$p_value > bin$p_value))
    expect_true(all(tab$fdr > 0.05))
})

test_that("replicates without a call give an empty table of the same columns", {
    none <- matrix(NA_integer_, 3, 2, dimnames = list(NULL, c("r1", "r2")))
    empty <- .conc_whe(none, none, group = c("g", "g"))
    tab <- calcReplicateConcordance(empty, overdispersion = 0.002)
    expect_s4_class(tab, "DataFrame")
    expect_identical(nrow(tab), 0L)
    ## the columns and their types are those of a table with rows
    full <- calcReplicateConcordance(.conc_fixture(), overdispersion = 0.002)
    expect_identical(colnames(tab), colnames(full))
    expect_identical(vapply(tab, function(z) class(z)[1], ""),
                     vapply(full, function(z) class(z)[1], ""))
    ## nothing to flag, and the settings are logged all the same
    flagged <- flagReplicateDiscordance(empty, method = "betabinom",
                                        overdispersion = 0.002)
    expect_identical(sum(qcLog(flagged)$n_flagged), 0L)
    expect_identical(nrow(qcLog(flagged)), 5L)
    ## and nothing to estimate from
    expect_error(estimateOverdispersion(empty, nBoot = 0),
                 "Too few replicate pairs")
    expect_error(flagReplicateDiscordance(empty, method = "betabinom"),
                 "Give 'overdispersion' a value")
})

test_that("a replicate with no call of its own borrows its partner's depth", {
    alt <- cbind(r1 = c(40L, 90L), r2 = c(NA_integer_, NA_integer_))
    depth <- cbind(r1 = c(1000L, 3000L), r2 = c(NA_integer_, NA_integer_))
    whe <- .conc_whe(alt, depth, group = c("g", "g"))
    tab <- calcReplicateConcordance(whe, overdispersion = 0.002,
        detectionLimit = 0.02, requireBothDetected = FALSE)
    expect_identical(tab$reported, c("first", "first"))
    expect_true(all(tab$depth_imputed))
    expect_identical(tab$depth2, tab$depth1)
    expect_equal(tab$freq_diff, c(0.02, 0.01))
    expect_true(all(tab$p_value > 0 & tab$p_value <= 1))
    ## with the default the site is not tested, and fails by rule
    by_rule <- calcReplicateConcordance(whe, overdispersion = 0.002)
    expect_true(all(is.na(by_rule$p_value)))
    flagged <- flagReplicateDiscordance(whe, method = "betabinom",
                                        overdispersion = 0.002)
    expect_false(any(SummarizedExperiment::assay(flagged, "qcPass")))
})

# -- The overdispersion --------------------------------------------------------

test_that("estimateOverdispersion() recovers the overdispersion replicates were drawn with", {
    set.seed(20261128)
    whe <- .conc_simulate(n_groups = 20, n_sites = 4, rho = 0.005)
    est <- estimateOverdispersion(whe, method = "likelihood", nBoot = 100)
    expect_s4_class(est, "DataFrame")
    expect_identical(colnames(est), c("overdispersion", "lower", "upper",
        "unrelated_share", "n_pairs", "n_groups", "method"))
    expect_identical(est$n_pairs, 80L)
    expect_identical(est$n_groups, 20L)
    expect_identical(est$method, "likelihood")
    expect_true(is.na(est$unrelated_share))
    ## eighty pairs fix it to within a factor of two
    expect_gt(est$overdispersion, 0.0025)
    expect_lt(est$overdispersion, 0.01)
    expect_lt(est$lower, est$overdispersion)
    expect_gt(est$upper, est$overdispersion)
    ## replicates that differ by binomial sampling alone have none
    set.seed(1)
    binom <- .conc_simulate(n_groups = 20, n_sites = 4, rho = 0)
    none <- estimateOverdispersion(binom, method = "likelihood", nBoot = 0)
    expect_lt(none$overdispersion, 5e-4)
    expect_true(is.na(none$lower))
    expect_true(is.na(none$upper))
})

test_that("the robust estimate does not count unrelated replicates as dispersion", {
    set.seed(20261128)
    whe <- .conc_simulate(n_groups = 25, n_sites = 4, rho = 0.003,
                          unrelated = 0.2)
    lik <- estimateOverdispersion(whe, method = "likelihood", nBoot = 0)
    rob <- estimateOverdispersion(whe, method = "robust", nBoot = 0)
    ## a fifth of the pairs are unrelated: taken as dispersion they
    ## multiply the estimate, set aside they leave it near 0.003
    expect_gt(lik$overdispersion, 3 * rob$overdispersion)
    expect_gt(rob$overdispersion, 0.0012)
    expect_lt(rob$overdispersion, 0.0075)
    expect_gt(rob$unrelated_share, 0.08)
    expect_lt(rob$unrelated_share, 0.35)
    ## a rule with no overdispersion estimates it this way and says so
    got <- flagReplicateDiscordance(whe, method = "betabinom")
    expect_identical(qcLog(got)$value[3], sprintf(
        "%s (estimated from 100 pairs)",
        format(signif(rob$overdispersion, 4))))
    tab <- calcReplicateConcordance(whe)
    expect_equal(unique(tab$overdispersion), rob$overdispersion)
    ## with the inflated estimate fewer sites stand out
    n_rob <- sum(tab$fdr <= 0.05)
    n_lik <- sum(calcReplicateConcordance(whe,
        overdispersion = lik$overdispersion)$fdr <= 0.05)
    expect_gt(n_rob, 8L)
    expect_lt(n_lik, n_rob)
})

test_that("estimateOverdispersion() checks its arguments", {
    set.seed(2)
    whe <- .conc_simulate(n_groups = 10, n_sites = 3, rho = 0.002)
    expect_error(estimateOverdispersion(whe, nBoot = -1),
                 "'nBoot' must be a single non-negative whole number")
    expect_error(estimateOverdispersion(whe, nBoot = 2.5),
                 "'nBoot' must be a single non-negative whole number")
    expect_error(estimateOverdispersion(whe, level = 1),
                 "'level' must be a single number between 0 and 1")
    expect_error(estimateOverdispersion(whe, method = "moment"),
                 "should be one of")
    expect_error(estimateOverdispersion(whe, detectionLimit = -0.1),
                 "'detectionLimit' must be a single frequency")
    expect_identical(
        estimateOverdispersion(whe, detectionLimit = NA, nBoot = 0),
        estimateOverdispersion(whe, nBoot = 0))
    ## the same seed gives the same interval
    set.seed(3)
    a <- estimateOverdispersion(whe, method = "likelihood", nBoot = 30)
    set.seed(3)
    b <- estimateOverdispersion(whe, method = "likelihood", nBoot = 30)
    expect_identical(a, b)
})

test_that("a rule that estimates from very many pairs says that it takes time", {
    set.seed(4)
    whe <- .conc_simulate(n_groups = 10, n_sites = 3, rho = 0.002)
    pairs <- .replicatePairs(whe, 0, TRUE)
    expect_identical(sum(pairs$testable), 30L)
    ## thirty pairs stand in for the thousands at which the message is due
    expect_message(
        est <- .resolveOverdispersion(NA_real_, pairs, TRUE, many = 30L),
        "Estimating the overdispersion from 30 replicate pairs.*can be given as 'overdispersion' instead")
    ## below the number the estimate is made in silence, and is the same
    expect_no_message(
        quiet <- .resolveOverdispersion(NA_real_, pairs, TRUE, many = 31L))
    expect_identical(quiet, est)
    ## a value that is given is used as it is, and nothing is announced
    expect_no_message(
        given <- .resolveOverdispersion(0.002, pairs, TRUE, many = 30L))
    expect_identical(given$value, 0.002)
    ## the rule and the table estimate through it, in silence at this size
    expect_no_message(tab <- calcReplicateConcordance(whe))
    expect_equal(unique(tab$overdispersion), est$value)
    expect_identical(.manyPairsForOverdispersion, 2000L)
})

# -- The flags -----------------------------------------------------------------

test_that("flagReplicateDiscordance() flags by the model and logs what it used", {
    whe <- .conc_fixture()
    got <- flagReplicateDiscordance(whe, method = "betabinom",
                                    overdispersion = 0.002)
    q <- SummarizedExperiment::assay(got, "qcPass")
    pos <- BiocGenerics::start(SummarizedExperiment::rowRanges(got))
    ## the two discordant sites and the site one replicate did not call,
    ## in both replicates
    expect_identical(pos[!q[, 1]], c(198L, 456L, 500L))
    expect_identical(q[, 1], q[, 2])
    log <- qcLog(got)
    expect_identical(log$step, rep("replicate_discordance", 5))
    expect_identical(log$parameter, c("method", "alpha", "overdispersion",
                                      "detectionLimit", "requireBothDetected"))
    expect_identical(log$value, c("betabinom", "0.05", "0.002", "none", "TRUE"))
    expect_identical(log$n_flagged, c(6L, 0L, 0L, 0L, 0L))
    expect_identical(log$n_passed, rep(26L, 5))
    ## the fixed rule logs only freqTolerance and requireBothDetected
    fixed <- flagReplicateDiscordance(whe, freqTolerance = 0.05)
    expect_identical(qcLog(fixed)$parameter,
                     c("freqTolerance", "requireBothDetected"))
    expect_identical(qcLog(flagReplicateDiscordance(whe))$value,
                     c("0.05", "TRUE"))
})

test_that("a site called by one replicate fails, is tested or is left unflagged", {
    whe <- .conc_fixture()
    pos <- BiocGenerics::start(SummarizedExperiment::rowRanges(whe))
    flagged <- function(...) {
        q <- SummarizedExperiment::assay(
            flagReplicateDiscordance(whe, method = "betabinom",
                                     overdispersion = 0.002, ...), "qcPass")
        pos[!q[, 1]]
    }
    ## requireBothDetected = TRUE: it fails, with or without a limit
    expect_identical(flagged(), c(198L, 456L, 500L))
    expect_identical(flagged(detectionLimit = 0.03), c(198L, 456L, 500L))
    ## FALSE with a limit: tested, and 4% against a limit of 3% passes
    expect_identical(flagged(detectionLimit = 0.03,
                             requireBothDetected = FALSE), c(198L, 456L))
    ## FALSE without a limit: left unflagged, and said so
    expect_warning(
        left <- flagged(requireBothDetected = FALSE),
        "1 called in one replicate only, which can be tested as below a detectionLimit")
    expect_identical(left, c(198L, 456L))
})

test_that("flagISNV() applies a sampling rule as flagReplicateDiscordance() does", {
    whe <- .conc_fixture()
    rule <- ConcordanceRule(method = "betabinom", overdispersion = 0.002)
    got <- flagISNV(whe, ISNVFilter(replicateConc = rule))
    want <- flagReplicateDiscordance(flagISNV(whe, ISNVFilter()),
                                     method = "betabinom",
                                     overdispersion = 0.002)
    expect_identical(SummarizedExperiment::assay(got, "qcPass"),
                     SummarizedExperiment::assay(want, "qcPass"))
    cols <- c("step", "parameter", "value", "n_flagged", "n_passed")
    expect_identical(as.data.frame(qcLog(got))[, cols],
                     as.data.frame(qcLog(want))[, cols])
    expect_identical(slot(qcFilters(got)[[1]], "replicateConc"), rule)
    ## the stored filter is still a valid one, so the object can be subset
    expect_true(validObject(got[1:3, ]))
    ## a rule with nothing to compare is an error for either kind of rule
    lone <- whe
    SummarizedExperiment::colData(lone)$replicate_group <- c("a", "b")
    expect_error(flagISNV(lone, ISNVFilter(replicateConc = rule)),
                 "two or more samples")
})

test_that("flagReplicateDiscordance() refuses an argument its method does not use", {
    whe <- .conc_fixture()
    expect_error(flagReplicateDiscordance(whe, alpha = 0.1),
                 "does not use 'alpha'")
    expect_error(flagReplicateDiscordance(whe, overdispersion = 0.01),
                 "does not use 'overdispersion'")
    expect_error(flagReplicateDiscordance(whe, freqTolerance = 0.1,
                                          method = "binomial"),
                 "does not use 'freqTolerance'")
    expect_error(flagReplicateDiscordance(whe, method = "binomial",
                                          overdispersion = 0.01),
                 "has no overdispersion")
    expect_error(flagReplicateDiscordance(whe, method = "betabinom",
                                          overdispersion = 0.5),
                 "must lie in \\[0, 1/3\\]")
    ## fifteen pairs are too few to estimate an overdispersion from
    expect_error(flagReplicateDiscordance(whe, method = "betabinom"),
                 "Too few replicate pairs .*15 that can be tested")
    expect_error(estimateOverdispersion(whe),
                 "Too few replicate pairs .*15 that can be tested")
})
