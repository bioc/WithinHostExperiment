# R/qc-concordance.R
# Replicate concordance judged against a sampling model

#' @include methods.R
#' @importFrom SummarizedExperiment assay assayNames colData rowRanges
#' @importFrom S4Vectors DataFrame
NULL

# ============================================================
# The sampling model of one replicate
# ============================================================
#
# A replicate reads x alternative alleles in n reads at a site whose
# frequency in the sample is p. With overdispersion rho = 0 the count is
# binomial. With rho > 0 the library carries its own frequency, drawn from
# a beta law with mean p and variance rho * p * (1 - p), and the count is
# beta-binomial: its variance is n p (1 - p) (1 + (n - 1) rho), so 1 / rho
# acts as a ceiling on the number of reads that count as independent.
# A caller that reports frequencies of at least 'limit' reports the site
# when x >= ceiling(n * limit); below that the replicate is silent, which
# says the count was below the limit, not that it was 0.

## Frequencies closer than this are taken as equal, so that an observed
## difference is counted among the differences at least as large
.concEps <- 1e-9

## Frequencies handed to the model are kept inside the open unit interval
.clampP <- function(p) pmin(pmax(p, 1e-9), 1 - 1e-9)

## log probability of the count x: binomial where rho is 0, beta-binomial
## elsewhere. Vectorised over x, p and rho; n is a scalar.
.logPmf <- function(x, n, p, rho) {
    betabinom <- function(x, p, rho) {
        k <- (1 - rho) / rho
        a <- p * k
        b <- (1 - p) * k
        lchoose(n, x) + lbeta(x + a, n - x + b) - lbeta(a, b)
    }
    if (length(rho) == 1L) {
        if (rho < 1e-9) return(stats::dbinom(x, n, p, log = TRUE))
        return(betabinom(x, p, rho))
    }
    len <- max(length(x), length(p), length(rho))
    x <- rep_len(x, len)
    p <- rep_len(p, len)
    rho <- rep_len(rho, len)
    out <- numeric(len)
    binom <- rho < 1e-9
    out[binom] <- stats::dbinom(x[binom], n, p[binom], log = TRUE)
    out[!binom] <- betabinom(x[!binom], p[!binom], rho[!binom])
    out
}

## Evaluates 'expr' without the warnings that say a probability underflowed
## to 0; every other warning is passed on
.quietUnderflow <- function(expr) {
    withCallingHandlers(expr, warning = function(w) {
        if (grepl("underflow", conditionMessage(w), fixed = TRUE))
            invokeRestart("muffleWarning")
    })
}

## Smallest count that a caller reporting frequencies of at least 'limit'
## reports at depth n; 0 when there is no limit
.detectCount <- function(n, limit) {
    if (is.na(limit) || limit <= 0) return(0L)
    as.integer(ceiling(n * limit - .concEps))
}

## The stretch of lo..hi outside which the count has less than exp(-37) of
## the probability it has near its mode inside the range. The law is
## unimodal, so the search doubles its step away from the mode until the
## probability has fallen that far.
.massWindow <- function(n, p, rho, lo, hi) {
    m <- min(max(round(n * p), lo), hi)
    floor_at <- .logPmf(m, n, p, rho) - 37
    edge <- function(from, to, sign) {
        if (from == to) return(to)
        step <- 1
        repeat {
            x <- from + sign * step
            if (sign * (x - to) >= 0) return(to)
            if (.logPmf(x, n, p, rho) <= floor_at) return(x)
            step <- step * 2
        }
    }
    c(edge(m, lo, -1), edge(m, hi, 1))
}

## log P(lo <= X <= hi) for the count of one replicate
.logMass <- function(n, p, rho, lo, hi) {
    lo <- max(lo, 0)
    hi <- min(hi, n)
    if (lo > hi) return(-Inf)
    w <- .massWindow(n, p, rho, lo, hi)
    .logSumExp(.logPmf(w[1L]:w[2L], n, p, rho))
}

## log P(X < cmin) and log P(X >= cmin) at each frequency of the vector p:
## the replicate is silent, or reports. rho is one value or a vector
## alongside p. Whichever of the two probabilities is close to 1 is taken
## as the complement of the other, so neither loses its digits.
.logSilentReport <- function(n, p, rho, cmin) {
    np <- length(p)
    rho <- rep_len(rho, np)
    if (cmin <= 0L)
        return(list(silent = rep(-Inf, np), report = rep(0, np)))
    if (cmin > n)
        return(list(silent = rep(0, np), report = rep(-Inf, np)))
    silent <- report <- numeric(np)
    binom <- rho < 1e-9
    if (any(binom)) {
        ## a probability too small to hold comes back as -Inf with a
        ## warning; -Inf is the answer wanted, the warning is not
        .quietUnderflow({
            silent[binom] <- stats::pbinom(cmin - 1, n, p[binom],
                                           log.p = TRUE)
            report[binom] <- stats::pbinom(cmin - 1, n, p[binom],
                                           lower.tail = FALSE, log.p = TRUE)
        })
    }
    bb <- which(!binom)
    if (length(bb)) {
        ## the counts below cmin, summed for every frequency at once. The
        ## count 0 has probability B(a, n + b) / B(a, b), and each further
        ## count follows from the one before it:
        ## P(x + 1) / P(x) = (n - x) (x + a) / ((x + 1) (n - x - 1 + b))
        k <- (1 - rho[bb]) / rho[bb]
        a <- p[bb] * k
        b <- (1 - p[bb]) * k
        lp <- lbeta(a, n + b) - lbeta(a, b)
        total <- exp(lp)
        for (x in seq_len(cmin - 1L) - 1L) {
            lp <- lp + log((n - x) / (x + 1)) + log(x + a) -
                log(n - x - 1 + b)
            total <- total + exp(lp)
        }
        s <- pmin(log(total), 0)
        r <- log1p(-exp(s))
        ## a report rarer than one in ten million is summed from its own
        ## tail
        for (i in which(s > log1p(-1e-7))) {
            r[i] <- .logMass(n, p[bb[i]], rho[bb[i]], cmin, n)
            s[i] <- log1p(-exp(r[i]))
        }
        silent[bb] <- s
        report[bb] <- r
    }
    list(silent = silent, report = report)
}

# ============================================================
# One pair of replicates
# ============================================================
#
# A pair is (x1, n1, x2, n2). A count of NA is a silent replicate: its
# count is known only to be below its detection count. 'either' says what
# the pair was kept for. FALSE: both replicates had to report it, so every
# probability is taken given that both report. TRUE: one report was enough,
# so probabilities are taken given at least one report, and a silent
# replicate enters as a censored count.

## log probability that a pair is kept, from the log probabilities that
## each replicate reports
.logKept <- function(logd1, logd2, either) {
    if (!either) return(logd1 + logd2)
    m <- pmax(logd1, logd2)
    ## d1 + d2 - d1 d2, scaled by the larger so that two small
    ## probabilities keep their digits
    out <- m + log(exp(logd1 - m) + exp(logd2 - m) - exp(logd1 + logd2 - m))
    out[!is.finite(m)] <- -Inf
    out
}

## log-likelihood less the log probability of being kept. A frequency at
## which the pair could not have been kept explains nothing: -Inf.
.givenKept <- function(ll, kept) {
    out <- ll - kept
    out[is.nan(out) | out == Inf] <- -Inf
    out
}

## log-likelihood of one pair at each frequency of the vector p, given
## that the pair was kept
.pairLogLik <- function(p, x1, n1, x2, n2, rho, c1, c2, either) {
    truncated <- c1 > 0L || c2 > 0L
    if (truncated || is.na(x1) || is.na(x2)) {
        sr1 <- .logSilentReport(n1, p, rho, c1)
        sr2 <- .logSilentReport(n2, p, rho, c2)
    }
    ll <- (if (is.na(x1)) sr1$silent else .logPmf(x1, n1, p, rho)) +
        (if (is.na(x2)) sr2$silent else .logPmf(x2, n2, p, rho))
    if (!truncated) return(ll)
    .givenKept(ll, .logKept(sr1$report, sr2$report, either))
}

## The frequency that maximises the pair's log-likelihood: the plug-in
## value at which the pair's p-value is computed
.pairMLE <- function(x1, n1, x2, n2, rho, c1, c2, either, limit) {
    top <- max(x1 / n1, x2 / n2, na.rm = TRUE)
    if (!is.finite(top) || top <= 0) return(.clampP(0))
    truncated <- c1 > 0L || c2 > 0L || is.na(x1) || is.na(x2)
    f <- function(eta) .pairLogLik(stats::plogis(eta), x1, n1, x2, n2, rho,
                                   c1, c2, either)
    if (!truncated) {
        ## nothing below a limit: the maximum lies between the two
        ## observed frequencies
        lo <- min(x1 / n1, x2 / n2)
        if (lo == top) return(.clampP(top))
        rng <- stats::qlogis(.clampP(c(max(lo, 0.5 / max(n1, n2)), top)))
        return(stats::plogis(stats::optimize(f, rng, maximum = TRUE,
                                             tol = 1e-4)$maximum))
    }
    ## With a limit the maximum can lie well below the observed
    ## frequencies, which were selected for exceeding it. Below a
    ## thousandth of the limit the law of a reported count no longer
    ## changes, so the search stops there. Two passes over a logit grid,
    ## the second inside the best cell of the first, then the vertex of the
    ## parabola through the best point and its neighbours.
    floor_p <- if (!is.na(limit) && limit > 0) limit * 1e-3 else 1e-7
    grid <- seq(stats::qlogis(floor_p), stats::qlogis(.clampP(top)),
                length.out = 25L)
    for (pass in seq_len(2L)) {
        val <- f(grid)
        k <- which.max(val)
        if (pass == 1L)
            grid <- seq(grid[max(1L, k - 1L)],
                        grid[min(length(grid), k + 1L)], length.out = 25L)
    }
    eta <- grid[k]
    if (k > 1L && k < length(grid)) {
        v <- val[c(k - 1L, k, k + 1L)]
        curv <- v[1L] - 2 * v[2L] + v[3L]
        if (is.finite(curv) && curv < 0)
            eta <- eta + 0.5 * (v[1L] - v[3L]) / curv * (grid[2L] - grid[1L])
    }
    stats::plogis(eta)
}

## The statistic of a pair: the smallest difference in frequency that the
## observation allows. Two reported counts give their difference; a silent
## replicate lies somewhere below the limit, so the difference is at least
## the reported frequency less the limit.
.pairStatistic <- function(x1, n1, x2, n2, limit) {
    if (!is.na(x1) && !is.na(x2)) return(abs(x1 / n1 - x2 / n2))
    if (is.na(x1) && is.na(x2)) return(NA_real_)
    max(if (is.na(x2)) x1 / n1 - limit else x2 / n2 - limit, 0)
}

## P(statistic >= observed | pair kept) at frequency p: the p-value of the
## hypothesis that both replicates sample one frequency
.pairPValue <- function(x1, n1, x2, n2, p, rho, limit, either) {
    t_obs <- .pairStatistic(x1, n1, x2, n2, limit)
    if (is.na(t_obs)) return(NA_real_)
    if (t_obs <= .concEps) return(1)
    tt <- t_obs - .concEps
    c1 <- .detectCount(n1, limit)
    c2 <- .detectCount(n2, limit)

    ## each replicate's count given that it reports
    w1 <- .massWindow(n1, p, rho, c1, n1)
    s1 <- w1[1L]:w1[2L]
    l1 <- .logPmf(s1, n1, p, rho)
    logd1 <- .logSumExp(l1)
    q1 <- exp(l1 - logd1)
    f1 <- s1 / n1
    w2 <- .massWindow(n2, p, rho, c2, n2)
    s2 <- w2[1L]:w2[2L]
    l2 <- .logPmf(s2, n2, p, rho)
    logd2 <- .logSumExp(l2)
    q2 <- exp(l2 - logd2)
    f2 <- s2 / n2

    ## both report, at least t_obs apart; a tail that rounding leaves a
    ## hair below 0 is 0
    cum2 <- c(0, cumsum(q2))
    below <- cum2[findInterval(f1 - tt, f2) + 1L]
    above <- pmax(1 - cum2[findInterval(f1 + tt, f2, left.open = TRUE) + 1L],
                  0)
    both <- sum(q1 * (below + above))
    if (!either || (c1 <= 0L && c2 <= 0L)) return(min(1, both))

    ## one reports at least t_obs above the limit while the other is silent
    only1 <- sum(q1[f1 - limit >= tt])
    only2 <- sum(q2[f2 - limit >= tt])
    silent1 <- exp(.logSilentReport(n1, p, rho, c1)$silent)
    silent2 <- exp(.logSilentReport(n2, p, rho, c2)$silent)
    m <- max(logd1, logd2)
    u1 <- exp(logd1 - m)
    u2 <- exp(logd2 - m)
    d2 <- exp(logd2)
    num <- u1 * d2 * both + u1 * silent2 * only1 + u2 * silent1 * only2
    den <- u1 + u2 - u1 * d2
    min(1, num / den)
}

## p-value of one pair with the frequency estimated from the pair itself
.pairTest <- function(x1, n1, x2, n2, rho, limit, either) {
    c1 <- .detectCount(n1, limit)
    c2 <- .detectCount(n2, limit)
    p <- .pairMLE(x1, n1, x2, n2, rho, c1, c2, either, limit)
    .pairPValue(x1, n1, x2, n2, p, rho, limit, either)
}

## The reported frequencies of the pairs, smoothed on the logit scale. It
## serves twice: as the prior against which a pair's unknown frequency is
## integrated out, and as the law of a replicate's frequency when the
## replicate is unrelated to its partner. Returns its log density, the
## range it covers and the share of replicates that are silent.
.frequencyPrior <- function(pairs) {
    f <- c(pairs$x1 / pairs$n1, pairs$x2 / pairs$n2)
    n <- c(pairs$n1, pairs$n2)
    ok <- !is.na(f)
    eta <- stats::qlogis(pmin(pmax(f[ok], 0.5 / n[ok]), 1 - 0.5 / n[ok]))
    bw <- stats::bw.nrd0(eta)
    rng <- range(eta) + c(-4, 4) * bw
    d <- stats::density(eta, bw = bw, from = rng[1L], to = rng[2L],
                        n = 512L)
    logd <- log(pmax(d$y, .Machine$double.xmin))
    list(range = rng, silent = mean(!ok),
         logdens = function(e) stats::approx(d$x, logd, e, rule = 2)$y)
}

## log probability of every pair's counts if its two replicates are
## unrelated: each reported frequency is then a draw from the smoothed
## frequencies of all replicates, and a replicate is silent with the share
## of silent replicates
.pairsUnrelated <- function(pairs, prior) {
    s <- prior$silent
    one <- function(x, n) {
        f <- pmin(pmax(x / n, 0.5 / n), 1 - 0.5 / n)
        out <- log1p(-s) + prior$logdens(stats::qlogis(f)) - log(f) -
            log1p(-f) - log(n)
        out[is.na(x)] <- log(s)
        out
    }
    one(pairs$x1, pairs$n1) + one(pairs$x2, pairs$n2) - log1p(-s^2)
}

## Simpson's rule for exp(v) on an odd number of points a step h apart,
## returned as a log
.logSimpson <- function(v, h) {
    m <- max(v)
    if (!is.finite(m)) return(-Inf)
    w <- c(1, rep(c(4, 2), length.out = length(v) - 2L), 1)
    m + log(sum(w * exp(v - m)) * h / 3)
}

## log likelihood of one pair at every overdispersion of 'rho', given that
## the pair was kept, with its frequency integrated out against 'prior'.
## The frequency is integrated out and not estimated: one frequency
## estimated from every two counts would bias the overdispersion towards
## half its value. The integrand is first located at six overdispersions,
## from the narrowest to the widest, by zooming in on a logit grid; each
## overdispersion is then integrated by Simpson's rule over the stretches
## of the pilots either side of it, the points doubled until the integral
## no longer changes.
.pairAgree <- function(x1, n1, x2, n2, limit, either, rho, prior) {
    c1 <- .detectCount(n1, limit)
    c2 <- .detectCount(n2, limit)
    ## log of the integrand at the logit frequencies eta, each paired with
    ## an overdispersion of r
    integrand <- function(eta, r)
        .pairLogLik(stats::plogis(eta), x1, n1, x2, n2, r, c1, c2, either) +
            prior$logdens(eta)

    pilot <- unique(round(seq(1, length(rho), length.out = 6L)))
    lo <- hi <- numeric(length(pilot))
    for (j in seq_along(pilot)) {
        e <- seq(prior$range[1L], prior$range[2L], length.out = 31L)
        for (pass in seq_len(8L)) {
            v <- integrand(e, rep(rho[pilot[j]], length(e)))
            keep <- which(v >= max(v) - 20)
            lo[j] <- e[max(1L, min(keep) - 1L)]
            hi[j] <- e[min(length(e), max(keep) + 1L)]
            if (length(keep) >= 5L) break
            e <- seq(lo[j], hi[j], length.out = 25L)
        }
    }
    below <- findInterval(seq_along(rho), pilot)
    above <- pmin(below + (pilot[below] < seq_along(rho)), length(pilot))
    a <- pmin(lo[below], lo[above])
    b <- pmax(hi[below], hi[above])

    out <- rep(-Inf, length(rho))
    todo <- seq_along(rho)
    k <- 65L
    while (length(todo)) {
        eta <- unlist(lapply(todo, function(i)
            seq(a[i], b[i], length.out = k)))
        v <- matrix(integrand(eta, rep(rho[todo], each = k)), nrow = k)
        h <- (b[todo] - a[todo]) / (k - 1L)
        half <- seq(1L, k, by = 2L)
        fine <- vapply(seq_along(todo), function(i)
            .logSimpson(v[, i], h[i]), numeric(1))
        coarse <- vapply(seq_along(todo), function(i)
            .logSimpson(v[half, i], 2 * h[i]), numeric(1))
        done <- !is.finite(fine) | abs(fine - coarse) < 1e-5 | k >= 1025L
        out[todo[done]] <- fine[done]
        todo <- todo[!done]
        k <- 2L * k - 1L
    }
    out
}

# ============================================================
# The replicate pairs of an object
# ============================================================

## One row per site and pair of replicates at which at least one of the
## two made a call. A call is a non-missing altFreq, as for the fixed
## rule. A replicate without a call is silent: its count is NA and, where
## the object records no depth for it, its depth is the median depth of
## the sample's own calls. 'limit' is the caller's reporting limit, 0 for
## none; 'requireBoth' is the rule's requireBothDetected.
.replicatePairs <- function(whe, limit, requireBoth) {
    cd <- colData(whe)
    if (!"replicate_group" %in% colnames(cd))
        stop("The replicate comparison needs a 'replicate_group' column ",
             "in colData naming the technical replicates of each sample.")
    an <- assayNames(whe)
    if (!"totalDepth" %in% an)
        stop("A comparison against a sampling model needs the read depth ",
             "of every call: the object has no 'totalDepth' assay.")
    freq <- assay(whe, "altFreq")
    depth <- assay(whe, "totalDepth")
    ## a count the object lacks is the frequency times the depth, rounded,
    ## as readWithinHostTable(format = "generic") derives it
    count <- round(freq * depth)
    if ("altCount" %in% an) {
        recorded <- assay(whe, "altCount")
        count[!is.na(recorded)] <- recorded[!is.na(recorded)]
    }
    group <- as.character(cd$replicate_group)
    own_depth <- vapply(seq_len(ncol(whe)), function(j) {
        d <- depth[!is.na(freq[, j]), j]
        if (!length(d) || all(is.na(d))) NA_real_
        else stats::median(d, na.rm = TRUE)
    }, numeric(1))

    out <- list()
    for (g in unique(group[!is.na(group)])) {
        idx <- which(!is.na(group) & group == g)
        if (length(idx) < 2L) next
        for (a in seq_len(length(idx) - 1L)) {
            for (b in (a + 1L):length(idx)) {
                i <- idx[a]
                j <- idx[b]
                call1 <- !is.na(freq[, i])
                call2 <- !is.na(freq[, j])
                rows <- which(call1 | call2)
                if (!length(rows)) next
                call1 <- call1[rows]
                call2 <- call2[rows]
                x1 <- count[rows, i]
                x2 <- count[rows, j]
                n1 <- depth[rows, i]
                n2 <- depth[rows, j]
                x1[!call1] <- NA
                x2[!call2] <- NA
                ## a silent replicate's depth: recorded at the site, else
                ## the sample's median, else the other replicate's
                imputed <- (!call1 & is.na(n1)) | (!call2 & is.na(n2))
                n1[!call1 & is.na(n1)] <- own_depth[i]
                n2[!call2 & is.na(n2)] <- own_depth[j]
                n1[!call1 & is.na(n1)] <- n2[!call1 & is.na(n1)]
                n2[!call2 & is.na(n2)] <- n1[!call2 & is.na(n2)]
                out[[length(out) + 1L]] <- data.frame(
                    site = rows, group = g, col1 = i, col2 = j,
                    x1 = x1, n1 = round(n1), x2 = x2, n2 = round(n2),
                    reported = ifelse(call1 & call2, "both",
                                      ifelse(call1, "first", "second")),
                    depth_imputed = imputed, stringsAsFactors = FALSE)
            }
        }
    }
    if (!length(out))
        return(data.frame(
            site = integer(), group = character(), col1 = integer(),
            col2 = integer(), x1 = numeric(), n1 = numeric(),
            x2 = numeric(), n2 = numeric(), reported = character(),
            depth_imputed = logical(), limit = numeric(),
            testable = logical(), stringsAsFactors = FALSE))
    pairs <- do.call(rbind, out)

    ## The limit binds a pair only when every frequency it reports is at
    ## or above it; a recorded frequency below the limit shows that the
    ## table was not cut there
    f1 <- pairs$x1 / pairs$n1
    f2 <- pairs$x2 / pairs$n2
    below <- (!is.na(f1) & f1 < limit - .concEps) |
        (!is.na(f2) & f2 < limit - .concEps)
    pairs$limit <- ifelse(below, 0, limit)

    counted <- function(x, n) !is.na(x) & !is.na(n) & n >= 1 & x >= 0 &
        x <= n
    both <- pairs$reported == "both"
    ok_both <- counted(pairs$x1, pairs$n1) & counted(pairs$x2, pairs$n2)
    ok_one <- !requireBoth & pairs$limit > 0 &
        ifelse(pairs$reported == "first",
               counted(pairs$x1, pairs$n1) & !is.na(pairs$n2) &
                   pairs$n2 >= 1,
               counted(pairs$x2, pairs$n2) & !is.na(pairs$n1) &
                   pairs$n1 >= 1)
    pairs$testable <- ifelse(both, ok_both, ok_one)
    pairs
}

## The overdispersion of every pair: one unnamed value for all, or the
## value named after the pair's replicate group
.rhoOfPairs <- function(rho, pairs) {
    if (is.null(names(rho))) return(rep(rho, nrow(pairs)))
    lacking <- setdiff(unique(pairs$group), names(rho))
    if (length(lacking))
        stop("'overdispersion' names no value for replicate group(s): ",
             paste(lacking, collapse = ", "), ".", call. = FALSE)
    unname(rho[pairs$group])
}

## p-value of every testable pair, then one p-value for every site of a
## replicate group and its Benjamini-Hochberg adjustment across those
## sites. A group of more than two replicates gives several pairs at a
## site; the site takes its smallest pairwise p-value times the number of
## pairs tested there.
.testPairs <- function(pairs, rho, requireBoth) {
    rho <- .rhoOfPairs(rho, pairs)
    p <- rep(NA_real_, nrow(pairs))
    for (r in which(pairs$testable)) {
        p[r] <- .pairTest(pairs$x1[r], pairs$n1[r], pairs$x2[r],
                          pairs$n2[r], rho[r], pairs$limit[r],
                          either = !requireBoth)
    }
    pairs$overdispersion <- rho
    pairs$p_value <- p
    unit <- paste(pairs$group, pairs$site, sep = "\r")
    tested <- !is.na(p)
    pairs$site_p <- rep(NA_real_, nrow(pairs))
    pairs$fdr <- rep(NA_real_, nrow(pairs))
    if (any(tested)) {
        smallest <- tapply(p[tested], unit[tested], min)
        n_pairs <- tapply(p[tested], unit[tested], length)
        by_unit <- stats::setNames(
            pmin(as.vector(smallest) * as.vector(n_pairs), 1),
            names(smallest))
        fdr <- stats::setNames(stats::p.adjust(by_unit, method = "BH"),
                               names(by_unit))
        pairs$site_p[tested] <- unname(by_unit[unit[tested]])
        pairs$fdr[tested] <- unname(fdr[unit[tested]])
    }
    pairs
}

# ============================================================
# Overdispersion estimated from the pairs
# ============================================================

## The overdispersions at which every pair's likelihood is tabulated
.rhoGrid <- function()
    c(0, exp(seq(log(1e-5), log(1 / 3), length.out = 29L)))

## The share of unrelated pairs tried by the robust estimate
.epsGrid <- function() seq(0, 0.5, by = 0.02)

## The log-likelihood of every testable pair at every overdispersion of
## the grid if its replicates agree (pairs x grid), its log-likelihood if
## they are unrelated, and its replicate group
.overdispersionProfile <- function(pairs, requireBoth) {
    rho <- .rhoGrid()
    q <- pairs[pairs$testable, , drop = FALSE]
    prior <- .frequencyPrior(q)
    agree <- vapply(seq_len(nrow(q)), function(r)
        .pairAgree(q$x1[r], q$n1[r], q$x2[r], q$n2[r], q$limit[r],
                   either = !requireBoth, rho, prior),
        numeric(length(rho)))
    list(agree = t(agree), unrelated = .pairsUnrelated(q, prior),
         group = q$group)
}

## The estimate from the tabulated likelihoods, with each replicate group
## weighted by 'weight' (all 1 for the estimate; resampling counts for its
## interval). The robust estimate lets a share eps of the pairs be
## unrelated and maximises over that share as well, so that discordant
## pairs do not pass for dispersion. The maximum over the grid is refined
## by the parabola through it and its neighbours on the log scale.
.fitOverdispersion <- function(loglik, weight) {
    rho <- .rhoGrid()
    ## loglik: groups x overdispersion x share
    total <- apply(loglik * weight, c(2L, 3L), sum)
    best <- which(total == max(total), arr.ind = TRUE)[1L, ]
    k <- best[[1L]]
    est <- rho[k]
    if (k > 2L && k < length(rho)) {
        v <- total[c(k - 1L, k, k + 1L), best[[2L]]]
        curv <- v[1L] - 2 * v[2L] + v[3L]
        if (is.finite(curv) && curv < 0) {
            step <- log(rho[k + 1L]) - log(rho[k])
            shift <- 0.5 * (v[1L] - v[3L]) / curv
            est <- exp(log(rho[k]) + max(-1, min(1, shift)) * step)
        }
    }
    c(overdispersion = est, share = best[[2L]])
}

## Overdispersion estimated from the testable pairs: the estimate, the
## share of unrelated pairs that the robust estimate set aside, and, with
## nBoot > 0, a percentile interval from resampling replicate groups
.estimateFromPairs <- function(pairs, requireBoth, robust, nBoot = 0L,
                               level = 0.95,
                               tab = .overdispersionProfile(pairs,
                                                            requireBoth)) {
    eps <- if (robust) .epsGrid() else 0
    agree <- tab$agree
    unrelated <- tab$unrelated
    ## log((1 - eps) L_agree + eps L_unrelated) for every pair
    m <- pmax(agree, unrelated)
    per_pair <- vapply(eps, function(e) {
        if (e == 0) return(agree)
        m + log((1 - e) * exp(agree - m) + e * exp(unrelated - m))
    }, agree)
    dim(per_pair) <- c(dim(agree), length(eps))
    ## a pair the model cannot produce at some overdispersion rules that
    ## overdispersion out without turning a resampling weight of 0 into NaN
    per_pair[per_pair == -Inf] <- -1e300
    groups <- unique(tab$group)
    loglik <- array(0, c(length(groups), dim(per_pair)[-1L]))
    for (g in seq_along(groups))
        loglik[g, , ] <- apply(per_pair[tab$group == groups[g], , ,
                                        drop = FALSE], c(2L, 3L), sum)
    fit <- .fitOverdispersion(loglik, rep(1, length(groups)))
    out <- list(overdispersion = fit[["overdispersion"]],
                unrelated_share = if (robust) eps[fit[["share"]]]
                                  else NA_real_,
                lower = NA_real_, upper = NA_real_,
                n_pairs = dim(agree)[1L], n_groups = length(groups))
    if (nBoot > 0L && length(groups) > 1L) {
        boot <- vapply(seq_len(nBoot), function(b) {
            w <- tabulate(sample.int(length(groups), replace = TRUE),
                          nbins = length(groups))
            .fitOverdispersion(loglik, w)[["overdispersion"]]
        }, numeric(1))
        ci <- stats::quantile(boot, c((1 - level) / 2, (1 + level) / 2),
                              names = FALSE)
        out$lower <- ci[1L]
        out$upper <- ci[2L]
    }
    out
}

## Fewer pairs than this do not carry an overdispersion worth using
.minPairsForOverdispersion <- 20L

## From this many pairs on the estimate takes minutes, and a rule left to
## make it prints a message
.manyPairsForOverdispersion <- 2000L

## The overdispersion a rule works with: the one it holds, or the robust
## estimate from the object's own pairs. Returns the value(s) and how the
## log should describe them. 'many' is the number of pairs from which the
## estimate is announced.
.resolveOverdispersion <- function(rho, pairs, requireBoth,
                                   many = .manyPairsForOverdispersion) {
    if (!is.null(names(rho)))
        return(list(value = rho, note = sprintf(
            "per replicate group, %s to %s", format(min(rho)),
            format(max(rho)))))
    if (!is.na(rho))
        return(list(value = rho, note = format(rho)))
    n <- sum(pairs$testable)
    if (n < .minPairsForOverdispersion)
        stop("Too few replicate pairs to estimate the overdispersion from ",
             "(", n, " that can be tested; at least ",
             .minPairsForOverdispersion, " are needed). Give ",
             "'overdispersion' a value, for instance one estimated on a ",
             "larger set of replicates with estimateOverdispersion().",
             call. = FALSE)
    if (n >= many)
        message("Estimating the overdispersion from ", n, " replicate ",
                "pairs, which takes minutes at this number. A value ",
                "estimated once, with estimateOverdispersion() on the ",
                "object or on some of its replicate groups, can be given ",
                "as 'overdispersion' instead.")
    est <- .estimateFromPairs(pairs, requireBoth, robust = TRUE)
    list(value = est$overdispersion, note = sprintf(
        "%s (estimated from %d pairs)", format(signif(est$overdispersion, 4)),
        est$n_pairs))
}

# ============================================================
# Flagging with a SamplingConcordanceRule
# ============================================================

## Applies a SamplingConcordanceRule to the object: tests every pair,
## adjusts across the sites of all replicate groups, and sets qcPass to
## FALSE, in every sample of the group, at each site whose adjusted
## p-value is at or below alpha, and, with requireBothDetected, at each
## site that one replicate of a pair did not call. Returns the updated
## qcPass, the number of cells newly flagged, the table of tests and the
## log entries.
.flagBySamplingModel <- function(whe, qc, rule) {
    limit <- slot(rule, "detectionLimit")
    if (is.na(limit)) limit <- 0
    both <- slot(rule, "requireBothDetected")
    alpha <- slot(rule, "alpha")
    pairs <- .replicatePairs(whe, limit, both)

    rho <- .resolveOverdispersion(slot(rule, "overdispersion"), pairs, both)
    tab <- .testPairs(pairs, rho$value, both)

    one_only <- tab$reported != "both"
    untested <- !tab$testable & !(both & one_only)
    if (any(untested)) {
        why <- if (any(untested & one_only))
            paste0(sum(untested & one_only), " called in one replicate ",
                   "only, which can be tested as below a detectionLimit ",
                   "when one is given")
        why <- c(why, if (any(untested & !one_only))
            paste0(sum(untested & !one_only), " without a usable count ",
                   "and depth in both replicates"))
        warning("The replicate rule left ", sum(untested), " comparison(s) ",
                "untested and unflagged: ", paste(why, collapse = "; "),
                ".", call. = FALSE)
    }

    fails <- (!is.na(tab$fdr) & tab$fdr <= alpha) | (both & one_only)
    group <- as.character(colData(whe)$replicate_group)
    n_flagged <- 0L
    if (any(fails)) {
        hit <- unique(tab[fails, c("group", "site")])
        for (g in unique(hit$group)) {
            rows <- hit$site[hit$group == g]
            for (k in which(!is.na(group) & group == g)) {
                newly <- rows[!is.na(qc[rows, k]) & qc[rows, k]]
                qc[newly, k] <- FALSE
                n_flagged <- n_flagged + length(newly)
            }
        }
    }
    list(qc = qc, n_flagged = n_flagged, table = tab,
         log = list(method = slot(rule, "method"), alpha = alpha,
                    overdispersion = rho$note,
                    detectionLimit = if (limit > 0) limit else "none",
                    requireBothDetected = both))
}

## Records the five log rows of a SamplingConcordanceRule: the count is
## written against 'method', and the other rows record the settings
.logSamplingRule <- function(whe, res, n_passed) {
    first <- TRUE
    for (nm in names(res$log)) {
        whe <- .addQcStep(whe, "replicate_discordance", nm, res$log[[nm]],
                          if (first) res$n_flagged else 0L, n_passed)
        first <- FALSE
    }
    whe
}

# ============================================================
# User-facing functions
# ============================================================

## Shared argument checks of the two functions below
.checkSamplingArgs <- function(whe, overdispersion, detectionLimit,
                               requireBothDetected) {
    if (!is(whe, "WithinHostExperiment"))
        stop("'whe' must be a WithinHostExperiment object.")
    if (!is.logical(requireBothDetected) ||
        length(requireBothDetected) != 1L || is.na(requireBothDetected))
        stop("'requireBothDetected' must be TRUE or FALSE.")
    ## a bare NA is logical, and means no limit as NA_real_ does
    if (is.logical(detectionLimit) && length(detectionLimit) == 1L &&
        is.na(detectionLimit))
        detectionLimit <- NA_real_
    if (!is.numeric(detectionLimit) || length(detectionLimit) != 1L ||
        (!is.na(detectionLimit) &&
         (detectionLimit < 0 || detectionLimit >= 1)))
        stop("'detectionLimit' must be a single frequency in [0, 1), or ",
             "NA for none.")
    if (!is.null(overdispersion)) {
        named <- !is.null(names(overdispersion))
        ok <- (is.numeric(overdispersion) ||
               (is.logical(overdispersion) && all(is.na(overdispersion)))) &&
            length(overdispersion) >= 1L &&
            (if (named) !anyNA(overdispersion) &&
                        !anyNA(names(overdispersion)) &&
                        all(nzchar(names(overdispersion))) &&
                        !anyDuplicated(names(overdispersion))
             else length(overdispersion) == 1L) &&
            all(is.na(overdispersion) |
                (overdispersion >= 0 & overdispersion <= 1 / 3))
        if (!ok)
            stop("'overdispersion' must be a single number in [0, 1/3], NA ",
                 "to estimate it, or a vector of such numbers named by ",
                 "replicate group.")
    }
    if (is.na(detectionLimit)) 0 else detectionLimit
}

#' Test the agreement of technical replicates against a sampling model
#'
#' For every site that a pair of technical replicates called, computes the
#' probability of a difference in frequency at least as large as the one
#' observed if both replicates sampled a single frequency, given their read
#' depths. The result is a table for inspection;
#' \code{\link{flagReplicateDiscordance}} and \code{\link{flagISNV}} use
#' the same test to flag sites.
#'
#' @param whe A \code{\linkS4class{WithinHostExperiment}} with a
#'   \code{replicate_group} column in \code{colData} and a
#'   \code{totalDepth} assay. An \code{altCount} assay is used where it
#'   holds a count; elsewhere the count is \code{altFreq} times
#'   \code{totalDepth}, rounded.
#' @param method Character. \code{"betabinom"} (default) allows the
#'   replicates more spread than their read depths explain;
#'   \code{"binomial"} does not, and is the same test with
#'   \code{overdispersion = 0}.
#' @param overdispersion Numeric. The overdispersion of the beta-binomial
#'   model, between 0 and 1/3: a single value, a vector named by replicate
#'   group, or \code{NA} (default) to estimate one value from the object's
#'   own pairs as \code{\link{estimateOverdispersion}} does.
#' @param detectionLimit Numeric scalar. The lowest frequency the variant
#'   caller reports, or \code{NA} (default) when there is none or it is
#'   unknown. See Details.
#' @param requireBothDetected Logical scalar. \code{TRUE} (default) tests
#'   the sites that both replicates called, given that both called them.
#'   \code{FALSE} also tests a site that only one replicate called, which
#'   needs a \code{detectionLimit}.
#'
#' @return A \code{DataFrame} with one row per site and pair of replicates
#'   at which at least one of the two made a call:
#'   \describe{
#'     \item{site}{Row of the site in \code{whe}.}
#'     \item{seqnames, pos}{Sequence name and position of the site.}
#'     \item{replicate_group}{The replicate group of the pair.}
#'     \item{sample1, sample2}{Column names of the two replicates.}
#'     \item{alt1, depth1, alt2, depth2}{Alternative allele counts and read
#'       depths. A count is \code{NA} for a replicate that did not call
#'       the site.}
#'     \item{reported}{\code{"both"}, \code{"first"} or \code{"second"}:
#'       which replicates called the site.}
#'     \item{depth_imputed}{\code{TRUE} when the depth of the replicate
#'       that did not call the site was not recorded and the median depth
#'       of that sample's calls stands in for it, or, for a sample with no
#'       call at all, the depth of the other replicate at the site.}
#'     \item{freq_diff}{The statistic: the difference in frequency, or,
#'       for a site one replicate did not call, the reported frequency
#'       less \code{detectionLimit}.}
#'     \item{overdispersion}{The overdispersion used for the pair.}
#'     \item{p_value}{The p-value of the pair; \code{NA} when it was not
#'       tested. It is held to an absolute accuracy of about 1e-15, so a
#'       value below about 1e-12, 0 included, says only that the p-value
#'       is below 1e-12.}
#'     \item{site_p}{The p-value of the site in its replicate group. With
#'       two replicates it is \code{p_value}; with more it is the smallest
#'       pairwise p-value times the number of pairs tested, at most 1.}
#'     \item{fdr}{\code{site_p} adjusted by the method of Benjamini and
#'       Hochberg across all sites and replicate groups tested.}
#'   }
#'   The overdispersion and how it was obtained are in
#'   \code{metadata()} of the result.
#'
#' @details
#' \strong{The model.} A replicate that reads \eqn{x} alternative alleles
#' in \eqn{n} reads at a site of frequency \eqn{p} is binomial when
#' \code{overdispersion} is 0. With overdispersion \eqn{\rho > 0} each
#' library carries a frequency of its own, drawn from a beta distribution
#' with mean \eqn{p} and variance \eqn{\rho p (1 - p)}, so that the count
#' is beta-binomial with variance \eqn{n p (1 - p) (1 + (n - 1) \rho)}.
#' However deep the sequencing, a frequency is then no better determined
#' than \eqn{1 / \rho} independent reads would determine it, which is what
#' a limited number of template molecules in a library does to it.
#' Comparing two libraries under a beta-binomial model is the approach of
#' deepSNV (Gerstung \emph{et al.} 2012), which tests a sample against
#' its control; it is applied here to two replicates of a call that a
#' variant caller has already made. deepSNV holds the first shape
#' parameter of its beta distribution at one value for all sites, so that
#' \eqn{\rho} rises with the frequency; here \eqn{\rho} is the same at
#' every frequency.
#'
#' \strong{The test.} The statistic is the absolute difference of the two
#' frequencies, the quantity a fixed tolerance thresholds. Its p-value is
#' the probability, under the model, of a difference at least as large,
#' computed by summing the two count distributions exactly, with the
#' common frequency set to its maximum-likelihood estimate from the pair.
#' The two count distributions are taken at each replicate's depth and
#' at the estimated frequency, so the same difference is less surprising
#' between shallow replicates than between deep ones, and less surprising
#' at 30\% than at 3\%, where sampling spreads a frequency less.
#'
#' \strong{Calls below the detection limit.} A caller that reports
#' frequencies of at least \code{detectionLimit} affects the pairs in two
#' ways, and both are modelled. First, the pairs in the object are a
#' selection: with \code{requireBothDetected = TRUE} every probability is
#' taken given that both replicates reached the limit, and with
#' \code{FALSE} given that at least one did. Second, a replicate that did
#' not call a site its partner called is not a frequency of 0: its count is
#' known only to lie below the limit. Such a pair is tested, with
#' \code{requireBothDetected = FALSE}, on the smallest difference the
#' observation allows, the reported frequency less the limit, and the
#' probability that a replicate stays below the limit enters the likelihood
#' from which the frequency is estimated. A frequency below
#' \code{detectionLimit}, taken as count over depth, shows that the table
#' was not cut there, and the limit is not applied to that pair. The limit
#' is the caller's lower limit on the alternative allele; an upper limit
#' that removed calls near fixation is not modelled.
#'
#' \strong{What the test does not say.} A small p-value says that the two
#' replicates differ by more than the model's sampling explains. It does
#' not say which replicate is right, and a large p-value is not evidence
#' that a call is genuine: an error made alike in both replicates agrees
#' with itself, and at low depth few differences are large enough to
#' stand out. Under \code{"binomial"} the model has no room for the spread
#' that library preparation adds. In the dilution series of Farjo
#' \emph{et al.} (2024), against which this package was checked, that
#' spread was many times the binomial one for variants known to be
#' genuine, and \code{"binomial"} flagged most of them; it is provided
#' for comparison.
#'
#' @references
#' Benjamini Y, Hochberg Y (1995). Controlling the false discovery rate: a
#' practical and powerful approach to multiple testing. \emph{J R Stat
#' Soc B} 57:289--300. \doi{10.1111/j.2517-6161.1995.tb02031.x}
#'
#' Farjo M \emph{et al.} (2024). Within-host evolutionary dynamics and
#' tissue compartmentalization during acute SARS-CoV-2 infection.
#' \emph{J Virol} 98:e01618-23. \doi{10.1128/jvi.01618-23}
#'
#' Gerstung M \emph{et al.} (2012). Reliable detection of subclonal
#' single-nucleotide variants in tumour cell populations. \emph{Nat
#' Commun} 3:811. \doi{10.1038/ncomms1814}
#'
#' @seealso \code{\link{estimateOverdispersion}},
#'   \code{\link{flagReplicateDiscordance}}, \code{\link{ConcordanceRule}}.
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
#' ## sixteen sites are too few to estimate the overdispersion from
#' calcReplicateConcordance(whe, overdispersion = 0.002)
calcReplicateConcordance <- function(whe,
                                     method = c("betabinom", "binomial"),
                                     overdispersion = NA_real_,
                                     detectionLimit = NA_real_,
                                     requireBothDetected = TRUE) {
    method <- match.arg(method)
    limit <- .checkSamplingArgs(whe, overdispersion, detectionLimit,
                                requireBothDetected)
    if (method == "binomial")
        overdispersion <- .binomialOverdispersion(overdispersion,
                                                  !missing(overdispersion))
    pairs <- .replicatePairs(whe, limit, requireBothDetected)
    rho <- .resolveOverdispersion(overdispersion, pairs,
                                  requireBothDetected)
    tab <- .testPairs(pairs, rho$value, requireBothDetected)

    rr <- rowRanges(whe)
    ids <- colnames(whe)
    if (is.null(ids)) ids <- as.character(colData(whe)$sample_id)
    f1 <- tab$x1 / tab$n1
    f2 <- tab$x2 / tab$n2
    out <- DataFrame(
        site = tab$site,
        seqnames = as.character(GenomeInfoDb::seqnames(rr))[tab$site],
        pos = BiocGenerics::start(rr)[tab$site],
        replicate_group = tab$group,
        sample1 = ids[tab$col1],
        sample2 = ids[tab$col2],
        alt1 = tab$x1, depth1 = tab$n1,
        alt2 = tab$x2, depth2 = tab$n2,
        reported = tab$reported,
        depth_imputed = tab$depth_imputed,
        freq_diff = as.numeric(
            ifelse(tab$reported == "both", abs(f1 - f2),
                   ifelse(tab$limit > 0,
                          pmax(ifelse(is.na(f2), f1, f2) - tab$limit, 0),
                          NA_real_))),
        overdispersion = tab$overdispersion,
        p_value = tab$p_value,
        site_p = tab$site_p,
        fdr = tab$fdr)
    S4Vectors::metadata(out) <- list(
        method = method, overdispersion = rho$note,
        detectionLimit = if (limit > 0) limit else NA_real_,
        requireBothDetected = requireBothDetected)
    out
}

#' Estimate the overdispersion of technical replicates
#'
#' Estimates the overdispersion of the beta-binomial model that
#' \code{\link{calcReplicateConcordance}} tests replicates against, from
#' the replicate pairs of the object, with an interval from resampling
#' replicate groups.
#'
#' @param whe A \code{\linkS4class{WithinHostExperiment}} as for
#'   \code{\link{calcReplicateConcordance}}.
#' @param method Character. \code{"robust"} (default) allows a share of
#'   the pairs to be unrelated, so that discordant calls are not counted
#'   as dispersion; \code{"likelihood"} takes every pair as two samples of
#'   one frequency, and suits replicates of variants known to be genuine,
#'   such as a spike-in.
#' @param detectionLimit,requireBothDetected As for
#'   \code{\link{calcReplicateConcordance}}: the caller's reporting limit,
#'   and whether only the sites called by both replicates are used.
#' @param nBoot Integer scalar. Number of resamples of the replicate
#'   groups for the interval (default: 200); 0 for none.
#' @param level Numeric scalar. Coverage of the interval (default: 0.95).
#'
#' @return A \code{DataFrame} with one row and the columns
#'   \code{overdispersion}, the estimate; \code{lower} and \code{upper},
#'   the percentile interval, \code{NA} without resampling or with a
#'   single replicate group; \code{unrelated_share}, the share of pairs
#'   the robust estimate set aside as unrelated, \code{NA} for
#'   \code{"likelihood"}; \code{n_pairs} and \code{n_groups}, the pairs
#'   and replicate groups used; and \code{method}.
#'
#' @details
#' Two replicates of one site cannot say how dispersed replicates are, so
#' the estimate is one value shared by all pairs. For each pair the
#' frequency of the site is unknown. It is not estimated, since one
#' frequency estimated from every two counts would bias the overdispersion
#' towards half its value; it is integrated out of the pair's likelihood
#' against the distribution of the frequencies that the object's
#' replicates report, smoothed on the logit scale. The likelihood is that
#' of the pair as the object holds it: given that it was kept, and with a
#' replicate that made no call entered as a count below the detection
#' limit (see \code{\link{calcReplicateConcordance}}). The estimate
#' maximises the product over pairs, over a grid of overdispersions from 0
#' to 1/3.
#'
#' With \code{"robust"} each pair is, with some probability, a pair of
#' unrelated frequencies instead, two draws from that same distribution,
#' and the probability is estimated along with the overdispersion. Without
#' it, a few calls whose replicates disagree outright would be explained
#' as dispersion, and the test would then find nothing discordant; with
#' it, what is left to the overdispersion is the spread of the pairs that
#' do agree.
#'
#' Sites of one sample share its library, so the interval resamples
#' replicate groups, not sites. It is a percentile interval and needs
#' several groups to mean anything; with one group none is given. In
#' simulation it was too narrow: the nominal 95\% interval held the true
#' value in about nine data sets in ten, and in fewer where the estimate
#' was biased, so it is best read as a lower bound on the uncertainty.
#' The resampling uses R's random number generator, so set a seed for a
#' reproducible interval.
#'
#' The estimate is much the slowest step of the replicate check, because
#' the likelihood of every pair is integrated over its unknown frequency
#' at each overdispersion tried: of the order of a minute for a thousand
#' pairs on one core, where testing them takes seconds (simulated call
#' sets at depths near 3,000, timed by \code{inst/scripts/measure_scaling.R}
#' in the package's repository, which also records the machine it ran on).
#' Resampling adds little, the likelihoods being computed once. For a study
#' with many thousands of pairs, estimate the overdispersion from the pairs
#' of some of its replicate groups and give that value to the rule; a rule
#' left to estimate from 2,000 pairs or more prints a message.
#'
#' One value for all samples is a simplification: in the dilution series
#' of Farjo \emph{et al.} (2024) the overdispersion of spiked-in variants
#' rose with the cycle threshold of the sample. An overdispersion for each
#' replicate group, from a covariate such as viral load, can be passed to
#' \code{\link{calcReplicateConcordance}} and \code{\link{ConcordanceRule}}
#' as a named vector.
#'
#' @references
#' Farjo M \emph{et al.} (2024). Within-host evolutionary dynamics and
#' tissue compartmentalization during acute SARS-CoV-2 infection.
#' \emph{J Virol} 98:e01618-23. \doi{10.1128/jvi.01618-23}
#'
#' @seealso \code{\link{calcReplicateConcordance}},
#'   \code{\link{ConcordanceRule}}.
#'
#' @export
#' @examples
#' ## Forty sites in two replicates of one sample, simulated with an
#' ## overdispersion of 0.004
#' set.seed(1)
#' n_sites <- 40
#' p <- runif(n_sites, 0.05, 0.4)
#' depth <- matrix(2000L, n_sites, 2)
#' lib <- matrix(rbeta(2 * n_sites, p * 249, (1 - p) * 249), n_sites, 2)
#' alt <- matrix(rbinom(2 * n_sites, 2000L, lib), n_sites, 2)
#' whe <- WithinHostExperiment(
#'     assays = list(altFreq = alt / depth, altCount = alt,
#'                   totalDepth = depth),
#'     rowRanges = GenomicRanges::GRanges("seg",
#'         IRanges::IRanges(seq_len(n_sites), width = 1)),
#'     colData = S4Vectors::DataFrame(
#'         sample_id = c("rep1", "rep2"),
#'         replicate_group = c("s1", "s1")))
#' estimateOverdispersion(whe, method = "likelihood", nBoot = 0)
estimateOverdispersion <- function(whe, method = c("robust", "likelihood"),
                                   detectionLimit = NA_real_,
                                   requireBothDetected = TRUE,
                                   nBoot = 200L, level = 0.95) {
    method <- match.arg(method)
    limit <- .checkSamplingArgs(whe, NULL, detectionLimit,
                                requireBothDetected)
    if (!is.numeric(nBoot) || length(nBoot) != 1L || is.na(nBoot) ||
        nBoot < 0 || nBoot != round(nBoot))
        stop("'nBoot' must be a single non-negative whole number.")
    if (!is.numeric(level) || length(level) != 1L || is.na(level) ||
        level <= 0 || level >= 1)
        stop("'level' must be a single number between 0 and 1.")
    pairs <- .replicatePairs(whe, limit, requireBothDetected)
    n <- sum(pairs$testable)
    if (n < .minPairsForOverdispersion)
        stop("Too few replicate pairs to estimate the overdispersion from ",
             "(", n, " that can be tested; at least ",
             .minPairsForOverdispersion, " are needed).")
    est <- .estimateFromPairs(pairs, requireBothDetected,
                              robust = method == "robust",
                              nBoot = as.integer(nBoot), level = level)
    DataFrame(overdispersion = est$overdispersion, lower = est$lower,
              upper = est$upper, unrelated_share = est$unrelated_share,
              n_pairs = est$n_pairs, n_groups = est$n_groups,
              method = method)
}
