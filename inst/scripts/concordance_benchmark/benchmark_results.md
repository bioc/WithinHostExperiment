# Replicate concordance against a sampling model: benchmark results

`inst/scripts/write_benchmark_notes.R` writes this file from the tables
in `benchmark_values/` beside it, which five scripts record:
`benchmark_concordance.R` (simulation), `analyse_replicate_data.R`
(measured data), `measure_scaling.R` (cost), and `check_against_rmutil.R`
and `check_against_deepsnv.R` (reference implementations). No number
below is typed by hand. Section 11 says how to repeat the runs.

Three criteria are compared throughout. All three judge one statistic,
the absolute difference between the frequencies of a call in two
technical replicates:

- a **fixed tolerance** of two or of five percentage points, which is an
  empirical rule (five points is the package's default, two points the
  threshold of README Figure 1);
- a **binomial test** at the two read depths, the simplest sampling
  model;
- a **beta-binomial test**, the next simplest: each library carries a
  frequency of its own, with variance ρ p (1 − p) around the sample's
  frequency p, and ρ is the **overdispersion**.

The two tests are `calcReplicateConcordance()` as a user calls it, and
`estimateOverdispersion()` supplies ρ wherever it is estimated. A test
that prints p-values is judged first on whether they mean what they say,
so calibration comes before any comparison of power.

## Summary

What the results support:

1. **The beta-binomial test holds its level.** Given the overdispersion
   the replicates were drawn with, it rejected at most 5.3% of
   concordant pairs at a nominal 5% in any cell of a grid of depth and
   frequency (section 1); with the overdispersion estimated from each
   data set it rejected 3.8% to 5.4%, and 2.3% to 6.4% when
   15% of the pairs in the data were discordant (section 2). It is
   conservative at a depth of 100 and near the detection limit.
2. **The binomial test does not hold its level once libraries add spread
   of their own.** At an overdispersion of 0.003 it rejected
   1% to 7% of concordant pairs at depth 100 and
   71% to 73% at depth 10,000. Of the dilution markers,
   which are genuine, it flagged 82%.
3. **A fixed tolerance has no level to hold.** Two points flagged
   2% to 75% of concordant simulated pairs, depending on depth
   and frequency, and five points 0% to 49%. Of the genuine
   dilution markers two points flagged 41%, five points
   8%, and the beta-binomial test 4.1% at
   p ≤ 0.05 and none after adjustment across sites.
4. **The overdispersion can be estimated from replicate pairs, provided
   discordant pairs are set aside.** With 15% of pairs discordant the
   robust estimate was 0.82 to 1.20 times the truth; the plain
   likelihood estimate was 2.2 to 24 times too large.
5. **Given the same overdispersion, the two-sample test of deepSNV
   reaches nearly the same decisions.** Without the detection limit, at
   0.05 the two decided alike on
   171 of 171 dilution markers and
   158 of 159 calls of Bendall *et al.* deepSNV's
   own model, in which the overdispersion rises with the frequency, fits
   the markers less well, and with it deepSNV flagged
   30 of those genuine markers where this test flagged
   7 (section 9).

What they do not support, and the limits found:

6. **The interval of the estimate is too narrow.** The nominal 95%
   interval covered the truth in 76% to 96% of data sets
   (section 3).
7. **One overdispersion for all samples is a poor model where template
   number varies.** In the dilution series the overdispersion of the
   markers rose 6.1-fold between Ct 23.6 and Ct 28. In
   simulation, with the samples' own overdispersions spread a
   hundredfold, the test with one estimated value rejected
   22.8% to 26.0% of the concordant pairs of the most dispersed third
   of samples and 0.1% to 0.2% of the least (section 4).
8. **Within a narrow band of frequency the test ranks calls no better
   than the raw difference does**, and between 5% and 10% slightly
   worse. Its gain in discrimination comes from setting calls of
   different frequency and depth on one scale (section 5).
9. **The test cannot tell a genuine call that one replicate missed from
   an artefact.** Read as a count below the detection limit, a silent
   replicate rarely contradicts its partner, so nearly all such calls
   pass; in the dilution series 7% of them were
   reproducible. The intersection rule therefore stays the default
   (sections 6 and 7).
10. **How many of the 53 calls of Bendall *et al.* that differ
    by more than two points are sampling noise cannot be read from the
    159 calls alone.** The answer runs from
    13 to 49 of 53 with
    the overdispersion assumed (section 8).
11. **The check planned on transmission pairs is uninformative.** Too
    few variants are shared for any replicate rule to be told from
    another (section 8).

## 1. Calibration with the overdispersion known

Do concordant replicates get flagged at the stated rate? In each cell of
a grid of read depth (100 to 10,000) and frequency (1% to 50%),
20,000 pairs of replicates that share one frequency were drawn,
with and without overdispersion, under three ways in which a call set
comes about: no detection limit; a limit of 2% that both
replicates must reach; and the same limit when one replicate reaching it
is enough, the other then being known only to lie below it. The test was
given the overdispersion the pairs were drawn with. A rate of 5%
estimated from 20,000 pairs has a standard error of 0.15
points.

**Beta-binomial test on replicates with an overdispersion of 0.003.**
Each cell gives the percentage of concordant pairs rejected at nominal
levels of 1%, 5% and 10%, in that order.

No detection limit:

| Depth | 1% | 2% | 5% | 10% | 20% | 50% |
|---|---:|---:|---:|---:|---:|---:|
| 100 | 0.0 / 0.4 / 1.2 | 0.1 / 1.3 / 3.1 | 0.4 / 3.7 / 7.3 | 0.6 / 3.9 / 8.2 | 0.8 / 4.2 / 8.8 | 0.8 / 4.0 / 9.4 |
| 300 | 0.1 / 1.6 / 5.3 | 0.4 / 3.0 / 8.0 | 0.7 / 4.0 / 8.3 | 0.8 / 4.5 / 9.2 | 0.8 / 4.5 / 8.9 | 0.9 / 4.3 / 8.7 |
| 1,000 | 0.5 / 3.7 / 8.2 | 0.5 / 3.9 / 8.7 | 0.8 / 4.3 / 9.1 | 1.0 / 4.8 / 9.5 | 0.9 / 4.8 / 9.5 | 0.9 / 4.7 / 9.7 |
| 3,000 | 0.7 / 3.9 / 8.7 | 0.6 / 4.1 / 9.2 | 1.0 / 4.8 / 9.7 | 1.1 / 5.0 / 10.0 | 1.0 / 5.0 / 10.1 | 1.0 / 5.3 / 10.3 |
| 10,000 | 0.6 / 3.9 / 8.7 | 0.6 / 4.3 / 9.4 | 1.0 / 4.9 / 9.8 | 0.8 / 4.7 / 9.7 | 1.0 / 5.0 / 9.9 | 1.0 / 4.9 / 9.8 |

Limit of 2%, both replicates report:

| Depth | 1% | 2% | 5% | 10% | 20% | 50% |
|---|---:|---:|---:|---:|---:|---:|
| 100 | 0.0 / 0.0 / 0.2 | 0.0 / 0.1 / 0.7 | 0.1 / 1.5 / 5.7 | 0.5 / 3.9 / 8.7 | 0.8 / 4.0 / 8.6 | 0.7 / 3.8 / 9.1 |
| 300 | 0.0 / 0.1 / 0.5 | 0.0 / 0.4 / 2.0 | 0.5 / 3.6 / 8.3 | 0.9 / 4.5 / 8.9 | 0.9 / 4.6 / 9.4 | 1.0 / 4.8 / 9.2 |
| 1,000 | 0.0 / 0.1 / 1.0 | 0.0 / 0.8 / 3.6 | 0.8 / 4.8 / 9.8 | 0.8 / 4.7 / 9.7 | 1.0 / 4.6 / 9.6 | 1.0 / 4.9 / 9.7 |
| 3,000 | 0.0 / 0.1 / 1.3 | 0.0 / 0.8 / 4.2 | 0.7 / 4.7 / 9.9 | 0.9 / 5.0 / 10.0 | 0.9 / 4.8 / 9.9 | 1.1 / 4.9 / 10.0 |
| 10,000 | 0.0 / 0.2 / 1.4 | 0.0 / 1.0 / 4.5 | 0.9 / 4.9 / 10.0 | 1.0 / 4.7 / 9.8 | 1.0 / 4.9 / 10.0 | 1.1 / 5.0 / 9.8 |

Limit of 2%, at least one replicate reports:

| Depth | 1% | 2% | 5% | 10% | 20% | 50% |
|---|---:|---:|---:|---:|---:|---:|
| 100 | 0.0 / 0.0 / 0.3 | 0.0 / 0.2 / 1.7 | 0.1 / 2.4 / 7.5 | 0.6 / 4.0 / 8.0 | 0.7 / 4.0 / 8.5 | 0.8 / 4.0 / 9.4 |
| 300 | 0.0 / 0.1 / 0.6 | 0.0 / 0.6 / 2.5 | 0.7 / 4.0 / 9.0 | 0.8 / 4.3 / 8.6 | 0.8 / 4.6 / 9.2 | 1.0 / 4.6 / 9.0 |
| 1,000 | 0.0 / 0.1 / 0.9 | 0.1 / 1.2 / 4.1 | 0.8 / 4.6 / 9.5 | 0.9 / 4.7 / 9.3 | 1.0 / 4.8 / 9.7 | 0.9 / 4.7 / 9.5 |
| 3,000 | 0.0 / 0.1 / 1.2 | 0.1 / 1.3 / 4.7 | 0.8 / 4.7 / 9.7 | 0.9 / 5.0 / 9.6 | 1.0 / 5.0 / 9.8 | 1.0 / 5.1 / 10.0 |
| 10,000 | 0.0 / 0.2 / 1.2 | 0.1 / 1.4 / 4.9 | 0.9 / 4.8 / 9.9 | 0.9 / 4.8 / 10.1 | 1.0 / 5.0 / 9.9 | 1.0 / 5.1 / 10.3 |

Over the three designs the largest rejection rate at a nominal 5% was
5.3% (1.7 standard errors above 5%, the largest
of 90 cells), at 1% 1.1% and at 10%
10.3%. At frequencies of 5% or more and depths of 300 or more
the rate at 5% was 4.0% to 5.3% without a limit,
3.6% to 5.0% when both replicates must report and
4.0% to 5.1% when one is enough. Elsewhere the test is
conservative: at a depth of 100 few outcomes are possible, and at
frequencies at or below the limit the pairs that are kept were selected
for being alike, which the conditioning allows for at the cost of
power. In the tail, on which a false discovery rate depends, the share
of p-values at or below 0.001 was 0.0005 to 0.00058 over the three designs,
and at or below 0.0001 it was 0.000043 to 0.000066.

**Binomial replicates.** With no overdispersion the two tests are one
test, and it rejected 0.0% to 1.1% at 1%, 0.0% to 5.2% at 5% and
0.0% to 10.3% at 10% over the same grid and designs.

**Unequal depths.** With depths of 300 and 3,000 the
beta-binomial test rejected 4.6% to 5.0% of overdispersed pairs at
5%, and the binomial test 4.9% to 5.2% of binomial ones.

**The binomial test on the overdispersed replicates**, percentage
rejected at a nominal 5%, no detection limit:

| Depth | 1% | 2% | 5% | 10% | 20% | 50% |
|---|---:|---:|---:|---:|---:|---:|
| 100 | 1.2 | 3.1 | 6.4 | 6.7 | 7.2 | 7.2 |
| 300 | 8.5 | 11.9 | 12.9 | 14.0 | 14.0 | 14.1 |
| 1,000 | 28.4 | 30.2 | 31.4 | 31.6 | 31.9 | 31.8 |
| 3,000 | 51.1 | 52.4 | 52.7 | 53.8 | 53.4 | 53.2 |
| 10,000 | 71.5 | 72.2 | 72.3 | 72.1 | 72.5 | 72.7 |

It rejects 1% to 7% of concordant pairs at depth 100,
28% to 32% at 1,000 and 71% to 73% at 10,000. The
deeper the sequencing, the more of the spread between libraries the
binomial model takes for disagreement.

**The fixed tolerances on the same replicates**, percentage of
concordant pairs flagged, no detection limit. Two points:

| Depth | 1% | 2% | 5% | 10% | 20% | 50% |
|---|---:|---:|---:|---:|---:|---:|
| 100 | 13.4 | 25.3 | 46.0 | 60.2 | 69.7 | 75.4 |
| 300 | 5.4 | 16.4 | 36.7 | 52.0 | 62.9 | 70.2 |
| 1,000 | 2.8 | 9.9 | 28.7 | 44.0 | 56.6 | 64.5 |
| 3,000 | 2.2 | 7.8 | 25.0 | 41.2 | 53.7 | 61.9 |
| 10,000 | 1.8 | 7.0 | 23.8 | 39.1 | 52.2 | 61.4 |

Five points:

| Depth | 1% | 2% | 5% | 10% | 20% | 50% |
|---|---:|---:|---:|---:|---:|---:|
| 100 | 0.4 | 2.0 | 11.5 | 25.6 | 39.2 | 49.5 |
| 300 | 0.0 | 0.3 | 3.8 | 12.6 | 24.6 | 35.9 |
| 1,000 | 0.0 | 0.0 | 1.1 | 6.1 | 15.8 | 26.0 |
| 3,000 | 0.0 | 0.0 | 0.6 | 4.5 | 12.6 | 22.3 |
| 10,000 | 0.0 | 0.0 | 0.5 | 3.3 | 11.1 | 20.3 |

A tolerance of two points flags 61% to 75% of concordant pairs at
a frequency of 50% and 2% to 13% at 1%; five points flags
20% to 49% at 50%. The tolerance is strictest exactly where a
frequency is least well determined. Two points is too strict even for
binomial replicates at low depth (0% to 72% flagged over the
grid), and becomes harmless for them only at depths of 3,000 or more
(0.0% to 12.0%).

5 of the 180 cells of the whole grid could not be
filled, because almost no pair there reaches the limit:
binomial replicates at a frequency of 1%, both replicates to reach the limit (depths 1,000, 3,000 and 10,000); binomial replicates at a frequency of 1%, one replicate to reach the limit (depths 3,000 and 10,000). They are left out of the ranges above, and none of
them is among the cells tabulated.

![Calibration over depth and frequency](figures/sim_calibration.png)

*Figure 1. Concordant pairs flagged by each criterion, by read depth and
frequency. Replicates drawn with an overdispersion of 0.003. **a**, no
detection limit; **b**, a limit of 2% that both replicates must reach.
20,000 pairs per cell.*

![Distribution of p-values](figures/sim_pvalues.png)

*Figure 2. Share of concordant pairs with a p-value at or below each
nominal level, pooled over the grid, on logarithmic axes. A calibrated
test lies on the dashed diagonal, a conservative one below it.*

## 2. Calibration with the overdispersion estimated

The default rule estimates the overdispersion from the object it is
applied to, so the test was also run that way. For each scenario
200 data sets were drawn, each of about 150 pairs in
60 samples, with depths spread log-normally around 1,500 (200 to
10,000) and frequencies log-uniformly from 1% to 50%. The robust
estimate was computed from each data set and the test run with it, as
`ConcordanceRule(method = "betabinom")` does.

Without discordant pairs:

| Pairs kept | Overdispersion | Estimate / truth, median | 10% to 90% | Interval covers | Rejected at 1% | at 5% | at 10% |
|---|---:|---:|---:|---:|---:|---:|---:|
| No limit | 0.001 | 0.93 | 0.72 to 1.22 | 92.0% | 0.96% | 5.1% | 10.4% |
| No limit | 0.003 | 0.93 | 0.76 to 1.12 | 88.0% | 1.02% | 5.1% | 10.5% |
| No limit | 0.01 | 0.90 | 0.75 to 1.07 | 76.5% | 1.04% | 5.4% | 10.9% |
| Limit, both report | 0.001 | 0.99 | 0.74 to 1.30 | 91.0% | 0.92% | 4.7% | 9.8% |
| Limit, both report | 0.003 | 1.01 | 0.83 to 1.22 | 93.0% | 0.84% | 4.5% | 9.8% |
| Limit, both report | 0.01 | 0.98 | 0.86 to 1.21 | 92.5% | 0.77% | 4.3% | 9.2% |
| Limit, at least one reports | 0.001 | 0.98 | 0.73 to 1.27 | 89.5% | 0.82% | 4.6% | 9.8% |
| Limit, at least one reports | 0.003 | 0.99 | 0.82 to 1.19 | 92.0% | 0.72% | 4.2% | 9.3% |
| Limit, at least one reports | 0.01 | 1.02 | 0.84 to 1.20 | 91.5% | 0.60% | 3.8% | 8.7% |

The test with the estimated overdispersion rejected 3.8% to 5.4%
of concordant pairs at 5%, 0.60% to 1.04% at 1% and
8.7% to 10.9% at 10%. Over every scenario with one overdispersion
for all samples, with and without discordant pairs, the rate at 5% was
2.3% to 6.4%; the largest came where the estimate was lowest
(overdispersion 0.01, no limit, 15% of pairs unrelated; median estimate 0.82
times the truth).

**By depth and frequency.** The percentage of concordant pairs rejected
at a nominal 5%, overdispersion 0.003 estimated from each data set, in
bands of the pair's depth (harmonic mean of the two replicates) and
frequency. A cell with fewer than 500 pairs is shown as
"--"; the others hold 540 to 3,217 pairs, so a rate of 5% has a
standard error of up to 0.9 points.

No detection limit:

| Depth | 1% to 2% | 2% to 5% | 5% to 10% | 10% to 20% | 20% to 50% |
|---|---:|---:|---:|---:|---:|
| 2,200 to 10,000 | 4.0 | 5.9 | 4.8 | 4.7 | 5.4 |
| 1,500 to 2,200 | 4.1 | 4.5 | 5.8 | 5.1 | 6.1 |
| 1,000 to 1,500 | 3.7 | 4.8 | 4.3 | 5.8 | 5.2 |
| 200 to 1,000 | 5.2 | 5.0 | 5.9 | 5.6 | 5.4 |

Limit of 2%, both replicates report:

| Depth | 1% to 2% | 2% to 5% | 5% to 10% | 10% to 20% | 20% to 50% |
|---|---:|---:|---:|---:|---:|
| 2,200 to 10,000 | -- | 3.9 | 4.9 | 5.3 | 4.2 |
| 1,500 to 2,200 | -- | 3.2 | 4.4 | 4.2 | 5.6 |
| 1,000 to 1,500 | -- | 3.6 | 4.2 | 5.1 | 4.2 |
| 200 to 1,000 | -- | 3.7 | 4.8 | 4.9 | 5.7 |

Limit of 2%, at least one replicate reports:

| Depth | 1% to 2% | 2% to 5% | 5% to 10% | 10% to 20% | 20% to 50% |
|---|---:|---:|---:|---:|---:|
| 2,200 to 10,000 | -- | 3.4 | 5.6 | 5.6 | 5.1 |
| 1,500 to 2,200 | 1.7 | 3.9 | 5.2 | 4.6 | 4.9 |
| 1,000 to 1,500 | 1.1 | 3.5 | 3.2 | 4.8 | 5.3 |
| 200 to 1,000 | 1.3 | 3.1 | 4.2 | 5.1 | 4.5 |

Over the 55 cells shown the rate was 1.1% to 6.1%. The
data sets were not built to span depth, and most of their pairs lie
between 1,000 and 2,200 reads; the grid of section 1 is the one that
varies depth.

![Calibration with the overdispersion estimated](figures/sim_calibration_estimated.png)

*Figure 3. Concordant pairs rejected at a nominal 5% when the
overdispersion (0.003) is estimated from the data set itself, by depth
and frequency of the pair. Top, no discordant pairs; bottom, 15% of the
pairs unrelated. Cells with fewer than 200 pairs are left grey.*

**The three criteria on the same concordant pairs.** What each flags of
the concordant pairs of these data sets, whose depths and frequencies
are mixed as a study's would be:

| Pairs kept | Overdispersion | Fixed, 2 points | Fixed, 5 points | Binomial, 5% level | Beta-binomial, 5% level |
|---|---:|---:|---:|---:|---:|
| No limit | 0 | 10.0% | 0.4% | 5.1% | 4.6% |
| No limit | 0.001 | 21.5% | 2.0% | 20.9% | 5.1% |
| No limit | 0.003 | 35.1% | 7.2% | 38.8% | 5.1% |
| No limit | 0.01 | 53.6% | 21.4% | 59.9% | 5.4% |
| Limit, both report | 0 | 12.3% | 0.4% | 5.3% | 4.5% |
| Limit, both report | 0.001 | 26.9% | 2.4% | 19.9% | 4.7% |
| Limit, both report | 0.003 | 42.9% | 9.8% | 37.5% | 4.5% |
| Limit, both report | 0.01 | 62.6% | 28.3% | 58.8% | 4.3% |
| Limit, at least one reports | 0 | 11.6% | 0.3% | 5.0% | 4.3% |
| Limit, at least one reports | 0.001 | 24.5% | 2.3% | 20.0% | 4.6% |
| Limit, at least one reports | 0.003 | 37.5% | 8.4% | 36.7% | 4.2% |
| Limit, at least one reports | 0.01 | 51.3% | 23.0% | 57.6% | 3.8% |

With no overdispersion at all a two-point tolerance already flags
10% to 12% of concordant pairs. At an overdispersion of 0.003
it flags 35% to 43%, a five-point tolerance
7.2% to 9.8% and the binomial test 37% to 39%.

## 3. The estimate of the overdispersion

**Bias.** Without discordant pairs the median of the robust estimate was
0.90 to 0.93 times the truth with no detection limit,
0.98 to 1.01 when both replicates must report and
0.98 to 1.02 when one is enough (table above). The estimate
is somewhat low without a limit, most at the largest overdispersion.
For binomial replicates, whose overdispersion is 0, nine estimates in
ten were at most 0.0001.

**Discordant pairs.** In further scenarios 15% of the
pairs were discordant: either two unrelated frequencies, or one
replicate at 2.5 times the frequency of the other. The plain likelihood
estimate reads such pairs as dispersion; the robust estimate sets a
share of pairs aside.

| Discordant pairs | Pairs kept | Overdispersion | Robust / truth | Interval covers | Share set aside | Likelihood / truth | Concordant rejected at 5% |
|---|---|---:|---:|---:|---:|---:|---:|
| Unrelated | No limit | 0.001 | 0.91 | 90.0% | 16% | 19.2 | 5.3% |
| Unrelated | No limit | 0.003 | 0.92 | 89.0% | 16% | 6.5 | 5.5% |
| Unrelated | No limit | 0.01 | 0.82 | 79.0% | 19% | 2.7 | 6.4% |
| Unrelated | Limit, both report | 0.001 | 1.02 | 92.0% | 13% | 19.6 | 4.6% |
| Unrelated | Limit, both report | 0.003 | 1.00 | 95.5% | 13% | 7.3 | 4.5% |
| Unrelated | Limit, both report | 0.01 | 1.04 | 92.0% | 13% | 2.8 | 4.5% |
| Unrelated | Limit, at least one reports | 0.001 | 0.96 | 92.5% | 16% | 24.2 | 4.4% |
| Unrelated | Limit, at least one reports | 0.003 | 0.98 | 93.5% | 16% | 8.9 | 4.2% |
| Unrelated | Limit, at least one reports | 0.01 | 1.05 | 95.0% | 16% | 3.5 | 3.8% |
| 2.5-fold apart | No limit | 0.001 | 1.01 | 95.5% | 16% | 14.1 | 4.7% |
| 2.5-fold apart | No limit | 0.003 | 0.99 | 90.5% | 14% | 5.5 | 4.5% |
| 2.5-fold apart | No limit | 0.01 | 0.89 | 90.0% | 14% | 2.2 | 5.1% |
| 2.5-fold apart | Limit, both report | 0.001 | 0.94 | 91.0% | 16% | 24.4 | 4.7% |
| 2.5-fold apart | Limit, both report | 0.003 | 0.97 | 92.0% | 17% | 9.2 | 4.3% |
| 2.5-fold apart | Limit, both report | 0.01 | 1.06 | 90.5% | 15% | 3.6 | 3.7% |
| 2.5-fold apart | Limit, at least one reports | 0.001 | 1.11 | 93.5% | 16% | 18.2 | 4.1% |
| 2.5-fold apart | Limit, at least one reports | 0.003 | 1.16 | 90.5% | 14% | 6.8 | 3.3% |
| 2.5-fold apart | Limit, at least one reports | 0.01 | 1.20 | 80.0% | 10% | 2.9 | 2.3% |

The robust estimate was 0.82 to 1.20 times the truth and set aside
10% to 19% of the pairs, where 15% were
discordant. The likelihood estimate was 2.2 to 24 times too
large, and its interval covered the truth in 0.0% to 4.5% of
data sets. A test given the inflated value finds nothing discordant,
which is why the robust estimate is the default. The robust estimate was
furthest off in two scenarios: 0.82 times the truth (unrelated pairs, no limit, overdispersion 0.01) and 1.20 times (shifted pairs, limit, at least one reports, overdispersion 0.01).

**Coverage.** The interval is a percentile interval from resampling
samples (200 resamples here). Its nominal 95% covered the truth in
76% to 93% of data sets without discordant pairs
(76% to 92% with no limit, 90% to 93% with one)
and in 79% to 96% with them. It is too narrow, most where the
estimate is biased, and should be read as a lower bound on the
uncertainty. No correction was attempted.

**Time.** Estimating by both methods with 200 resamples took a median of
4 seconds per data set of about 150 pairs
without a detection limit and 17 seconds with one, on
one core.

![The overdispersion estimated from the data](figures/sim_estimate.png)

*Figure 4. **a**, the estimate over the truth: median, with the range
from the 10th to the 90th percentile of data sets; filled, robust; open,
likelihood. **b**, share of data sets whose 95% interval (robust) holds
the truth, with 95% Wilson intervals. **c**, concordant pairs rejected at
a nominal 5% by the test given the robust estimate, with 95% Wilson
intervals.*

**Decisions.** With discordant pairs in the data a rule can be scored on
its flags. Each cell gives the share of a rule's flags that fell on
concordant pairs, then the share of the discordant pairs it flagged; the
two tests decide at a false discovery rate of 5%.

| Discordant pairs | Pairs kept | Overdispersion | Beta-binomial | Binomial | Fixed, 2 points | Fixed, 5 points |
|---|---|---:|---:|---:|---:|---:|
| Unrelated | No limit | 0.001 | 5% / 72% | 42% / 82% | 59% / 82% | 13% / 66% |
| Unrelated | No limit | 0.003 | 5% / 61% | 68% / 83% | 72% / 83% | 40% / 65% |
| Unrelated | No limit | 0.01 | 8% / 46% | 79% / 86% | 79% / 83% | 65% / 67% |
| Unrelated | Limit, both report | 0.001 | 4% / 69% | 44% / 81% | 67% / 84% | 20% / 68% |
| Unrelated | Limit, both report | 0.003 | 4% / 58% | 69% / 83% | 77% / 84% | 48% / 69% |
| Unrelated | Limit, both report | 0.01 | 5% / 38% | 81% / 85% | 83% / 86% | 73% / 70% |
| Unrelated | Limit, at least one reports | 0.001 | 4% / 73% | 38% / 83% | 68% / 60% | 19% / 50% |
| Unrelated | Limit, at least one reports | 0.003 | 3% / 62% | 63% / 84% | 77% / 58% | 47% / 48% |
| Unrelated | Limit, at least one reports | 0.01 | 3% / 42% | 76% / 85% | 82% / 57% | 72% / 46% |
| 2.5-fold apart | No limit | 0.001 | 4% / 71% | 40% / 88% | 61% / 80% | 17% / 57% |
| 2.5-fold apart | No limit | 0.003 | 4% / 52% | 66% / 88% | 71% / 79% | 42% / 56% |
| 2.5-fold apart | No limit | 0.01 | 9% / 31% | 79% / 85% | 80% / 77% | 68% / 57% |
| 2.5-fold apart | Limit, both report | 0.001 | 4% / 89% | 39% / 97% | 64% / 96% | 17% / 80% |
| 2.5-fold apart | Limit, both report | 0.003 | 4% / 72% | 65% / 94% | 74% / 93% | 41% / 79% |
| 2.5-fold apart | Limit, both report | 0.01 | 4% / 41% | 79% / 90% | 81% / 90% | 69% / 78% |
| 2.5-fold apart | Limit, at least one reports | 0.001 | 4% / 73% | 39% / 86% | 64% / 75% | 17% / 64% |
| 2.5-fold apart | Limit, at least one reports | 0.003 | 3% / 54% | 64% / 86% | 74% / 72% | 43% / 61% |
| 2.5-fold apart | Limit, at least one reports | 0.01 | 2% / 27% | 78% / 86% | 81% / 68% | 69% / 58% |

Of the beta-binomial test's flags 2.1% to 8.8% fell on concordant
pairs, of the binomial test's 38% to 81%, of the two-point
tolerance's 59% to 83% and of the five-point tolerance's
13% to 73%. The price is in the second number: the
beta-binomial test flagged 27% to 89% of the discordant pairs,
the binomial test 81% to 97% and the two tolerances
57% to 96% and 46% to 80%. The simpler
criteria catch more discordant pairs because they flag more of
everything.

## 4. The overdispersion misjudged, or different between samples

**Misjudged.** Concordant pairs, and pairs whose second replicate has
1.6 times the frequency of the first, were tested with an overdispersion
that was a multiple of the true 0.003 (10,000 pairs per cell).
Percentage of concordant pairs rejected at a nominal 5%:

| Used / true | depth 1,000, 5% | depth 10,000, 5% | depth 1,000, 20% | depth 10,000, 20% |
|---|---:|---:|---:|---:|
| 0 (binomial) | 31.6% | 72.5% | 31.1% | 71.3% |
| 1/4 | 18.9% | 30.0% | 18.2% | 30.4% |
| 1/2 | 11.6% | 15.7% | 11.4% | 15.2% |
| 1 | 4.6% | 4.8% | 4.4% | 5.1% |
| 2 | 0.9% | 0.5% | 0.7% | 0.6% |
| 4 | 0.0% | 0.0% | 0.0% | 0.0% |

Percentage of the pairs 1.6-fold apart rejected:

| Used / true | depth 1,000, 5% | depth 10,000, 5% | depth 1,000, 20% | depth 10,000, 20% |
|---|---:|---:|---:|---:|
| 0 (binomial) | 65.5% | 91.5% | 98.1% | 100.0% |
| 1/4 | 52.9% | 71.4% | 96.0% | 99.5% |
| 1/2 | 42.4% | 56.6% | 93.5% | 98.2% |
| 1 | 26.9% | 34.6% | 86.4% | 94.0% |
| 2 | 10.5% | 11.2% | 68.0% | 77.6% |
| 4 | 1.2% | 0.9% | 30.7% | 34.6% |

An overdispersion half the true one rejects 11.4% to 15.7% of concordant
pairs and a quarter 18.2% to 30.4%; twice the true one rejects
0.5% to 0.9% and gives up power (11% to 78% of the shifted pairs
against 27% to 94%). The error is not symmetric in its cost: too
small a value flags genuine calls, too large a value misses discordant
ones.

![Sensitivity to the overdispersion](figures/sim_sensitivity.png)

*Figure 5. **a**, concordant pairs and **b**, pairs 1.6-fold apart
rejected at a nominal 5%, against the overdispersion the test was given
as a multiple of the true one.*

**Different between samples.** Two scenarios gave every sample an
overdispersion of its own, log-uniform over a 100-fold
range centred on 0.003, as differences in template number would. The
one estimated value then stood at 1.21 times the
centre without a limit and 1.36 with one, and the test
rejected 10.1% and 8.7% of concordant
pairs at 5%. The excess sits where the model is most wrong: by third of
the samples' own overdispersion, the rate was 0.1% to 0.2% in the
lowest third, 3.7% to 4.6% in the middle and 22.8% to 26.0% in
the highest. A common value over-flags the samples with fewest
templates and under-flags the rest. A value for each replicate group,
which the functions accept, is the remedy where a covariate such as
viral load is at hand; none is estimated per sample here, because a
sample rarely has enough pairs of its own.

## 5. Discrimination between genuine variants and artefacts

1,559,572 pairs were simulated at depths from 100 to 10,000, with an
overdispersion of 0.003 and a detection limit of 2%:
genuine variants at one frequency in both libraries
(945,992 kept), artefacts present in one library and at the
sequencing error rate in the other, and artefacts at unrelated
frequencies in the two libraries (613,580 artefacts kept). A
pair was kept when at least one replicate reached the limit, so
14% of the genuine variants, 97% of the
one-library artefacts and 39% of the unrelated ones were
reported by one replicate only. Each criterion ranks the pairs, and the
ranking is scored by the artefacts flagged when a given share of genuine
variants is.

| Ranking | Area under the curve | Artefacts flagged at 1% | at 5% | at 10% |
|---|---:|---:|---:|---:|
| Fixed difference, a silent replicate fails | 0.816 | 5% | 23% | 45% |
| Fixed difference, a silent replicate read as 0 | 0.804 | 25% | 42% | 52% |
| Fixed difference, a silent replicate not compared | 0.310 | 6% | 12% | 15% |
| Binomial test | 0.788 | 24% | 43% | 54% |
| Beta-binomial test | 0.833 | 44% | 56% | 64% |
| Beta-binomial, a third of the overdispersion | 0.818 | 40% | 53% | 61% |
| Beta-binomial, three times the overdispersion | 0.847 | 46% | 60% | 67% |
| Beta-binomial, a silent replicate fails | 0.839 | 5% | 24% | 47% |

Ranked by the beta-binomial p-value, 56% of artefacts
are flagged when 5% of genuine variants are, against
42% for the raw difference with a silent replicate
read as 0, 43% for the binomial p-value and
23% when a silent replicate fails outright. Failing
every call that one replicate did not report flags
14% of genuine variants before any difference is looked
at, which is why the two rankings that do so start low and catch up
only beyond that point; not comparing such calls at all is worst
(area 0.310).

The picture changes within a band of frequency, where depth is the only
thing left for a model to add. Artefacts flagged when 5% of genuine
variants are, by the higher of the pair's two frequencies:

| Higher of the two frequencies | Fixed, silent fails | Fixed, silent as 0 | Binomial | Beta-binomial | Beta-binomial, silent fails |
|---|---:|---:|---:|---:|---:|
| 2-5% | 8% | 21% | 14% | 21% | 8% |
| 5-10% | 70% | 69% | 38% | 65% | 71% |
| 10-25% | 83% | 83% | 70% | 86% | 86% |
| 25% and above | 96% | 96% | 88% | 97% | 97% |

Between 2% and 5% the beta-binomial ranking (21%) is
level with the raw difference (21%); between 5% and
10% it is behind it (65% against
69%); above 10% it is a little ahead
(86% against 83%, and
97% against 96% above 25%). The
overall gain is the gain of putting calls of different frequency on one
scale, which a single tolerance cannot do. By depth the beta-binomial
ranking leads throughout:

| Depth (harmonic mean) | Fixed, silent fails | Fixed, silent as 0 | Binomial | Beta-binomial | Beta-binomial, silent fails |
|---|---:|---:|---:|---:|---:|
| 100-300 | 19% | 34% | 46% | 48% | 20% |
| 300-1,000 | 23% | 43% | 52% | 56% | 23% |
| 1,000-3,000 | 26% | 49% | 57% | 61% | 27% |
| 3,000-10,000 | 27% | 51% | 59% | 63% | 29% |

By kind of artefact, and by the error rate of the clean library:

| Artefact | Fixed, silent fails | Fixed, silent as 0 | Binomial | Beta-binomial | Beta-binomial, silent fails |
|---|---:|---:|---:|---:|---:|
| In one library only | 34% | 46% | 45% | 60% | 34% |
| At unrelated frequencies | 14% | 39% | 41% | 53% | 15% |

| Error rate of the clean library | Fixed, silent fails | Fixed, silent as 0 | Binomial | Beta-binomial | Beta-binomial, silent fails |
|---|---:|---:|---:|---:|---:|
| 0.001 | 23% | 42% | 43% | 57% | 24% |
| 0.003 | 23% | 42% | 43% | 56% | 24% |
| 0.01 | 22% | 42% | 43% | 56% | 23% |

An artefact confined to one library is nearly always reported by one
replicate only, so the intersection catches it and a difference does
not need to: rankings in which a silent replicate fails reach
34% and 34% there only
because failing 14% of the genuine variants costs more
than the 5% allowed. The error rate of the clean library hardly
matters (area of the beta-binomial ranking 0.828 to 0.837).

**The rules as they would be set.** What each rule flags at its usual
setting:

| Rule | Genuine variants flagged | One-library artefacts flagged | Unrelated artefacts flagged | Share of the flags on genuine variants |
|---|---:|---:|---:|---:|
| Tolerance of 2 points, a silent replicate fails | 55.2% | 99.0% | 83.7% | 48% |
| Tolerance of 5 points, a silent replicate fails (the default) | 25.9% | 98.3% | 67.5% | 33% |
| Tolerance of 5 points, a silent replicate not compared | 11.6% | 1.3% | 28.4% | 52% |
| Binomial test, FDR 5%, a silent replicate below the limit | 19.8% | 67.6% | 63.6% | 32% |
| Beta-binomial test, FDR 5%, a silent replicate below the limit | 0.6% | 44.7% | 38.0% | 2% |
| Beta-binomial test, FDR 5%, a silent replicate fails | 14.5% | 97.9% | 56.2% | 23% |

The package's default with the model, the beta-binomial test at a false
discovery rate of 5% with the intersection kept, flags
14.5% of genuine variants, 97.9% of
one-library artefacts and 56.2% of unrelated ones. The
five-point tolerance with the intersection flags
25.9%, 98.3% and
67.5%: more genuine variants lost, the same one-library
artefacts caught, and more of the unrelated ones caught. The two-point
tolerance flags 55.2% of genuine variants. Without the
intersection the test flags 0.6% of genuine variants and
44.7% of one-library artefacts, which is the trade the next
section is about.

![Discrimination](figures/sim_roc.png)

*Figure 6. **a**, artefacts flagged against genuine variants flagged as
each ranking's threshold moves. **b**, **c**, artefacts flagged when 5%
of genuine variants are, by frequency and by depth.*

## 6. Calls reported by one replicate

A caller with a reporting limit leaves a call it made in one replicate
and not in the other. The second replicate was not measured at 0; it was
measured below the limit. Genuine variants were simulated at one
frequency in both libraries with a limit of 2% and an
overdispersion of 0.003 (20,000 kept pairs per cell).

| Depth | Frequency | Reported by one replicate | Intersection rule | As 0, tolerance 2 points | As 0, tolerance 5 points | As 0, beta-binomial | Below the limit | Below the limit, depth unrecorded |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| about 1,000 | 1.0% | 96% | 100% | 100% | 0% | 100% | 0.2% | 0.2% |
| about 1,000 | 1.5% | 87% | 100% | 100% | 0% | 100% | 0.6% | 0.6% |
| about 1,000 | 2.0% | 71% | 100% | 100% | 1% | 100% | 1.6% | 1.7% |
| about 1,000 | 3.0% | 31% | 100% | 100% | 6% | 100% | 8.4% | 8.9% |
| about 1,000 | 5.0% | 1% | 100% | 100% | 45% | 100% | 46.0% | 51.0% |
| about 3,000 | 1.0% | 97% | 100% | 100% | 0% | 100% | 0.2% | 0.2% |
| about 3,000 | 1.5% | 88% | 100% | 100% | 0% | 100% | 0.7% | 0.7% |
| about 3,000 | 2.0% | 71% | 100% | 100% | 1% | 100% | 1.7% | 1.7% |
| about 3,000 | 3.0% | 26% | 100% | 100% | 4% | 100% | 10.1% | 10.3% |
| about 3,000 | 5.0% | 0% | 100% | 100% | 45% | 100% | 65.7% | 68.7% |

At a true frequency equal to the limit 71% of genuine
variants are reported by one replicate only, and 26% to 31% at one
and a half times the limit. What a rule does with them:

- the intersection rule fails all of them;
- read as a count of 0, the silent replicate fails 100% at a
  two-point tolerance and 100% under the model, since a
  count of 0 in thousands of reads contradicts any reported frequency;
- read as a count below the limit, it fails 0.2% to 1.7% at
  frequencies up to the limit, whether the silent replicate's depth is
  on record or has to be taken from the sample's other calls.

The same reading matters for the estimate of the overdispersion.
200 data sets per overdispersion, in which
10% to 18% of pairs had a silent replicate; median estimate
over the truth:

| Reading of the silent replicate | Overdispersion 0.001 | Overdispersion 0.003 | Overdispersion 0.01 |
|---|---:|---:|---:|
| A count below the limit | 1.04 | 1.01 | 1.02 |
| Dropped, the selection modelled | 1.06 | 1.02 | 0.99 |
| Dropped, the selection ignored | 0.92 | 0.90 | 0.85 |
| Read as a count of 0 | 5.07 | 3.10 | 2.35 |

Reading the silent replicate as a count below the limit, or dropping
such pairs and modelling the selection that this implies, leaves the
estimate unbiased (1.01 to 1.04 and 0.99 to 1.06
times the truth). Dropping them and ignoring the selection biases it
down (0.85 to 0.92), because the pairs kept were selected
for being alike. Reading them as 0 inflates it
2.35 to 5.07 times.

So the censored reading is the statistically correct one, and it is
what the functions do when `requireBothDetected = FALSE` and a
`detectionLimit` is given. Whether it is the right rule is a different
question, which simulation of genuine variants cannot answer and the
next section does.

![Calls reported by one replicate](figures/sim_silent.png)

*Figure 7. **a**, share of genuine variants reported by one replicate
only, against their frequency; the dashed line is the detection limit.
**b**, share of those flagged under each reading of the silent
replicate; solid, depth about 1,000; dashed, about 3,000. **c**, the
overdispersion estimated under each reading, over the truth.*

## 7. Measured data with known truth: dilution controls

Farjo *et al.* (2024) spiked one SARS-CoV-2 sample, of the Alpha
lineage, into another at nominal proportions of 50%, 10%, 5%, 2% and 1%
and at three template levels (Ct 23.6, 26 and 28), and sequenced each of
the fifteen mixtures twice. Sixteen substitutions mark the spiked-in
sample. They are genuine, and in a mixture they share one frequency in
both replicates, so every flag on them is a false one. The iVar tables
hold every call at or above 1% in each replicate separately
(3,088 rows, 1,724 substitution sites, median depth
7,973), and so include calls that one replicate made alone. Of
194 marker comparisons, both replicates reported
171 and one replicate 23.

**Markers reported by both replicates.**

| Criterion | All mixtures, with 95% interval | Ct 23.6 | Ct 26 | Ct 28 |
|---|---:|---:|---:|---:|
| Fixed tolerance, 2 points | 70 of 171 (41%), 34% to 48% | 10 of 48 (21%) | 33 of 71 (46%) | 27 of 52 (52%) |
| Fixed tolerance, 5 points | 14 of 171 (8%), 5% to 13% | 0 of 48 (0%) | 5 of 71 (7%) | 9 of 52 (17%) |
| Binomial test, p at most 0.05 | 141 of 171 (82%), 76% to 87% | 35 of 48 (73%) | 61 of 71 (86%) | 45 of 52 (87%) |
| Binomial test, FDR 5% | 140 of 171 (82%), 75% to 87% | 34 of 48 (71%) | 61 of 71 (86%) | 45 of 52 (87%) |
| Beta-binomial test, p at most 0.05 | 7 of 171 (4%), 2% to 8% | 3 of 48 (6%) | 2 of 71 (3%) | 2 of 52 (4%) |
| Beta-binomial test, FDR 5% | 0 of 171 (0%), 0% to 2% | 0 of 48 (0%) | 0 of 71 (0%) | 0 of 52 (0%) |
| Beta-binomial, overdispersion fitted to the same markers | 6 of 171 (4%), 2% to 7% | 2 of 48 (4%) | 2 of 71 (3%) | 2 of 52 (4%) |

The beta-binomial test of a mixture used an overdispersion estimated
from the markers of the *other* mixtures of its template level, so that
no marker was judged by a value fitted to it; fitting to the same
markers changes little (6 flagged instead of 7).
At p ≤ 0.05 it flagged 4.1% (2.0% to 8.2%), which is what a
level of 5% asks for, and none at a false discovery rate of 5%. The
binomial test flagged 82%: the markers' median squared
standardised difference under binomial sampling was 24.2, where 1
is expected. The two-point tolerance flagged 41% and rose
with the cycle threshold (21%, 46%, 52% at Ct 23.6, 26 and 28); the
five-point tolerance flagged 8% (0%, 7%, 17%).

**The overdispersion and template number.**

| Mixtures | Marker pairs | Mixtures used | Overdispersion of the markers | 95% interval | From all calls of the level, robust |
|---|---:|---:|---:|---:|---:|
| Ct 23.6 | 53 | 4 | 0.0013 | 0.00056 to 0.0021 | 0.0011 |
| Ct 26 | 78 | 5 | 0.004 | 0.0032 to 0.0048 | 0.0031 |
| Ct 28 | 63 | 5 | 0.0079 | 0.005 to 0.016 | 0.0058 |
| All levels | 194 | 14 | 0.0043 | 0.0029 to 0.0066 | -- |

The overdispersion of the markers rose 6.1-fold from Ct 23.6
to Ct 28, about 1.5-fold for each cycle, as fewer template
molecules would have it. The last column is the robust estimate from
all the calls of a template level below 90%, markers and others alike,
which is what a user without known markers would obtain: it was
0.73 to 0.87 times the markers' value, of the right size and
somewhat low.

**Markers reported by one replicate.** The intersection rule fails all
23, although every one is genuine. Tested against the
limit, the binomial test flags 14 of them and the
beta-binomial test 1.

**Calls that are not markers.** Their truth is not known. As evidence
that no test of the mixture used, a call is taken as supported when at
least two of the eight libraries of the other four mixtures of its
template level report the same variant. Of 2,232 such calls below
90%, both replicates reported 303 and one replicate
1,929. The tests were run with the detection limit, a silent
replicate read as a count below it, the overdispersion of the template
level's markers, and decisions at a false discovery rate of 5%.

| Calls | Number | Reported in other mixtures | Share |
|---|---:|---:|---:|
| Both replicates, beta-binomial passes | 302 | 278 | 92% |
| Both replicates, beta-binomial flags | 1 | 0 | -- |
| One replicate, beta-binomial passes | 1,919 | 138 | 7% |
| One replicate, beta-binomial flags | 10 | 0 | -- |
| Both replicates, binomial passes | 113 | 99 | 88% |
| Both replicates, binomial flags | 190 | 179 | 94% |
| Both replicates, within 2 points | 226 | 202 | 89% |
| Both replicates, beyond 2 points | 77 | 76 | 99% |
| Both replicates, within 5 points | 278 | 254 | 91% |
| Both replicates, beyond 5 points | 25 | 24 | 96% |
| One replicate only | 1,929 | 138 | 7% |
| Both replicates | 303 | 278 | 92% |

Of the calls both replicates reported, 92% were
supported; of those one replicate reported, 7%
(difference 0.85 (0.79 to 0.89), the interval from resampling sites). That is
the case for the intersection rule, and no p-value replaces it: the
beta-binomial test passed 1,919 of the 1,929
one-replicate calls, of which 138 were supported.
Among the calls of both replicates, a tolerance does not separate
supported from unsupported calls: those beyond five points were
supported as often as those within (difference -0.05 (-0.13 to 0.05)). The
beta-binomial test flagged 1 of them, too few to say
anything, and the binomial test flagged 190, of which
179 were supported.

**Agreement is not accuracy.** Within a mixture all markers have one
true frequency, yet they differed more from one another within a
library (median coefficient of variation 0.32) than each
did between the two replicates (0.17), and a marker's
deviation from its mixture's median was correlated between the
replicates (0.67). Part of the error of a frequency is specific to
the site and shared by both libraries, and no comparison of replicates
can see it.

![Dilution controls](figures/real_dilution.png)

*Figure 8. **a**, frequencies of the markers in the two replicates;
dashed, two points either side of equality. **b**, markers flagged by
each criterion, with 95% Wilson intervals; dashed, 5%. **c**,
overdispersion of the markers by template level, with 95% intervals
from resampling mixtures.*

These are one dilution series from one laboratory, with three template
levels and 171 comparisons. They show the size of the effect for
one protocol; they do not make the overdispersion of another.

## 8. Measured data without known truth: Bendall *et al.* (2023)

The filtered call table of Bendall *et al.* holds 159 calls in
83 samples sequenced in duplicate. It is a selection twice
over: a call is in it only if both replicates reported it between 2%
and 98%. 34 calls above 50% were counted by their minority
allele, so that the lower limit applies to every call. 53 calls
differ by more than two points between the replicates and 21 by
more than five.

**The overdispersion cannot be fixed from these calls.** The robust
estimate is 0.00067 (0.00018 to 0.0025, a
14-fold interval), setting aside 24% of the
calls as unrelated; the likelihood estimate, which sets none aside, is
0.02 (0.0068 to 0.037), 30 times larger. The
two differ because 90% of the summed squared differences sit in
twelve calls from 7 samples: whether those calls are
discordant or the libraries are dispersed is the question, and the
data do not decide it. The median call is unremarkable even under
binomial sampling (median squared standardised difference 1.29).

**So the count of flags is reported as a function of the
overdispersion**, with values measured elsewhere marked on it.

| Overdispersion taken from | Value | Flagged at FDR 5% | Of the 53 beyond 2 points, not flagged | Of the 21 beyond 5 points, flagged | Of the 106 within 2 points, flagged |
|---|---:|---:|---:|---:|---:|
| None: the binomial test | 0 | 41 | 13 | 21 | 1 |
| Robust estimate, lower end of its interval | 0.00018 | 35 | 18 | 21 | 0 |
| Robust estimate from the 159 calls | 0.00067 | 28 | 25 | 20 | 0 |
| Robust estimate, upper end of its interval | 0.0025 | 17 | 36 | 17 | 0 |
| Dilution markers, Ct 23.6 | 0.0013 | 25 | 28 | 20 | 0 |
| Dilution markers, Ct 26 | 0.004 | 13 | 40 | 13 | 0 |
| Dilution markers, Ct 28 | 0.0079 | 8 | 45 | 8 | 0 |
| Likelihood estimate from the 159 calls | 0.02 | 4 | 49 | 4 | 0 |

Under the binomial test 13 of the 53 calls
beyond two points are compatible with sampling; with the robust
estimate 25; across its interval
18 to 36; with the
overdispersions measured in the dilution series 28
to 45. No value flags a call within two points.
Of the 21 calls beyond five points the robust estimate still
flags 20. What can be said is that a two-point
tolerance removes calls that sampling explains: at least
13 of the 53, and 25 at the
robust estimate. A single number would claim more than the data hold.

**Cycle threshold, which no quality-control step used.** If spread
between replicates is a matter of template number, it should rise with
the cycle threshold. Of the samples with calls 56 have a
numeric N gene Ct (96 calls; Ct 13.51 to 30.25). The
Spearman correlation between a sample's Ct and the mean squared
standardised difference of its calls is 0.50
(0.28 to 0.68, from resampling samples; permutation p
< 0.001, the samples' Ct values being exchangeable under no
association). By third of Ct, 2 of 34, 11 of 33 and
15 of 29 calls lie beyond two points. This agrees in direction
with the dilution series and is independent of any rule compared here.
It does not license carrying the dilution values across: they are
another laboratory's protocol, and only 20 of these
samples lie inside its range of Ct. As an illustration only, giving
each sample the overdispersion that the dilution line assigns to its Ct
(held at the ends of the measured range) flags 3 of
96 calls and passes 25 of the
28 beyond two points among them.

**Transmission pairs, which no quality-control step used.** If a rule
removes noise and keeps signal, variants shared within household
transmission pairs should stand out more clearly after it than before.
The metadata list 132 pairs, which are
87 pairs of two people once direction is set aside
(106 individuals in 8 clades,
55 of them with at least one call;
86 pairs have both members in one clade). The
statistic is the number of variants shared within pairs among the
calls a rule lets pass. Its null distribution comes from 10,000
relabellings in which each individual takes the place of another of the
same clade: under the hypothesis that sharing does not depend on who
infected whom, individuals of one clade are exchangeable, and
shuffling across clades would count lineage-defining differences as
signal.

| Replicate rule | Calls passing | Shared within true pairs | Shared within shuffled pairs, mean | Permutation p-value |
|---|---:|---:|---:|---:|
| No replicate rule | 159 | 4 | 2.50 | 0.25 |
| Fixed 2 points | 106 | 2 | 1.50 | 0.50 |
| Fixed 5 points | 138 | 2 | 1.50 | 0.50 |
| Binomial, FDR 5% | 118 | 2 | 1.50 | 0.50 |
| Beta-binomial, FDR 5% | 131 | 2 | 1.50 | 0.50 |

With no replicate rule 4 variants are shared in
true pairs against 2.50 in shuffled ones
(p = 0.25); after every rule
2 are (p = 0.50). The test has no
power here. Tight bottlenecks leave few shared variants, which is the
finding of the original study, and no replicate rule can be
distinguished from another on two to four of them. The result neither
supports nor contradicts the model.

![Bendall et al.](figures/real_bendall.png)

*Figure 9. **a**, calls flagged at a false discovery rate of 5%, and
calls beyond two points not flagged, against the overdispersion used;
the line and band are the robust estimate and its interval. **b**, mean
squared standardised replicate difference of each sample against its
cycle threshold. **c**, variants shared within transmission pairs and
within pairs shuffled inside clades (mean and 97.5th percentile).*

## 9. Agreement with reference implementations

**The binomial test against Fisher's exact test.** With no
overdispersion and no detection limit the test is a test of two
proportions, for which `stats::fisher.test()` is a reference. The two
are not the same test, Fisher's conditioning on the margin, so their
p-values are compared and not expected to be equal. On the
171 dilution marker pairs the Spearman correlation of the
p-values was 0.983, the decision at 0.05 was the same in
171 of 171, and the two p-values differed by
at most a factor of 1.2 where both exceeded 1e-10. On
the 159 calls of Bendall *et al.*: 0.999,
159 of 159, and a factor of 3.0.

**The beta-binomial probabilities against rmutil.** The probability of a
count, the probability that a replicate stays below its detection count
and the p-value of a pair were recomputed with `dbetabinom()` and
`pbetabinom()` of the CRAN package rmutil 1.1.10, which was
written independently of this package (`check_against_rmutil.R`, run
under R version 4.5.3). Over
57,943 count probabilities the largest relative difference was
9e-13. Over 2,000 detection probabilities it was
4e-13 for staying silent and 1e-07 for
reporting; the larger figure arises where rmutil returns a probability
near 0 as a difference from 1. Over 533 pairs, with and without
a detection limit and with a silent replicate, the p-value obtained by
summing rmutil's probabilities over every pair of counts differed from
the package's by at most 4e-14.

**How small a p-value is resolved.** The package takes some
probabilities as differences from 1, which holds a p-value to an
absolute accuracy and not a relative one. For 600 pairs whose
replicates lie far apart, the sum over every pair of counts, which
keeps its relative accuracy however small it is, gave 487
p-values of at least 1e-12 and 113 below it, down to
5e-70. Among the first the package's value differed by a
relative 1e-04 at most; among the second by an absolute
4e-16 at most, the package returning values of up to
9e-13 for them. A p-value below about 1e-12, 0 included,
therefore says only that it is below 1e-12. No decision at a level
anyone would use depends on the difference, and the help page says so.

**The p-value against its definition.** The unit tests make the same
sum over every pair of counts with the package's own probabilities and
require agreement with its faster sum to a tolerance of 1e-10
(`tests/testthat/test-concordance.R`).

**The two-sample test of deepSNV.** `deepSNV()` of the Bioconductor
package deepSNV 1.60.0 (Gerstung *et al.* 2012,
doi:10.1038/ncomms1814) compares a test library with a control, site by
site, by a beta-binomial likelihood ratio referred to a chi-squared
distribution. Of published tests it is the nearest relative of this
one, and the two differ in three respects. The statistic is a
likelihood ratio there and the difference of the two frequencies here.
deepSNV takes the frequency under the null from the pooled counts, with
a pseudo-count of 1 for each base, where this test fits it by maximum
likelihood under the model. And deepSNV holds the first shape parameter
of the beta distribution, its `over.dispersion`, at one value for every
site, so that ρ in the sense used here is f / (f + `over.dispersion`)
at a frequency f and rises with it; here ρ is one value at every
frequency. `check_against_deepsnv.R` first reproduced the p-values of
this test that `analyse_replicate_data.R` recorded, then gave deepSNV
each pair as each replicate's alternative reads beside the rest of its
depth and asked it for a two-sided test.

*Given the same overdispersion.* With `over.dispersion` set pair by
pair so that deepSNV's null model has the ρ of this test at the pooled
frequency, the two tests have the same null model, and what differs is
the statistic and the frequency each takes under the null. On the
171 dilution markers that both replicates
reported, at the overdispersion of their template level, the decision
at 0.05 was the same in 171 of 171 pairs and
both tests flagged 6. The Spearman correlation of the p-values was
0.999 and their median ratio 1.00, and they
differed by at most a factor of 1.77 where both exceeded 1e-10. On the 159 calls of Bendall
*et al.*, at the robust estimate of 0.00067, the decision was
the same in 158 of 159 and this package flagged 35 and deepSNV 36;
the correlation was 0.999 and the median ratio
1.00, and the p-values differed by at most a factor of 1.37 where both exceeded 0.001, and of 24.8 where both exceeded 1e-10. These
p-values of this test leave the detection limit out. With the limit
applied as `analyse_replicate_data.R` applies it, the decision was the
same for 171 of the markers and
157 of the calls.

The simulated pairs separate the two more. In the 64 cells
of section 1 that have no detection limit, with the same
20,000 pairs per cell drawn again from the same seeds, this
test rejected 0.4% to 5.3% of the pairs at a nominal 5% with an
overdispersion of 0.003, and deepSNV 1.1% to 8.6%. deepSNV's rate
was above 6% in 4 cells, and its highest rates came at a
frequency of 1% with depths of 1,000 or more
(5.9% to 6.4%; this test 3.7% to 3.9%) and where the
replicates were read at depths of 300 and 3,000
(8.1% to 8.6%; this test 4.6% to 5.0%). On binomial
replicates the two rejected
0.3% to 5.2% and 0.3% to 5.3%. The decision at 0.05 was
the same for 98.9% of the overdispersed pairs and
99.5% of the binomial ones. Each cell below gives the
percentage of concordant pairs rejected at 5% by this test and by
deepSNV, at an overdispersion of 0.003 and equal depths:

| Depth | 1% | 2% | 5% | 10% | 20% | 50% |
|---|---:|---:|---:|---:|---:|---:|
| 100 | 0.4 / 1.1 | 1.3 / 2.7 | 3.7 / 4.6 | 3.9 / 5.0 | 4.2 / 5.0 | 4.0 / 5.5 |
| 300 | 1.6 / 4.2 | 3.0 / 5.4 | 4.0 / 5.3 | 4.5 / 5.2 | 4.5 / 4.9 | 4.3 / 4.4 |
| 1,000 | 3.7 / 5.9 | 3.9 / 5.4 | 4.3 / 5.3 | 4.8 / 5.2 | 4.8 / 4.9 | 4.7 / 4.9 |
| 3,000 | 3.9 / 6.4 | 4.1 / 5.4 | 4.8 / 5.2 | 5.0 / 5.3 | 5.0 / 5.1 | 5.3 / 5.3 |
| 10,000 | 3.9 / 6.1 | 4.3 / 5.5 | 4.9 / 5.3 | 4.7 / 4.9 | 5.0 / 5.0 | 4.9 / 4.9 |

*Each with its own overdispersion.* deepSNV's `estimateDispersion()`
fits `over.dispersion` to a set of pairs. Fitted for each mixture to
the other mixtures of its template level, as this test's overdispersion
was fitted in section 7 (deepSNV to the markers both replicates
reported, this test also to those one replicate missed, as counts below
the limit), it gave values from 17 to 220. With them deepSNV flagged 30 of the
171 genuine markers at p ≤ 0.05 and 12
after adjustment across them, where this test flagged 7
and 0. Fitted to the markers of each template level
itself, it gave 89, 29 and 23 at Ct 23.6, 26 and 28, which put ρ
between 0.00018 and 0.021 at the markers'
frequencies, and deepSNV flagged 27 and
9, this test 6 and 0.
With the values from the other mixtures, the share of markers deepSNV
flagged fell as more of the spiked-in sample was present, to none at
50%:

| Spiked-in share | Markers | Flagged by this package | Flagged by deepSNV |
|---|---:|---:|---:|
| 1% | 9 | 1 | 4 |
| 2% | 19 | 1 | 6 |
| 5% | 47 | 0 | 11 |
| 10% | 48 | 3 | 9 |
| 50% | 48 | 2 | 0 |

The markers favour this package's model. With each pair counted by its
minority allele and set at its pooled frequency, the beta-binomial
likelihood of both replicates was maximised over one parameter per
template level, ρ in one model and deepSNV's parameter in the other, on
the 143 pairs of the mixtures spiked at 5% or more (minority
frequencies 1.6% to 49.9%). The mixtures spiked at 1% and 2% are left
out, since the 1% limit selected their pairs. With ρ the same at every
frequency the log-likelihood was higher at each level, by
16.1, 15.4 and 10.2 at Ct 23.6, 26 and 28, 41.7 in all, with as
many parameters in either model.

On the 159 calls of Bendall *et al.*, where no truth is known,
deepSNV's estimate was 17.5, which puts ρ between
0.0012 and 0.043 at the calls' frequencies.
deepSNV flagged 19 calls at p ≤ 0.05 and
11 after adjustment; this test, with its robust
estimate, 36 and 28.

*A replicate without a call.* Given the silent replicate as no
alternative reads, as a frequency of 0 in a table of calls would have
it, deepSNV flagged 22 of the 23
markers that one
replicate did not report at p ≤ 0.05 with the overdispersion of
section 7 matched, and 23 with its own estimate. This
test, which reads the silent replicate as a count below the 1% limit,
flagged 1. With the overdispersion fitted to each
template level the three counts were 20,
23 and 1.

deepSNV's Shearwater test, `betabinLRT()`, writes the overdispersion as
ρ, as this package does, but it tests one sample against the pooled
others, one-sided, and by default leaves out sites whose frequency
exceeds its `maxvaf` of 0.3. It was not compared.

## 10. Cost

Simulated iVar tables of 60 variant sites per sample, two replicates
each, were read and analysed in one R process on one core
(`measure_scaling.R`). Every time is a single run.

| Samples | Files | Sites | Calls | Object, MB | Reading, s | flagISNV(), s | Fixed rule, s | Beta-binomial test, s | with one-replicate calls, s | Estimate, s |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 25 | 50 | 1,354 | 2,554 | 1.6 | 0.1 | 0.1 | 0.0 | 3.2 | 3.6 | 65 |
| 100 | 200 | 5,302 | 9,958 | 24.5 | 0.4 | 0.1 | 0.1 | 12 | 14 | 261 |
| 400 | 800 | 20,785 | 40,066 | 381.5 | 3.5 | 2.0 | 0.6 | 49 | 55 | -- |
| 1,600 | 3,200 | 76,337 | 160,477 | 5,594.5 | 13 | 10 | 6.6 | 202 | 230 | -- |

The object is dense: every assay is a matrix of sites by samples, the
sites being the union over all samples, at 24 bytes for a
site in a sample over the five assays. Sites grow with samples, so
memory grows faster than the number of samples: 3,200 files
gave 76,337 sites and an object of 5,594 MB. Reading
them took 13 seconds, so reading is not where the time
goes. The steps that follow need room to work in: over flagging and
testing that object, R's memory peaked at about 15 GB,
2.8 times the object's size.

The beta-binomial test took 2.6 to 2.7 seconds per 1,000 pairs
at these depths (about 3,000), and its time grows with depth, since a
p-value sums the two count distributions (2,000 pairs at
each depth):

| Depth | Seconds per 1,000 pairs, no limit | with a detection limit |
|---:|---:|---:|
| 100 | 0.3 | 0.5 |
| 1,000 | 0.8 | 1.1 |
| 10,000 | 5.6 | 7.4 |
| 100,000 | 47.0 | 62.4 |

The estimate of the overdispersion is the slow step:
54.6 to 56.4 seconds per 1,000 pairs, with resampling adding
little (times 0.99 to 1.00), because the likelihood of every
pair is tabulated once. At that rate the 74,696 pairs of the
largest object would take about 1.2 hours, which was
not run. The rule prints a message before estimating from 2,000 pairs
or more, and the overdispersion is better estimated once, on a few
hundred pairs of a subset of samples, and passed to the rule.

## 11. Repeating the runs

| Script | What it writes | Run here |
|---|---|---|
| `inst/scripts/prepare_validation_data.R` | Downloads the dilution tables and the Ct and clade tables at pinned commits and checks their checksums | once; needs the network |
| `inst/scripts/benchmark_concordance.R` | `sim_*.csv`, `sim_session.txt`, the figures | 35 minutes on 80 workers (A 2.9, B 19.5, C 5.0, D 2.8, E 0.7) |
| `inst/scripts/analyse_replicate_data.R` | `real_*.csv`, `real_session.txt` | 8 minutes on 12 workers |
| `inst/scripts/measure_scaling.R` | `scaling*.csv`, `scaling_session.txt` | 26 minutes on one core |
| `inst/scripts/check_against_rmutil.R` | `reference_values.csv`, `reference_session.txt` | seconds, under R version 4.5.3 |
| `inst/scripts/check_against_deepsnv.R` | `deepsnv_*.csv`, `deepsnv_session.txt` | 1.4 minutes on 32 workers, with deepSNV 1.60.0 installed |
| `inst/scripts/plot_concordance_benchmark.R` | `figures/*.png` from the tables | seconds |
| `inst/scripts/write_benchmark_notes.R` | this file from the tables | seconds |

All were run on one machine (AMD64 Family 25 Model 17 Stepping 1, AuthenticAMD; 96 physical cores;
288 GB; Windows 11 x64 (build 26200)), with R version 4.6.1 except where the table says
otherwise. The machine was running other jobs at the time, so the times
are an upper guide and not a measurement of the hardware. The seed is
20261128; every simulation task draws from a seed of its own
derived from it, so the tables do not depend on the number of workers.
Each session file records the hardware, the settings and
`sessionInfo()`, and `real_session.txt` the checksum of every input
file. The inputs are described in `inst/scripts/README.md`.

The simulations draw replicates from the model that the test assumes.
They show that the test does what it says when the model holds, and how
it fails when the overdispersion is wrong or uneven; whether the model
holds for a given protocol is a question for measured replicates, of
which sections 7 and 8 have one small set with known truth and one
without.
