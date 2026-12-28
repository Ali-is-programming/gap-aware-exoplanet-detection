# Phase 13 results · What did the gap cost?

**Finding.** Fitting a local slope helped describe the depth of a dip, but the more elaborate detector did not consistently improve detection. Most of the gain over plain BLS on corrected data was already present after applying a gap-separated running median. Splitting the final local fit at gaps gave no additional recoveries over the otherwise identical unsplit fit.

## What changed

The earlier Segment algorithm refit 24 BLS peaks with a different constant level after long gaps. In the previous corrected-data calibration set its 24 injected peak periods all matched BLS. The median absolute depth change was only 0.22 parts per million (ppm). The new method, Local GLS, estimates a sloping baseline near each proposed transit and accounts for correlation between nearby observations. It gives no credit for an unobserved event. We tested simpler versions to isolate individual steps. LOCAL_MODEL.md gives the derivation.

## Fixed test design

We continued the original seeded [MIT sector 2 target list](https://tess.mit.edu/public/target_lists/2m/all_targets_S002_v1.csv) selection. None of the 12 new targets was in the earlier study or had a match in the original NASA PS or TOI screening. Two other targets failed the coverage or scatter screen and are listed in screening.csv. We used the same quality criteria as the earlier study. Six new stars set the alert thresholds and six different stars provided the test. All were observed in the same sector. A catalog screen cannot guarantee that a star has no astrophysical signal.

Each star received two artificial disk transits with depths 350 and 700 ppm, duration 2.4 h, impact parameter 0.45 and separately drawn periods of 1.1–2.4 days. The period and phase were held constant across four windows per injection. All windows include original gaps, 10% random loss and extra noise of 250 ppm. The four windows add no further loss, 90 minutes between events, 90 minutes centered on one event, or six hours centered on that event. A control has the same observation times, missing samples and noise without the injection. Signals were injected at two-minute cadence before 15-minute averaging. The seven searches used 0.9–2.7 days.

Each method and flux type used a separate cutoff set between the fourth and fifth largest of 48 calibration control scores. All produced four calibration alerts. The cutoffs were frozen before scoring each corresponding test set. Recovery requires at least two sampled events, an above-threshold score, a period within 1% of truth and a reference midpoint within half the true duration. The log includes 2,688 search outcomes across flux types, splits, trial partners and methods with zero execution failures. These are repeated analyses, not 2,688 independent planets. The underlying test sample has just 12 injected period and phase combinations on six stars.

## Results on new stars

Counts in each column are out of 48. False alerts are measured on the no-injection controls. An incorrect above-threshold period on an injected run is a miss and is also counted in the false discovery rate in the CSV tables. All depth errors include misses.

| Method | Corrected found | Corrected control alerts | Aperture found | Aperture control alerts |
|---|---:|---:|---:|---:|
| BLS | 39 | 0 | 16 | 24 |
| Segment | 39 | 0 | 16 | 24 |
| TLS | 48 | 0 | 14 | 16 |
| Median BLS | 48 | 0 | 48 | 23 |
| Local WLS | 48 | 8 | 34 | 4 |
| Unsplit GLS | 48 | 4 | 34 | 8 |
| Local GLS | 48 | 4 | 34 | 8 |

**Corrected photometry.** The nine BLS misses were all in the shallower group. TLS and Median BLS found all signals with zero control alerts in this sample. Local GLS also found them all but raised four control alerts, all on TIC 336731370. Of 48 fitted depths, 39 were closer to truth after the local refit than after Median BLS alone. The median absolute depth error dropped from 79.3 to 33.1 ppm. Plain BLS had a comparable 32.3 ppm median error. The local model's calibrated period range contained 35 of 48 correct matches. It cannot be treated as a reliable 90% interval.

**Aperture photometry.** Local GLS recovered 34 injections against 16 for plain BLS and reduced control alerts from 24 to 8. All eight Local GLS control alerts came from TIC 279571543. Local WLS had the same recovery count with four alerts. Median BLS found all 48 but generated 23 alerts. These uneven rates matter. Matching calibration rates did not guarantee matching test rates. A claim of higher sensitivity at a fixed test false-positive rate is not supported.

**Uncertainty.** Cluster the trials by star and compare within-star recovery fractions. Exact two-sided sign flips over the 64 possible assignments gave p = 0.25 for Local GLS against plain BLS on corrected data and p = 0.125 on aperture data. The local split versus unsplit comparison gave p = 1 in both cases. These exploratory values assume exchangeability under the null. With only six test stars and multiple comparisons the evidence is weak. The 10,000 whole-star bootstrap intervals in paired.csv describe variability within this small sample. A zero-width interval for a tie is not proof of equivalence. Wilson limits in the trial summaries ignore clustering.

## A useful mathematical result

A partial gap can reduce precision twice. The first loss comes from the missing readings. The second comes from allowing separate trends on the two sides. We measured these effects after the search using an independent weighted box fit at the true event time, with fixed per-sample errors and no additional fitted correlation. This is a descriptive calculation, not a new detection endpoint.

Across the 12 affected test events in corrected data, a 90-minute central gap reduced the mean number of original in-transit points from 62.9 to 23.5. Relative to each event's initial depth information, **57.3% was lost to the missing measurements, another 9.9% to fitting separate trends, and 32.8% remained**. A gap between events left this event's information unchanged. A six-hour central gap removed all of it. This statistic concerns one event at a time. The other transits can still reveal the period. The percentages are specific to this sampling and model.

## Validation, limitations and next experiment

The new local fit recovered the known periods of WASP-18 b, WASP-4 b and WASP-121 b within 24 seconds, as did the corresponding Median BLS run. These were previously inspected examples. Depth estimates were less accurate in some cases. For WASP-18 b the local fit returned roughly 8,322 ppm against 10,410 ppm in the saved catalog. The model assumes an approximate box, a straight trend and an estimated first-order correlation. Median filtering can distort signals, and a true peak can be absent from the shortlist.

The strongest student research direction is to test **when the cost of independent trends is justified**. In a fresh study, compare known discontinuities of predetermined sizes with no discontinuity at the same gap. Estimate the trade-off between bias from assuming a common line and the additional variance from two lines. Keep independent test sectors and freeze the decision rule before the test. The mathematical tools have published precedents. No priority or universal advantage is claimed.

## Evidence

Use reports/phase13 for star assignments, checksums, the recorded protocol hash, trial logs, control thresholds, paired comparisons and information calculations. The hash is a reproducibility aid, not an external preregistration. Use the Phase 13 page for a visual demonstration. See LOCAL_MODEL.md for the method, literature references and exact assumptions. The previous independent study and original WASP-18 pilot remain in STUDY.md and RESULTS.md.
