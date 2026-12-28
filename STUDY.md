# How much does a separate baseline help?

**Short answer.** With corrected TESS brightness, fitting a different baseline after long gaps recovered 13 of 24 test signals. The standard box search recovered the same 13. With simple aperture photometry the segment method recovered 4 instead of 2. That difference came from only two stars. These data do not establish a general advantage.

## Real signals as a check

Each detector used the original pipeline-corrected samples after filtering and normalization, grouped into 10-minute bins. The range was 0.7–3 days. The comparisons use the default NASA Planetary Systems entry for each confirmed planet. A separate TOI listing is a cross-check on the identity.

| Star and sector | Catalog period in days | BLS in days | TLS in days | Segment in days |
|---|---:|---:|---:|---:|
| WASP-18, 2 | 0.94145223 | 0.941504 | 0.941229 | 0.941504 |
| WASP-4, 2 | 1.338230994 | 1.338508 | 1.337728 | 1.338508 |
| WASP-121, 7 | 1.27492504 | 1.275102 | 1.274324 | 1.275102 |

The largest absolute error among nine fitted periods was 51.9 seconds. These are relatively deep known signals. The comparison is a check on timing, units and code, not an estimate of sensitivity to weak planets. See reports/study/known.csv for epochs, depths, errors, product identifiers, references and published uncertainty bounds. [NASA archive query interface](https://exoplanetarchive.ipac.caltech.edu/docs/TAP/usingTAP.html)

## How the independent experiment works

The initial WASP-18 experiments produced strong residual background peaks even after primary transit masking. We retained those negative results in RESULTS.md and used separate background stars here.

1. Draw 32 targets with TESS magnitude 9–10.5 from the sorted [MIT sector 2 two-minute list](https://tess.mit.edu/public/target_lists/2m/all_targets_S002_v1.csv), with seed 702. Remove targets with any NASA PS or TOI match at query time. Retrieve a single SPOC file for each selected TIC. Retain the first twelve eligible stars. Require at least 75% within-span coverage, over 20 days of retained observations and positive robust scatter below 2,500 ppm. Scatter is 1.4826 times the median absolute deviation of 15-minute corrected flux. No fit score enters selection. These are screened stars, not guaranteed planet-free stars.
2. Assign alternating stars in the seeded order to calibration and test. Each group has six unique targets. No known-host example belongs to either group. The field, selection and star tables document the split. Both groups come from the same sector and can share instrumental behavior.
3. Perform separate analyses of corrected PDCSAP and simple aperture SAP. With the quality cut on, normalize each product independently. Inject a geometric disk transit into a copy at native cadence, averaging three subexposures. Use the same filtered times, 250 ppm additional independent noise realization and masks in each control. Real observations retain their original variability. Bin to 15 minutes only after injection. This does not reproduce upstream pipeline attenuation.
4. For each star draw two periods between 1.1 and 2.4 days and phases using seeds 10 times TIC plus block number (0 or 1). Block 0 uses 450 ppm, 1.8 hours, impact parameter 0.2 and 5% random losses. Block 1 uses 1,200 ppm, 2.5 hours, impact 0.6 and 15% random losses. These parameters vary together. We cannot infer individual causal effects from the two blocks.
5. For each block move a six-hour gap from the center of a well-sampled transit to half an orbit later. Keep the noise and other random losses fixed. Thus 24 pairs per split come from only 12 distinct injected ephemerides and six stars. Method comparisons share inputs within each flux type. SAP and PDCSAP can have different valid sample masks.
6. Search 0.9–2.7 days. Set a cutoff per method and flux halfway between the second and third largest eligible calibration control S/N values. This gives 2 alerts out of 24 calibration controls in each case. Freeze cutoffs before scoring the corresponding test stars. Require at least two sampled events. For recovery require an alert within 1% of the injected period and within half an injected duration at the reference epoch. No credit for harmonics. All 576 individual search outcomes (two flux types, two splits, 24 pairs, two members, three methods) were recorded without execution failures.

## Held-out star results

| Data | Detector | Calibration cutoff | Recovered / 24 | Control alerts / 24 | Median absolute period error, seconds | Median depth error, ppm |
|---|---|---:|---:|---:|---:|---:|
| PDCSAP | BLS | 18.563 | 13 | 0 | 50.9 | 39.2 |
| PDCSAP | Segment | 18.569 | 13 | 0 | 50.9 | 36.6 |
| PDCSAP | TLS | 8.916 | 18 | 0 | 35.2 | 79.0 |
| SAP | BLS | 52.925 | 2 | 0 | 111.8 | 94.4 |
| SAP | Segment | 48.344 | 4 | 0 | 91.2 | 81.5 |
| SAP | TLS | 17.521 | 4 | 0 | 44.1 | 120.7 |

Error medians include missed injections. No test method produced an unmatched above-threshold alert, giving observed FDR zero in this test mixture. Zero control alerts does not imply a true false-positive rate of zero. Even with 24 independent controls, the approximate Wilson 95% upper limit would be about 14%. The actual controls are clustered. Calibration cutoffs differ because S/N definitions and background structure differ.

For corrected photometry, moving the gap from between events onto one event reduced box recoveries from 7 to 6 of 12 for both box methods. TLS stayed at 9 of 12. For aperture photometry, recovery counts were unchanged by placement. These few cases do not establish the absence of an effect.

## Uncertainty and model comparison

Compute an empirical period error band on matched calibration recoveries using the 90th percentile of absolute error rounded up to an observed order statistic. On corrected test data the BLS and Segment radii were 46.7 seconds and covered only 8 of 13 correct recoveries each. TLS used 169.0 seconds and covered 16 of 18. On SAP, only 1/2, 0/4 and 4/4 fell inside those respective methods' bands. The bands do not deliver reliable 90% coverage. They describe successful matches only and must not be presented as confidence intervals on an unknown real planet.

Compute paired differences in recovery fractions by star. Resample six whole stars with replacement 10,000 times using seed 2612. For a second descriptive check, flip the sign of every star's paired difference in all 64 assignments and count absolute mean differences at least as large as observed. This assumes exchangeability of the paired methods under the null. With six stars inference is coarse. The two-sided values for Segment against BLS were 1.00 (PDCSAP) and 0.50 (SAP). For TLS against BLS they were 0.25 and 0.75. These exploratory comparisons do not support a claim of superiority. The zero-width bootstrap range for equal per-star results reflects the observed sample, not perfect knowledge of the population.

## What the student can defend

The project implemented and tested a hypothesis. A long interruption might separate instrumental offsets. Giving the two sides independent baseline levels is useful only if the offset matters more than the information lost by fitting additional parameters. In the tested corrected light curves the change did not increase the recovery count. In aperture data the small improvement needs a larger trial. A focused next hypothesis is whether measured baseline changes across interruptions predict when this correction helps, tested on fresh sectors with the threshold fixed in advance. This is an application of existing methods, with no claim of mathematical priority.

## Reproduction and evidence

The saved tables in reports/study include the selection audit, product hashes, NASA comparison, exact thresholds, control peaks, trial parameters, method warnings, matched errors, empirical coverage and star-level paired comparisons. Run study.py on the cached data to reproduce both flux analyses. See MODEL.md for the equations, literature.tsv for the annotated reading list, and README.md for commands. No observations were reconstructed or interpolated.
