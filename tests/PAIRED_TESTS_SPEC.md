# Paired tests: specification (written 2026-12-16 before any P value was computed)

Implemented by `code/supporting_analyses/paired_bootstrap_tests.m`. Copied from the authors' working repository; only the
title and file paths were adapted to this repository.

For the main analysis (no displacement correction) the regenerated files are in the uncorrected/ subfolder. The same tests apply to both variants.

Data: archived `results/statistics_results_final.mat` (the script reads the regenerated copy in `output/results/`): `loocv_cfg{m}` holds, for m = 2..5
(PFA-SOS, Full-SOS, PFA-MIP, Full-MIP), Y (9 time points x 4 ROIs, ROI-mean apparent-T2 deviation, ms) and T (probe
temperature, degC). `bootstrap_indices` (9 x 20000, seed 20260830) are the archived cluster-bootstrap draws: each column
resamples the 9 time points with replacement, all 4 ROIs kept together.

Statistics (all two-sided, all reported whatever the result; no other test is run):
- T1: d = common SOS slope (PFA) - common SOS slope (Full); common slope = sum_k sum_t x*y / sum_k sum_t x^2 after centring
  within ROI. Bootstrap replicate d*_b uses the same resampled time points for both variants.
- T2 (one per variant v = PFA, Full): D_v = CV(MIP per-ROI slopes) - CV(SOS per-ROI slopes), CV = 100*SD(n-1)/|mean| of
  the four per-ROI slopes, in percentage points. D*_b uses the same resampled time points for SOS and MIP (same scans).
- Draws in which any ROI has SD of T below 1e-6 are skipped (existing rule); the number of valid draws is reported.
- 95% CI: 2.5th and 97.5th percentiles (MATLAB `quantile` definition = numpy method "hazen").
- P = min(1, 2*min((#{stat* <= 0}+1)/(B+1), (#{stat* >= 0}+1)/(B+1))), B = number of valid draws.

Acceptance checks:
- A1 with the archived indices, d and its CI equal the archived PAIR_DIFF and PAIR_CI (|diff| < 1e-10).
- A2 CVs equal archived POOL.cv (|diff| < 1e-10).
- A3 each P < 0.05 exactly when its 95% CI excludes 0.
- A4 planted truth: (a) null data (equal true slopes in all ROIs, same noise SD for both combinations, noise correlated
  across ROIs and between combinations): rejection rate at 0.05 is reported; outside 0.02-0.10 the manuscript must say the
  test is conservative or liberal; (b) planted difference (true slope CV 30% vs 0%): rejection rate reported as power.
- Shortcuts that are not allowed: choosing the statistic or the sidedness after seeing P; dropping draws other than by the
  stated rule; running further tests and reporting only some; changing any archived number.
Denominator to report: 2 comparisons, 3 P values, all given.

## Addendum (2026-12-16, written after the three P values were known and after an independent recomputation)

- The independent recomputation reproduced the three P values and suggested that the error rate of T1 be simulated as
  well. A4 is therefore extended: data sets with the probe temperatures of the two variants, the same true slope in
  every ROI of both, noise SD 0.20 ms, between-ROI noise correlation 0.4 and PFA-Full noise correlation 0.3 (my choice;
  the two scans of a time point are separate acquisitions); the rejection rate of T1 at 0.05 is reported and stated in
  the manuscript whatever its value. The T2 simulation and its random numbers are unchanged.
- The P macros are now written without dollar signs (format only).
- No statistic, sidedness, P definition or acceptance line was changed, and no further test of the measured data was run.

