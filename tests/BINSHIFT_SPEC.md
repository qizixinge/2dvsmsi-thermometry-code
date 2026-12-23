# Bin-shift sensitivity analysis: specification

This document records the historical test at public commit 5bfff8d. The main analysis leaves the displacement uncorrected; the corrected reconstruction is a sensitivity analysis. See REPRODUCIBILITY.md for current commands.

Part A is an English translation of the sign-test specification written on 2026-12-17 at 14:41 (Beijing time), before the
test was computed (original in Chinese, `binshift_sign_spec_20261217.md`, kept with the project notes outside this
repository). Paths in Part A are those of the one-off analysis; the repository equivalents are given in brackets.
Part B describes how `code/supporting_analyses/binshift_sensitivity.m` (written 2026-12-17, after the sign test had been
computed once) turns the test and the corrected reconstruction into a reproducible analysis. Nothing in Part A was
changed after the result was known.

Background. The 2DVSMSI sequence excites 12 frequency bins (centre frequencies -5.4 to +4.5 kHz in steps of 0.9 kHz)
and reconstructs each bin separately before combining them. The acquisition did not demodulate a bin at its own centre
frequency f (ADC frequency offset 0 in both sequence files), so the content of a bin is displaced along the readout
(image rows) by f divided by the readout bandwidth per pixel, 1/(100 x 5.2 us) = 1923.08 Hz, i.e. up to 2.8 pixels
(7.5 mm) for the outermost bin. A one-off analysis on 2026-12-13 implemented a retrospective per-bin shift with a sign
parameter s (0 = none, +1 = move the +f bins toward larger row numbers, -1 = the opposite) and compared the results;
its sign test (one centroid of the whole window around the rod) could not determine the sign.

## Part A. Determining the direction of the bin shift again from the existing data: centroids computed separately at the two ends of the titanium rod (plan, written before the computation)

Written: 2026-12-17 14:41 (Beijing time). Reason: on 2026-12-17 at 14:33 one of the authors asked "can the
direction of the shift be determined from the sequence file?"

### 1 Why it was not determined last time
The check of 2026-12-13 (analysis A2) computed one centroid for the whole window around the titanium
rod. The off-resonant signal at the two ends of the rod is not equally strong (most of the signal of the positive bins
is at the end near row 40), so the change of the centroid with frequency came mainly from "which end is brighter", not
from the shift. The sequence file can only give the direction in logical coordinates (readout gradient +723380 Hz/m, no
frequency offset on the acquisition); whether the image row index runs in the same or the opposite direction as the
logical coordinate depends on the phase convention used by the scanner when it stores the raw data, which is recorded
neither in the sequence file nor in the repository.

### 2 Method of this test and its basis
The titanium rod lies parallel to the main magnetic field, along the row direction of the image (rows 40 to 70, middle
at row 55). Assumption: the field disturbance caused by the rod is mirror-symmetric about the cross-section through the
middle of the rod (row 55). Then a given frequency bin has one blob of signal at each end, the true positions of the two
blobs are symmetric about row 55, and the mean of their centroids (called the "midpoint" below) should lie at row 55,
independent of frequency and independent of which blob is brighter. Without per-bin demodulation during the acquisition,
both blobs are moved in the same direction by f / 1923.08 pixels, so the midpoint moves linearly with the frequency f;
the magnitude of the slope should be 0.520 pixel per kHz, and its sign is the direction of the shift.

### 3 Fixed settings (not changed after seeing the results)
- Data: the working copy `bins12.mat` [original analysis of 2026-12-13]
  (uncorrected magnitude images of the 12 bins, each combined over coils by sum of squares, 100x100x12x2x9x2), first
  centre echo, 18 files (9 time points each of PFA and Full). The correspondence of bins and frequencies is taken from
  `binshift_params.m`. [Repository: `data/binshift_bins_echo1.mat`, which holds the first-centre-echo part of the same
  images, 100x100x12x9x2, single precision; `code/supporting_analyses/binshift_params.m`.]
- Window: columns 37 to 64 (the same as on 12-13); upper half-window rows 25 to 54, lower half-window rows 56 to 85
  (row 55 is not used).
- Pixels: above 3 times the maximum of the 10-pixel border of the same bin image; weight = magnitude squared; a
  half-window counts as having signal only if at least 5 pixels exceed the threshold.
- Bins: only the 10 bins with |f| >= 1.8 kHz. The bins at 0 and +-0.9 kHz are not used, because these three bins contain
  large areas of gel signal without off-resonance, so a half-window centroid would reflect the extent of the gel, not the
  two blobs at the ends of the rod.
  [Note added in the repository copy, 2026-12-17: the bin list has nine bins with |f| >= 1.8 kHz (-5.4, -4.5,
  -3.6, -2.7, -1.8, +1.8, +2.7, +3.6, +4.5 kHz); "10" in the original is a counting slip. The rule |f| >= 1.8 kHz,
  which the computation of 14:53 and this repository use, is unchanged.]
- Per file: a line is fitted only if at least 3 bins have signal in both half-windows; midpoint m = (row centroid of the
  upper half-window + row centroid of the lower half-window) / 2; straight-line fit m = m0 + k x f (f in kHz). A control
  slope kp is computed in the same way from the phase-encoding direction (columns).

### 4 Decision rule (the same as A2 of 12-13, with the whole-window centroid replaced by the midpoint)
"Direction determined" requires all three of:
1. at least 8 of the 9 PFA files and at least 8 of the 9 Full files have k of the same sign;
2. the mean of the 18 values of k has an absolute value between 0.26 and 0.78 pixel per kHz, and its 95% t interval
   does not contain 0;
3. the mean absolute value of the column-direction control slope is below 0.13 pixel per kHz.
If any of them is not met, the result is "direction undetermined"; this is reported as it is, without retrying with
another window, other bins or another threshold.
k positive means the signal of the +f bins is moved toward larger row numbers, and the correct correction is s = -1 of
the 12-13 report; k negative corresponds to s = +1.

### 5 Reported in addition, not part of the decision
- Sensitivity: including +-0.9 kHz; threshold 5 times instead of 3; the second centre echo instead of the first.
- Consistency: recompute k from the corrected bin images already made on 12-13 (`sp1`, `sm1`). For the set with the
  right direction k should be close to 0; for the wrong one about twice the uncorrected value. This follows from the
  shift algorithm and only shows that the implementation is right; it is not independent evidence.
- The distance between the two blobs (lower centroid minus upper centroid) as a function of frequency, descriptive only.

### 6 What this decision relies on and what it does not
- It relies on the mirror-symmetry assumption of section 2. If the phantom, the shim or the two ends of the rod are not
  symmetric, the midpoint is offset, but by roughly the same amount for every bin, which mainly changes the intercept
  m0; if the offset changes clearly with frequency, the magnitude range of rule 2 in section 4 will not be met.
  [Note added 2026-12-17 after independent review: this is not guaranteed. A midpoint bias that varies linearly with
  frequency could change the slope, in principle even its sign, while all three rules are met; the rule is unchanged,
  and the limitation is stated where the result is reported.]
- It does not rely on the sign convention of the signal equation, nor on equal brightness of the two ends.
- Data I had already seen before writing this plan: the whole-window centroid table at time point 3 in the 12-13
  report, the thumbnails of the 12 bins and the sum-of-squares magnitude image. The centroids of the two ends separately
  had not been computed.

### 7 How the result is used
This step only answers whether the direction can be determined. The manuscript, the private repository and the tracked
results are not changed; how the manuscript is written once the direction is known is for the authors to decide.

## Part B. Reproducible analysis in this repository (`code/supporting_analyses/binshift_sensitivity.m`)

Status when Part B was written: the sign test of Part A had been run once (2026-12-17 14:53, result: determined,
mean k = -0.461 px/kHz, correction s = +1), and the 2026-12-13 one-off analysis had produced the statistics for s = 0,
+1 and -1. The authors then decided to report the correction as a sensitivity analysis. Part B fixes how the numbers are
produced; it does not change the settings or the rule of Part A.

Echo times (read from the code): centre echo e of the bin images takes its k-space centre from train echo e (`ctrech = [1 2 3 4]` in `binshift_dataSOS.m`), TE = e x 8 ms (`tesp = 8e-3` in both sequence writers), so the "first centre echo" of Part A is TE = 8 ms and the second is 16 ms; the T2 fit uses 16/24/32 ms.

Step 1, sign test. `binshift_sign_test.m` applies sections 3 and 4 of Part A to `data/binshift_bins_echo1.mat`
(written by the script from the raw data if it does not exist; in this repository it is distributed). If the rule gives "undetermined", the script writes
the step-1 results, writes a macro file without macros, and stops with an error; no corrected result is computed.
Sensitivities computed from the same file and written to the results file: +-0.9 kHz bins included, threshold 5 times.
With raw data, the second-centre-echo sensitivity and the consistency check on the corrected bin images (for the sign
found) are added in the run-dependent part of the results file.

Step 2, corrected reconstruction. With the 18 raw `.dat` files (in `data/` or `VSMSI_RAW_DIR`, names as in
`code/reconstruct_all.m`), every acquisition is reconstructed with s = 0 and with the sign found
(`binshift_reconstruct.m`: the steps of `code/MAP.m`, bin images from `binshift_dataSOS.m`, which is `code/dataSOS.m`
plus the shift; `code/RDNLS.m` unchanged). The shift of bin b is s x f_b / 1923.08 pixels along the readout, applied as
a linear phase to the readout k-space of every bin before the inverse FFT or POCS (equivalent to demodulating the bin at
its centre frequency). Regression checks (the script stops if one fails):
- C1: the s = 0 `img4i`, `img4isos`, `T2MAP`, `T2MAPsos` equal `data/T2MAP_and_img4i_native100.mat` exactly (max abs
  difference 0, PFA and Full);
- the s = 0 bin images (first centre echo) equal `data/binshift_bins_echo1.mat` exactly;
- the corrected maps equal `data/T2MAP_and_img4i_native100_binshift.mat` exactly (the file is written if it does not
  exist; same variables as `T2MAP_and_img4i_native100.mat` plus `binshift_s`, `binshift_method`, `binshift_freq_hz`).
Without raw data (the normal case for this repository, which does not distribute the `.dat` files) the script says so,
names the folder where the raw files would have to be placed, and reads the corrected maps from
`data/T2MAP_and_img4i_native100_binshift.mat`.

Step 3, statistics. The unchanged `code/statistics_analysis_final.m` is run twice, each time in a temporary copy of
`code/*.m` and `data/` (without `.dat`) with all outputs redirected to a temporary folder (`binshift_run_statistics.m`): once on the tracked maps, once on the corrected maps. ROI
positions and probe temperatures are unchanged, so after the correction a ROI covers gel at a slightly different
position. Regression checks: the run on the tracked maps reproduces every macro of `results/numbers.tex`; the
SHA-256 of every file in `results/` and of the map files in `data/` is the same before and after the run. In the same temporary copies the unchanged paired cluster-bootstrap test script is run after the statistics; on the
tracked maps it must reproduce the tracked `numbers_paired_tests.tex` and `paired_tests_results.txt` exactly (added after
review, 2026-12-17).

Step 3b (2026-12-18). Run the unchanged `rev_roi_position_sensitivity.m` in each temporary statistics tree, using
that tree's maps and forward calibration slopes (`FAR`). The tracked run must reproduce every macro and every byte
of `results/numbers_roi_position.tex`. Step 4 exports all corrected counterparts, flags identical formatted
values (including geometry and GRE-only results) in the comparison table and checks all existing bin-shift macros
in the output folder before replacing the file.

Step 4, outputs (`output/results/`, git-ignored; reference copies in `results/`). `binshift_results.txt`: settings, per-file slopes, decision, sensitivities,
regression checks, the table of uncorrected (reference `results/numbers.tex`) and corrected (temporary run) values, the per-ROI
SOS slopes and LOOCV RMSE at full precision, and the list of macros with their sources; the last section depends on the
run (date, raw or derived branch, timings, paths). `numbers_binshift.tex`: `\nBs...` macros (letters only), all
generated by the script. Corrected results are `\nBs` + the name of the uncorrected macro without its leading `n`
(e.g. `\nBsRmsOverallPfaSos`), copied as formatted by `statistics_analysis_final.m`; the largest changes of a per-ROI
SOS slope or LOOCV RMSE are computed from full-precision values.

Independent check. `tests/verify_binshift_sign.py` recomputes step 1 in Python from this specification and
`data/binshift_bins_echo1.mat`, reads the readout bandwidth from the sequence files, and compares the 18 slopes (to
1e-6 px/kHz), the mean and interval, the decision and the sign-test macros with the MATLAB output.

Not allowed: changing windows, bins, thresholds or the decision rule; editing `statistics_analysis_final.m` or other
tracked analysis code; copying numbers from earlier reports into the macro file; running the checks on a subset of time
points.
