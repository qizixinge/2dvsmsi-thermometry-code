# Reproducibility record

Use the uncorrected reconstruction (`uncorrected`, the default) for the main results and the corrected reconstruction (`corrected`) for the sensitivity analysis in the inferred direction. At −5400 Hz that correction shifts the image by −5400 / 1923.076923 = −2.808 rows. The commands below regenerate both sets of results without raw scanner files.

## Scope of the evidence

The analysis concerns one agar phantom containing one titanium rod and one continuous cooling series. PFA, fully sampled 2DVSMSI and GRE/PRF acquisitions were collected at separate scan times during that series. The session acquired nine time points (acquisitions 1-9, numbered in acquisition order). Calibration and LOOCV use all nine, with deviations referenced to each voxel's mean over all nine (a constant reference is absorbed by the ROI intercepts, so slopes and LOOCV do not depend on it). Temperature-change maps and Bland-Altman and Deming analyses use time points 3-9, with references averaged over 3-9. Time point 1 is excluded from that comparison because its GRE scan preceded its 2DVSMSI scans by about 5 min (302 s) instead of 33-36 s; time point 2 because its GRE phase deviates from the cooling trend. Single-time-point illustrations, SNR and display thresholds use time point 3; the GRE magnitude image (series 0016) is from time point 2 because no other GRE magnitude image was stored.

GRE PRF conversion: the phase series is the scanner's phase-difference image of the dual-echo `gre_field_mapping` scan (echoes at 5.00 and 7.46 ms, DICOM EchoNumber 2), so the effective echo-time difference is 2.46 ms. It is defined once in `code/gre_params.m` and used by all PRF code. B0 is the DICOM ImagingFrequency (123.251054 MHz) divided by the proton gamma-bar (42.577478 MHz/T), i.e. 2.8947 T, not the nominal 3 T.

The probe arrays used by the analysis are the mean of the 1 Hz fluoroptic log (`data/probe_log_20250425.csv`) over each scan's data-acquisition window (PFA/Full: first to last ADC time stamp, dummy scans excluded; GRE: DICOM AcquisitionTime + 25.4 s, the DICOM SliceMeasurementDuration; the protocol's total scan time of 27 s includes preparation and is not the data window), with the measured 51 s thermometer-versus-scanner clock offset corrected, computed by `code/build_probe_temperatures.m`. Probe temperatures span 36.8-44.9 C over about 65 min.

Four ROIs were positioned adjacent to the fluoroptic probes on the native grid of each modality. Calibration and LOOCV use these observations from the same series. They quantify internal calibration behaviour and held-out-time-point prediction within that series; they are not independent external validation. No repeat heating experiment, tissue cohort, in-vivo experiment or external test set is included.

## Software environment

The paper analysis was run with MATLAB R2023a, using the Statistics and Machine Learning Toolbox and the Image Processing Toolbox. Python 3.12 (numpy, scipy, h5py; `tests/requirements.txt`) is used for the independent verification. The Pulseq MATLAB toolbox is needed only for `sequence/` and `rev_readout_fov.m`; its `+mr` package is bundled in `third_party/pulseq/matlab`, and the two scanned `.seq` files are in `sequence/`. Record `version` and `ver` with a reproduction attempt; binary-identical output across environments is not assumed.

## Directory configuration

`code/project_paths.m` and `code/analysis_variant.m` resolve paths and select inputs. Use absolute directories for environment overrides.

- `p.root` is the repository root; `p.code` is `code/`; `p.data` is `data/`; `p.mapvbvd` is `third_party/mapVBVD/`.
- `VSMSI_RAW_DIR` optionally points to the folder with the raw Siemens `.dat` files; otherwise `data/` is used. The GRE DICOM files are always read from `data/`.
- Regenerated files go to `p.output` (`output/`, git-ignored, or `VSMSI_OUTPUT_DIR`): figures in `output/figures`, numbers and statistics in `output/results`, working files under `output/supporting` (or `VSMSI_REV_DIR`) in variant-specific folders. The main analysis adds `uncorrected/` below each results and figures directory.
- `p.reference` is `results/`, the committed reference outputs; the code never writes there.

Local absolute paths belong in environment variables, not in `.m` files.

## Input provenance

### Raw reconstruction inputs (not distributed)

`code/reconstruct_all.m` lists the expected file names and the cooling order: PFA 2DVSMSI raw `.dat` files (MID00570, 00576, ..., 00618), fully sampled files (MID00572, 00578, ..., 00620), the GRE phase DICOM files (series 0015, 0017, ..., 0031) and the GRE magnitude DICOM file (series 0016). The raw `.dat` files (about 1.5 GB) are available from the corresponding author on reasonable request. The GRE DICOM files are in `data/` in de-identified form (patient, institution and device fields blanked or replaced; the Siemens CSA header blobs removed; class-type UIDs kept, instance and identity UIDs regenerated with a fixed mapping; acquisition dates and times and other private acquisition elements kept for probe synchronisation, so this is not a formal anonymisation profile; pixel data and the tags used by the code unchanged. Full field list: README, section on the GRE DICOM files).

### Derived analysis inputs (in `data/`)

- `T2MAP_and_img4i_native100.mat`: native-grid 2DVSMSI maps and magnitude data;
- `phaseMAPr_and_magmap.mat`: GRE phase and magnitude data;
- `ROI_and_tempr_resolved.mat`: resolved modality-specific ROI coordinates, probe-temperature arrays (`temp1`/`temp3`/`temprp1`) and oil-reference ROIs;
- `probe_log_20250425.csv`: the fluoroptic log read by `code/build_probe_temperatures.m`;
- `YX.mat`: rod geometry and oil-region display mask;
- `noise_dependence_summary.mat` and `rev_2b_blocks.mat` store the SNR and precision inputs of the main analysis.
- For the corrected variant, append `_binshift` before `.mat` in the native map, noise and repeated-block filenames. Each corrected summary identifies its map by SHA-256. Missing or mismatched inputs stop the analysis.
- `binshift_bins_echo1.mat` stores the first-echo bin images used for the midpoint test. `T2MAP_and_img4i_native100_binshift_opposite.mat` is the reference for the opposite correction.

## Run both analyses from derived data

In a fresh Windows command prompt, start in the repository root with MATLAB R2023a and Python 3.12 on PATH. Use an empty output directory and a display. Keep the default paths for these commands. Each MATLAB command runs in a separate session.

```cmd
set VSMSI_VARIANT=uncorrected
matlab -wait -nosplash -batch "addpath code; paper_results"
python -I tests/verify_statistics.py --variant uncorrected
python -I code/supporting_analyses/nbr_paired_tests.py
python -I code/supporting_analyses/bin_signal_share.py
set VSMSI_VARIANT=corrected
matlab -wait -nosplash -batch "addpath code; paper_results"
python -I tests/verify_statistics.py --variant corrected
set VSMSI_VARIANT=
python -I tests/comparison.py
python -I tests/verify_binshift_sign.py --results results
matlab -wait -nosplash -batch "addpath code code/supporting_analyses; assertSuccess(runtests('tests')); rev_readout_fov; setenv('VSMSI_PART_B_ONLY','1'); reconstruct_all"
```

1. `paper_results` fits each analysis with its own maps, noise and repeated-block inputs. It writes statistics, SNR, GRE analyses, ROI positions and paired tests, then draws the panels listed in the [figure and table map](README.md#reproducing-the-paper). The final step redraws two calibration panels without statistics on the image and checks that the numbers agree.
2. Each Python verification checks the input hashes and runs 194 independent checks and 15 consistency checks, including the neighbourhood analysis in `nbr_check.py`. The corrected run writes a JSON record.
3. `comparison.py` reads six regenerated macro files per analysis. It exports the 868 macros of the main analysis with the prefix `\nUnc` and 28 displacement and comparison macros to `output/results/`. The 401 historical macros in `results/numbers_binshift.tex` serve as a fixed reference. The script checks the 373 shared names and flags changes in SNR and precision from the updated inputs and in the probe-II-end near-rod window results, which changed when the gel streak was retraced on Fig. 1.
4. The sign check independently computes the midpoint slopes for all 18 acquisitions. The final MATLAB command runs the synthetic tests, computes the field of view and compares the de-identified GRE images with the stored arrays.
5. `nbr_paired_tests.py` repeats the paired slope-variation test of the main analysis for all 6,561 combinations of shifted ROI windows and stops if the unshifted combination does not reproduce the archived test. `bin_signal_share.py` computes the share of the ROI signal that comes from the bins at 0 and ±0.9 kHz.

Compare the generated statistics text, macros and JSON with the corresponding files in `results/` and `results/uncorrected/`. Compare MAT variables after loading, since MAT headers include save times. Each run records hashes of its actual inputs. The calibration redraw log records the time and pixel differences between two renders in that session. These diagnostics can vary with rendering. Use the stored fitting times only as records of the original runs.

## Optional checks with restricted raw data

Request the raw files from the corresponding author on reasonable request. In a fresh Windows command prompt set `VSMSI_RAW_DIR` to a directory containing only the 18 main acquisitions listed in `reconstruct_all.m`. Keep all released inputs in `data/`. Run each command from the root. Use a fresh working directory when inputs or code change.

### Reconstruction of the main scans

```cmd
set VSMSI_VARIANT=uncorrected
matlab -wait -nosplash -batch "addpath code; reconstruct_all"
```

Set `corrected` instead to rebuild the maps of the sensitivity analysis. The correction multiplies each bin by a linear phase in readout k-space before the inverse transform and partial Fourier reconstruction. The shift in rows is the signed bin frequency divided by 1923.076923 Hz per pixel. The sign is 0 (no shift) for the main analysis and +1 for `corrected`. The script writes a validation copy in the working area and compares the arrays to the selected map, excluding measured fit times. It also checks the GRE arrays. Keep the archived maps in place for statistics.

### Opposite-sign control

Use a new `output/opposite` directory name for each run. The only reconstruction change is the sign (−1). This control measures sensitivity to reversing the correction. It cannot determine the scanner direction by itself.

```cmd
matlab -wait -nosplash -batch "addpath code code/supporting_analyses tests; w=fullfile(pwd,'output','opposite'); binshift_opposite(-1,w); verify_binshift_opposite(-1,w)"
```

Compare `output/opposite/numbers_binshift_opposite.tex` byte for byte with the reference. The text log records 18 slopes and the hashes of the files used in that run, including a newly timed map. Historical auxiliary summaries support this isolated run. None of its 60 macros uses SNR or repeat estimates. For known-answer checks use +1 and 0 in both calls, in separate fresh folders. For two independent −1 runs, pass both absolute folders to `verify_binshift_opposite(-1,first,replay)`.

### Receive-coil direction check

```cmd
python -I code/supporting_analyses/binshift_coil_check.py --data data --out output/results
```

The script reads the 18 raw files and the released first-echo bin images. It compares three candidate directions against the spatial pattern of receive-coil signals. See [the specification](tests/BINSHIFT_COIL_SPEC.md) for B1–B3 and descriptive checks B4–B5. This exploratory check concerns direction only. Compare the macro file exactly and the text log apart from elapsed seconds.

### Rebuild the auxiliary inputs only in a disposable copy

Keep a backup of `data/`. The next commands rebuild the inputs of the corrected variant: they replace `rev_2b_blocks_binshift.mat` and `noise_dependence_summary_binshift.mat`. Set `VSMSI_RAW2B` to the directory with the nine additional scans (MID 571 through 619 in steps of 6) and `writemy4TE2b_100_SHARE_pocs06.seq`. Set `VSMSI_REV_DIR` to a fresh working directory.

```cmd
set VSMSI_VARIANT=corrected
matlab -wait -nosplash -batch "addpath code code/supporting_analyses; rev_2b_precision; clear; rev_verify_recon"
matlab -wait -nosplash -batch "addpath code code/supporting_analyses; rev_pseudoreplica"
matlab -wait -nosplash -batch "addpath code code/supporting_analyses; rev_pseudoreplica_analysis; clear; rev_write_dependence_summary"
```

Repeat the statistics commands after rebuilding. The precision analysis uses two blocks per scan. The SNR analysis simulates 200 replicas each for PFA and Full at time point 3. The summaries of the main analysis stay frozen. Separately, `build_probe_temperatures.m` replaces `ROI_and_tempr_resolved.mat` using the 1 Hz log and writes the number of log readings used in the windows to `output/results/numbers_probe_log.tex`. The independent verification already checks all 27 windows without writing this file.

## POCS validation

`tests/test_pocsnew_reconstruction.m` and `tests/test_pocs_symmetric_indices.m` use synthetic data only. They check data consistency, symmetric-window indices and the absence of the one-pixel shift/phase ramp of the unmodified POCS implementation. `code/supporting_analyses/rev_verify_recon.m` (raw data needed) checks that the per-channel reconstruction used by the pseudo-replica simulation reproduces the stored native-grid maps. Geometry convention: `C_pfa = C_legacy + [0, 1]`, `C_full = C_legacy` (`code/analysis_geometry.m`); image reconstruction uses the standard centred FFT convention.

## Statistical interpretation

`statistics_analysis_final.m` performs per-ROI calibration, descriptive between-ROI spread (coefficient of variation) of the calibration coefficients, time-point-cluster bootstrap confidence intervals, within-series LOOCV, a paired PFA-Full difference with a cluster-bootstrap interval, and defined cross-modality agreement summaries. No F tests or power analysis are used.

`code/supporting_analyses/paired_bootstrap_tests.m` adds two-sided paired cluster-bootstrap tests for the two paired comparisons (PFA-SOS minus Full-SOS common coefficient; MIP minus SOS between-ROI CV of the per-ROI slopes, for PFA and Full), reusing the archived bootstrap draws in `statistics_results_final.mat`. The statistics, sidedness, P definition and acceptance checks were fixed before any P value was computed (`tests/PAIRED_TESTS_SPEC.md`, with a dated addendum); all three P values are reported. The script also reports rejection rates at 0.05 in simulated data with a fixed seed.

The historical comparison in `results/binshift_results.txt` records the original direction test and its raw-data checks. Its hashes describe that run before public naming and comment changes. The old sensitivity entry point stops intentionally. To inspect the earlier workflow, use a separate checkout at `5bfff8d`. The current workflow compares both analyses via `tests/comparison.py`.

- ROI-specific LOOCV (the primary metric) refits one calibration (own slope and intercept) per ROI while holding out one time point. The secondary common-coefficient LOOCV refits the model that produces the temperature maps (one common slope plus ROI intercepts) in every fold; the 95% intervals of the overall LOOCV RMSE are cluster bootstraps over whole time points (9 clusters, approximate, may be narrow).
- The overall RMSE across the four ROI-specific LOOCV RMSE values is an aggregate. It is neither a maximum error nor the error of a predictor using a common slope (see the common-coefficient LOOCV for that).
- Bootstrap resampling keeps the observations of a time point together across ROIs; it does not create independent phantom repetitions.
- Display interpolation does not turn the native-grid measurements into an independent higher-resolution data set.
- Display mask: the same rule for GRE, PFA and Full, magnitude below three times the maximum of the 10-pixel image border of the same image (RDNLS zeroes these voxels in the apparent-T2 maps; `statistics_analysis_final.m` applies the same rule to the GRE magnitude). The fixed border is not translation-invariant; this does not affect any ROI.

## Output review

Check both verification summaries, the paired-test checks and the number of exported macros. Confirm that the figures and results are under the intended variant. The main analysis and the corrected variant use the same nine time points and the same probe windows.

## Access and licensing boundaries

Raw scanner data are restricted and available from the corresponding author on reasonable request. The MIT licence in `LICENSE` covers the authors' own code and the released derived data (the `.mat` files, `results/` and the de-identified GRE DICOM files); third-party code keeps its own licences:

- `code/pocsnew.m` derives from Michael Völker's POCS implementation (BSD 2-clause), see `third_party/pocs/LICENSE.txt` and `NOTICE.md`;
- `third_party/mapVBVD/` is the Siemens reader of Philipp Ehses and contributors (MIT), see `third_party/mapVBVD/LICENSE`.
