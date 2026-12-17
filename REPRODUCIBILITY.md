# Reproducibility record

This document defines the supported reproduction paths and the evidence boundary for the 2DVSMSI phantom analysis of the accompanying paper. The reference outputs in `results/` (`statistics_results_final.txt` and `numbers*.tex`) are the numerical source of record.

## Scope of the evidence

The analysis concerns one agar phantom containing one titanium rod and one continuous cooling series. PFA, fully sampled 2DVSMSI and GRE/PRF acquisitions were collected at separate scan times during that series. The session acquired nine time points (acquisitions 1-9, numbered in acquisition order). Calibration and LOOCV use all nine, with deviations referenced to each voxel's mean over all nine (a constant reference is absorbed by the ROI intercepts, so slopes and LOOCV do not depend on it). Temperature-change maps and Bland-Altman and Deming analyses use time points 3-9, with references averaged over 3-9. Time point 1 is excluded from that comparison because its GRE scan preceded its 2DVSMSI scans by about 5 min (302 s) instead of 33-36 s; time point 2 because its GRE phase deviates from the cooling trend. Single-time-point illustrations, SNR and display thresholds use time point 3; the GRE magnitude image (series 0016) is from time point 2 because no other GRE magnitude image was stored.

GRE PRF conversion: the phase series is the scanner's phase-difference image of the dual-echo `gre_field_mapping` scan (echoes at 5.00 and 7.46 ms, DICOM EchoNumber 2), so the effective echo-time difference is 2.46 ms. It is defined once in `code/gre_params.m` and used by all PRF code. B0 is the DICOM ImagingFrequency (123.251054 MHz) divided by the proton gamma-bar (42.577478 MHz/T), i.e. 2.8947 T, not the nominal 3 T.

The probe arrays used by the analysis are the mean of the 1 Hz fluoroptic log (`data/probe_log_20250425.csv`) over each scan's data-acquisition window (PFA/Full: first to last ADC time stamp, dummy scans excluded; GRE: DICOM AcquisitionTime + 25.4 s, the DICOM SliceMeasurementDuration; the protocol's total scan time of 27 s includes preparation and is not the data window), with the measured 51 s thermometer-versus-scanner clock offset corrected, computed by `code/build_probe_temperatures.m`. Probe temperatures span 36.8-44.9 C over about 65 min.

Four ROIs were positioned adjacent to the fluoroptic probes on the native grid of each modality. Calibration and LOOCV use these observations from the same series. They quantify internal calibration behaviour and held-out-time-point prediction within that series; they are not independent external validation. No repeat heating experiment, tissue cohort, in-vivo experiment or external test set is included.

## Software environment

The paper analysis was run with MATLAB R2023a, using the Statistics and Machine Learning Toolbox and the Image Processing Toolbox. Python 3.12 (numpy, scipy, h5py; `tests/requirements.txt`) is used for the independent verification. The Pulseq MATLAB toolbox is needed only for `sequence/` and `rev_readout_fov.m`; its `+mr` package is bundled in `third_party/pulseq/matlab`, and the two scanned `.seq` files are in `sequence/`. Record `version` and `ver` with a reproduction attempt; binary-identical output across environments is not assumed.

## Directory configuration

`code/project_paths.m` is the only place where paths are resolved.

- `p.root` is the repository root; `p.code` is `code/`; `p.data` is `data/`; `p.mapvbvd` is `third_party/mapVBVD/`.
- `VSMSI_RAW_DIR` optionally points to the folder with the raw Siemens `.dat` files; otherwise `data/` is used. The GRE DICOM files are always read from `data/`.
- Regenerated files go to `p.output` (`output/`, git-ignored, or `VSMSI_OUTPUT_DIR`): figures in `output/figures`, numbers and statistics in `output/results`, working files of the supporting analyses in `output/supporting` (or `VSMSI_REV_DIR`).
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
- `noise_dependence_summary.mat`: pseudo-replica SNR (`snr_replica`, `n_replicas`), written by `code/supporting_analyses/rev_write_dependence_summary.m`;
- `rev_2b_blocks.mat`: the single-measurement PFA precision: ROI-mean apparent T2 and probe temperature of the two back-to-back PFA blocks of the nine 2025-04-25 "2b" scans (MID00571-MID00619), written by `code/supporting_analyses/rev_2b_precision.m` from the raw 2b files (not in the repository). If it is missing, `statistics_analysis_final.m` warns and writes NaN for the 2b macros.
- `binshift_bins_echo1.mat` and `T2MAP_and_img4i_native100_binshift.mat`: uncorrected per-bin images (first centre echo) and the maps reconstructed with the per-bin readout shift corrected, written from the raw data by `code/supporting_analyses/binshift_sensitivity.m` (only if absent; with raw data the script checks that it reproduces them exactly).

`ROI_and_tempr_resolved.mat` is the authoritative ROI/temperature input for `statistics_analysis_final.m`.

## Supported pipeline

### A. Full rebuild (needs the raw `.dat` files)

```matlab
addpath code
run code/reconstruct_all.m                 % rewrites data/T2MAP_and_img4i_native100.mat and data/phaseMAPr_and_magmap.mat
run code/statistics_analysis_final.m
run code/paper_figure.m
```

```text
raw 2DVSMSI k-space
  -> mapVBVD -> dataprocessing / dataSOS -> POCS (PFA only, pocsnew.m)
  -> RDNLS apparent-T2 fitting -> T2MAP_and_img4i_native100.mat

GRE DICOM -> phaseMAPr_and_magmap.mat

probe_log_20250425.csv (51 s clock offset corrected) + scan time stamps
  -> build_probe_temperatures.m -> ROI_and_tempr_resolved.mat (temp1, temp3, temprp1)

raw 2b PFA k-space (MID00571-MID00619, two back-to-back blocks per file) + probe_log_20250425.csv
  -> code/supporting_analyses/rev_2b_precision.m -> data/rev_2b_blocks.mat

derived maps + ROI_and_tempr_resolved.mat + YX.mat + noise_dependence_summary.mat + rev_2b_blocks.mat
  -> statistics_analysis_final.m -> output/figures/*.png, output/results/statistics_results_final.txt/.mat, numbers.tex
```

### B. Analysis from the derived data (no raw data)

```matlab
addpath code
run code/statistics_analysis_final.m
run code/supporting_analyses/rev_gre_timepoint_residual.m
run code/supporting_analyses/rev_gre_calibration_sensitivity.m
run code/supporting_analyses/rev_roi_position_sensitivity.m
run code/supporting_analyses/paired_bootstrap_tests.m
run code/supporting_analyses/binshift_sensitivity.m
run code/paper_figure.m
```

```bash
py -3.12 -I tests/verify_statistics.py
py -3.12 -I tests/verify_binshift_sign.py --results output/results
```

This checks the statistical calculations and figure generation; it does not test raw-data decoding or reconstruction. Run the MATLAB scripts sequentially. The regenerated `output/results/numbers*.tex` and `statistics_results_final.txt` are compared with `results/`. `numbers_snr.tex` is produced only from the raw-data pseudo-replica run (`rev_pseudoreplica.m`, `rev_pseudoreplica_analysis.m`, `rev_write_dependence_summary.m`); its reference copy is in `results/`. Likewise `data/rev_2b_blocks.mat` is produced only from the raw 2b files (`code/supporting_analyses/rev_2b_precision.m`, raw files in `data/` or `VSMSI_RAW_DIR`); the committed copy is what the analysis reads.

Pseudo-replica SNR configuration (independent full re-runs from the raw k-space data reproduced all four SNR values exactly: on 2026-11-10 with the earlier 210 PFA / 200 Full replicas, and on 2026-11-13 with the current 200 / 200 replicas): time point 3 (PFA MID00582, Full MID00584); 200 replicas per variant, in chunks of 100/100 with seeds 20261313/20261314 (PFA) and 20262313/20262314 (Full) (MATLAB twister); `rev_pseudoreplica_analysis.m` uses the first `PR_NR_MAX` = 200 replicas of each variant (an extra 10-replica PFA chunk, seed 20261315, is ignored if present); noise covariance from the three lowest-energy frequency bins [3 8 9] of the raw Full data. The full chain takes about one hour on a 6-core laptop.

### C. Figure and table map

See the table in `README.md`. Every result number in the paper is a LaTeX macro generated by the code: `statistics_analysis_final.m` writes `numbers.tex`, and the supporting scripts write `numbers_snr.tex`, `numbers_gre_residual.tex`, `numbers_gre_sensitivity.tex` and `numbers_roi_position.tex` (included by `numbers.tex`). `paired_bootstrap_tests.m` writes `numbers_paired_tests.tex` and `paired_tests_results.txt`, and `binshift_sensitivity.m` writes `numbers_binshift.tex` and `binshift_results.txt`; `numbers.tex` does not include them.

## POCS validation

`tests/test_pocsnew_reconstruction.m` and `tests/test_pocs_symmetric_indices.m` use synthetic data only. They check data consistency, symmetric-window indices and the absence of the one-pixel shift/phase ramp of the unmodified POCS implementation. `code/supporting_analyses/rev_verify_recon.m` (raw data needed) checks that the per-channel reconstruction used by the pseudo-replica simulation reproduces the stored native-grid maps. Geometry convention: `C_pfa = C_legacy + [0, 1]`, `C_full = C_legacy` (`code/analysis_geometry.m`); image reconstruction uses the standard centred FFT convention.

## Statistical interpretation

`statistics_analysis_final.m` performs per-ROI calibration, descriptive between-ROI spread (coefficient of variation) of the calibration coefficients, time-point-cluster bootstrap confidence intervals, within-series LOOCV, a paired PFA-Full difference with a cluster-bootstrap interval, and defined cross-modality agreement summaries. No F tests or power analysis are used.

`code/supporting_analyses/paired_bootstrap_tests.m` adds two-sided paired cluster-bootstrap tests for the two paired comparisons (PFA-SOS minus Full-SOS common coefficient; MIP minus SOS between-ROI CV of the per-ROI slopes, for PFA and Full), reusing the archived bootstrap draws in `statistics_results_final.mat`. The statistics, sidedness, P definition and acceptance checks were fixed before any P value was computed (`tests/PAIRED_TESTS_SPEC.md`, with a dated addendum); all three P values are reported. The script also reports rejection rates at 0.05 in simulated data with a fixed seed.

`code/supporting_analyses/binshift_sensitivity.m` is a sensitivity analysis of the reconstruction (specification `tests/BINSHIFT_SPEC.md`). The acquisition does not demodulate each of the 12 frequency bins at its centre frequency, so the content of a bin is displaced along the readout by f/1923.08 Hz pixels (up to 2.8 pixels). The script determines the sign of the displacement with a pre-specified test (centroids of the off-resonant signal at the two ends of the rod; it stops without corrected numbers if the test is undetermined), then runs the unchanged `statistics_analysis_final.m` and `paired_bootstrap_tests.m` on the corrected maps in a temporary copy with all outputs redirected, and checks that runs on the uncorrected maps reproduce `results/numbers.tex` and `results/numbers_paired_tests.tex`. Without the raw `.dat` files (the normal case here) it says so and reads the corrected maps from `data/T2MAP_and_img4i_native100_binshift.mat`; with them it repeats the reconstruction and checks that the uncorrected maps equal `data/T2MAP_and_img4i_native100.mat` exactly. It takes about 7 min without raw data (measured 2026-12-17 on a 6-core laptop). `tests/verify_binshift_sign.py` recomputes the sign test independently in Python.

- ROI-specific LOOCV (the primary metric) refits one calibration (own slope and intercept) per ROI while holding out one time point. The secondary common-coefficient LOOCV refits the model that produces the temperature maps (one common slope plus ROI intercepts) in every fold; the 95% intervals of the overall LOOCV RMSE are cluster bootstraps over whole time points (9 clusters, approximate, may be narrow).
- The overall RMSE across the four ROI-specific LOOCV RMSE values is an aggregate. It is neither a maximum error nor the error of a predictor using a common slope (see the common-coefficient LOOCV for that).
- Bootstrap resampling keeps the observations of a time point together across ROIs; it does not create independent phantom repetitions.
- Display interpolation does not turn the native-grid measurements into an independent higher-resolution data set.
- Display mask: the same rule for GRE, PFA and Full, magnitude below three times the maximum of the 10-pixel image border of the same image (RDNLS zeroes these voxels in the apparent-T2 maps; `statistics_analysis_final.m` applies the same rule to the GRE magnitude). The fixed border is not translation-invariant; this does not affect any ROI.

## Scripts that overwrite derived files

Four scripts write into `data/` in place; keep a copy of `data/` before rerunning them:

- `code/build_probe_temperatures.m` overwrites `data/ROI_and_tempr_resolved.mat` (probe arrays, scan times, window statistics; the hand-recorded arrays are kept as `*_manual`).
- `code/supporting_analyses/rev_write_dependence_summary.m` overwrites `data/noise_dependence_summary.mat` and `numbers_snr.tex`; run it only after the pseudo-replica scripts (raw data needed).
- `code/supporting_analyses/rev_2b_precision.m` overwrites `data/rev_2b_blocks.mat` (two back-to-back PFA blocks of the nine 2b scans, reconstructed with the paper pipeline; probe temperature per block from the 1 Hz log with the 51 s offset). It needs the raw files `meas_MID00571_*.dat` ... `meas_MID00619_*.dat` in `data/` or in `VSMSI_RAW_DIR` and stops with an error naming the missing file otherwise; with the 1b file `meas_MID00570_*.dat` present it first checks that its reader and pipeline reproduce the committed PFA map of time point 1.
- `code/reconstruct_all.m` overwrites `data/T2MAP_and_img4i_native100.mat` (Part A, needs raw .dat files) and `data/phaseMAPr_and_magmap.mat` (Part B, needs only the phase DICOM files in `data/`; set the environment variable `VSMSI_PART_B_ONLY=1` to skip Part A). Part B uses the fixed DICOM rescale (RescaleSlope 2, RescaleIntercept -4096, phase = value/4096*pi), read and asserted per file.

## Output review checklist

After any reconstruction, ROI, temperature-array or statistics change:

- `output/results/statistics_results_final.txt/.mat` and `numbers*.tex` were regenerated;
- `py -3.12 -I tests/verify_statistics.py` passes (194 independently recomputed + 15 consistency checks);
- figures were regenerated;
- probe temperatures are the 1 Hz log means over each scan's acquisition window with the 51 s offset corrected;
- no claim describes within-series LOOCV as independent validation.

## Access and licensing boundaries

Raw scanner data are restricted and available from the corresponding author on reasonable request. The MIT licence in `LICENSE` covers the authors' own code and the released derived data (the `.mat` files, `results/` and the de-identified GRE DICOM files); third-party code keeps its own licences:

- `code/pocsnew.m` derives from Michael Völker's POCS implementation (BSD 2-clause), see `third_party/pocs/LICENSE.txt` and `NOTICE.md`;
- `third_party/mapVBVD/` is the Siemens reader of Philipp Ehses and contributors (MIT), see `third_party/mapVBVD/LICENSE`.
