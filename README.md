# 2DVSMSI thermometry near a titanium rod: analysis code and derived data

The main analysis leaves the readout displacement of each frequency bin uncorrected, because its direction was inferred from images and not verified by a dedicated acquisition. Correction in the inferred direction and in the opposite direction are sensitivity analyses. For example, the overall error across four separately calibrated regions is 0.64 °C for partial Fourier with sum-of-squares combination (PFA-SOS) in the main analysis, 0.62 °C with correction in the inferred direction and 0.66 °C in the opposite direction. Run `paper_results` from the derived data to regenerate the statistics and figures.

This repository accompanies the study described in

> S. Li, F. Wang, S. Gao, "T2-Sensitive Multispectral Magnetic Resonance Thermometry Near a Titanium Implant with Sub-Minute View-Sharing Acquisition: A Phantom Feasibility Study," preprint, arXiv:2612.10257, 2026 (https://arxiv.org/abs/2612.10257).

Version 1 of the preprint also reports the analysis without displacement correction, which is the `uncorrected` variant here (reference outputs in `results/uncorrected/`).

| Analysis | `VSMSI_VARIANT` | Reference outputs |
|---|---|---|
| Main analysis, no displacement correction | `uncorrected` (default) | `results/uncorrected/` |
| Sensitivity analysis, correction in the inferred direction | `corrected` | `results/` |
| Sensitivity analysis, correction in the opposite direction | separate script, raw data needed | `results/numbers_binshift_opposite.tex` |

The study is a phantom proof of concept: one agar phantom with one titanium rod and one continuous cooling series, nine time points. Apparent-T2 maps from partial-Fourier (PFA, POCS) and fully sampled two-dimensional view-shared multispectral imaging (2DVSMSI) are calibrated against fluoroptic probe temperatures and compared with gradient-echo (GRE) proton-resonance-frequency (PRF) thermometry. Calibration and leave-one-out cross-validation (LOOCV) are within the same series; they are not independent external validation.

This repository contains only what is needed to reproduce the reported results: no manuscript sources and no figures. Figures are regenerated into a git-ignored folder.

## Which inputs do I need?

The raw Siemens k-space files (`meas_MID*.dat`, about 1.5 GB for the main scans) are available from the corresponding author on reasonable request. The repository contains derived data and de-identified GRE images.

| Task | Inputs beyond this repository |
|---|---|
| Both analyses, including calibration, leave-one-out errors, signal-to-noise ratio (SNR) from stored summaries, paired tests, region of interest (ROI) positions and figures | None |
| Independent statistics and midpoint checks, synthetic reconstruction tests, sequence field of view and GRE import check | None |
| Reconstruct the main scans, repeat with the opposite correction or check displacement direction using receive coils | 18 main acquisitions in `data/` or `VSMSI_RAW_DIR` |
| Rebuild the SNR summary | Main acquisitions for the noise model and simulations |
| Rebuild the repeated-block summary | Nine additional 2b files and their sequence in `VSMSI_RAW2B`. Keep the main files available for the reconstruction check. |

## Requirements

- MATLAB R2023a (used for the paper) with the Statistics and Machine Learning Toolbox and the Image Processing Toolbox. Other releases are untested; record the output of `ver` with a reproduction attempt.
- Python 3.12 with `pip install -r tests/requirements.txt` (numpy, scipy, h5py) for the independent verification.
- Pulseq MATLAB toolbox (https://github.com/pulseq/pulseq), only to run the scripts in `sequence/` or `code/supporting_analyses/rev_readout_fov.m`. Its `+mr` package (file format v1.4), copied from the local copy used to write the scanned sequences, is bundled in `third_party/pulseq/matlab`; add that folder to the MATLAB path before running `sequence/`.

## Quick start

Run from the repository root in a fresh MATLAB session with a display.

```matlab
addpath code
paper_results
```

The default is `uncorrected`, the main analysis. For the sensitivity analysis with correction in the inferred direction, start a new session at the root and run `setenv('VSMSI_VARIANT','corrected')` before the same commands. [Reproduction instructions](REPRODUCIBILITY.md#run-both-analyses-from-derived-data) give the full command sequence, including checks and macro export.

The main analysis writes to `output/results/uncorrected/` and `output/figures/uncorrected/`; the corrected variant writes to `output/results/` and `output/figures/`. The reference outputs in `results/` stay intact. The historical bin-shift comparison is frozen. Its midpoint test compares the positions of signal at the two rod ends across frequency bins. The opposite-sign control reverses the correction before reconstruction. The exploratory coil check uses the spatial pattern of individual receive channels to assess direction. It does not establish an exact shift magnitude.

## Reproducing the paper

`numbers.tex` includes SNR, GRE and ROI-position macros. The paired tests, comparison of the two variants, displacement constants and supplementary controls have separate files. For the main analysis, the per-variant files in the table are in the `uncorrected/` subfolder of `output/results/` and `output/figures/`.

| Paper item | Produced by | Output |
|---|---|---|
| Fig. 3 (A-C), Fig. S5 | `code/paper_figure.m` | `output/figures/` `GRE`, `BVSMSI`, `AVSMSI`, `MIP`, `SOS` (.png and .pdf) |
| Fig. 4, Fig. S1 | `statistics_analysis_final.m`, then `calibration_figures.m` | `Fig4_calibration_SOS.png`, `FigS1_calibration_MIP.png` |
| Fig. 5, Fig. S2 | `statistics_analysis_final.m` | `Fig5_dT_maps.png`, `FigS2_absolute_T_maps.png` |
| Fig. S3 | `statistics_analysis_final.m` | `FigS3_bland_altman.png` |
| Fig. S4 | `statistics_analysis_final.m` | `prfmap.png`, `dt2mapB.png`, `dt2mapA.png` |
| Table 1, supplementary tables, statistics in the text | `statistics_analysis_final.m` | `statistics_results_final.txt`, `numbers.tex` |
| GRE time-point residual, GRE sensitivity | `rev_gre_timepoint_residual.m`, `rev_gre_calibration_sensitivity.m` | `numbers_gre_residual.tex`, `numbers_gre_sensitivity.tex` |
| ROI-to-rod distances, ROI offsets, near-rod ROI position sensitivity, GRE at the 2DVSMSI ROI II positions | `rev_roi_position_sensitivity.m` (photo marks and crack: `data/probe_marks_photo.csv`) | `numbers_roi_position.tex` |
| Paired tests: PFA minus Full common coefficient, MIP minus SOS between-ROI slope CV (P values, 95% intervals, simulated rejection rates) | `paired_bootstrap_tests.m` (specification: `tests/PAIRED_TESTS_SPEC.md`) | `paired_tests_results.txt`, `numbers_paired_tests.tex` |
| Paired slope-variation test repeated for every combination of shifted ROI windows (main analysis) | `nbr_paired_tests.py` after the main run | `numbers_nbr_tests.tex`, `nbr_paired_tests_results.txt` |
| Bootstrap draws attempted, skipped and retained for the Deming slopes | `statistics_analysis_final.m` | `numbers_deming_draws.tex` |
| Probe-log readings used and expected in the acquisition windows | `build_probe_temperatures.m` | `output/results/numbers_probe_log.tex` |
| Share of the ROI signal from the bins within ±0.9 kHz | `bin_signal_share.py` | `output/results/numbers_binshift_share.tex` |
| Comparison of the two variants and displacement constants, including the midpoint test | `tests/comparison.py` after both runs | `output/results/numbers_uncorrected.tex`, `numbers_binshift_meta.tex` |
| Opposite correction | `binshift_opposite.m`, `tests/verify_binshift_opposite.m` | `numbers_binshift_opposite.tex`, `binshift_opposite_results.txt` |
| Receive-coil direction | `binshift_coil_check.py`, specification in `tests/BINSHIFT_COIL_SPEC.md` | `numbers_binshift_coil.tex`, `binshift_coil_results.txt` |
| SNR and single-measurement precision | `statistics_analysis_final.m` reads the selected noise and repeated-block summaries | `numbers_snr.tex`, `numbers.tex` |
| Readout field of view (265.8 mm) | `rev_readout_fov.m` with bundled Pulseq | console and `output/supporting/uncorrected/readout_fov.mat` |
| Fig. 1 (photograph), Fig. 2 (drawing) | not code outputs | not included |

Analysis conventions in brief: nine time points; calibration and LOOCV use all nine; temperature-change maps and Bland-Altman analyses use time points 3-9; uncertainty is descriptive (coefficient of variation) with cluster-bootstrap confidence intervals, including intervals of the overall LOOCV RMSE; the primary LOOCV calibrates each ROI separately and a secondary common-coefficient LOOCV (the model used for the maps) is also reported; the PFA-Full difference is a paired comparison; B0 for the PRF conversion comes from the DICOM header (ImagingFrequency 123.251054 MHz); the GRE echo-time difference is 2.46 ms (`code/gre_params.m`). See `REPRODUCIBILITY.md`.

## Repository layout

| Path | Content |
|---|---|
| `code/` | Reconstruction (`reconstruct_all.m`, `MAP.m`, `dataprocessing.m`, `dataSOS.m`, `pocsnew.m`, `RDNLS.m`), probe temperatures (`build_probe_temperatures.m`), PRF (`PRFreconnew.m`, `gre_params.m`), calibration (`tempfitT2old.m`), `analysis_geometry.m`, `statistics_analysis_final.m`, `paper_figure.m`, `project_paths.m`, `analysis_variant.m` (inputs and output paths) |
| `code/supporting_analyses/` | Scripts that produce reported numbers: GRE residual and sensitivity, paired bootstrap tests, tests over shifted ROI windows, signal share of the central bins, opposite-sign and coil checks, pseudo-replica SNR, reconstruction check, readout FOV |
| `sequence/` | Pulseq writers of the two 2DVSMSI protocols (`writemy4TE1b_100_SHARE_full.m`, `write4TE1b_100_SHARE_pocs.m`) and the two scanned `.seq` files (`writemy4TE1b_100_SHARE_full.seq`, `writemy4TE1b_100_SHARE_pocs06.seq`) |
| `data/` | Derived inputs and GRE DICOM files (see below) |
| `results/` | Reference outputs of the paper |
| `tests/` | `verify_statistics.py`, MATLAB POCS tests, `requirements.txt`, `PAIRED_TESTS_SPEC.md` (specification of the paired tests), `verify_binshift_sign.py` and `BINSHIFT_SPEC.md` (bin-shift sign test and its specification) |
| `third_party/` | `mapVBVD/` (MIT), `pocs/` (BSD 2-clause original and a notice on the modified `pocsnew.m`) and `pulseq/` (MIT; the `+mr` package of the Pulseq MATLAB toolbox) |

## Data

| File | Content |
|---|---|
| `T2MAP_and_img4i_native100.mat` | native 100x100 2DVSMSI magnitude images and apparent-T2 maps (PFA and Full, SOS and MIP, nine time points) |
| `T2MAP_and_img4i_native100_binshift_opposite.mat` | opposite-sign control only |
| `noise_dependence_summary_binshift.mat`, `rev_2b_blocks_binshift.mat` | SNR and repeated-block inputs of the corrected variant. The unsuffixed files below belong to the main analysis. |
| `phaseMAPr_and_magmap.mat` | GRE phase (nine time points, rad) and the single stored GRE magnitude image (time point 2) |
| `ROI_and_tempr_resolved.mat` | ROI coordinates, oil-reference ROIs and probe-temperature arrays (`temp1` PFA, `temp3` Full, `temprp1` GRE) |
| `YX.mat` | rod geometry and oil-region display mask |
| `noise_dependence_summary.mat` | pseudo-replica SNR (`snr_replica`, `n_replicas`) |
| `rev_2b_blocks.mat` | ROI-mean apparent T2 and probe temperatures of the two back-to-back PFA blocks of the nine 2b scans (single-measurement precision) |
| `binshift_bins_echo1.mat` | uncorrected magnitude image of each of the 12 frequency bins (coil sum of squares, first centre echo, single precision; nine time points, PFA and Full), input of the bin-shift sign test |
| `T2MAP_and_img4i_native100_binshift.mat` | as `T2MAP_and_img4i_native100.mat`, reconstructed with the per-bin readout shift corrected (`binshift_s` = sign used) |
| `probe_log_20250425.csv` | 1 Hz fluoroptic log (four channels) of the session |
| `GRE_series00NN_phase.IMA`, `GRE_series0016_magnitude.IMA` | GRE DICOM files (series 0015, 0017, ..., 0031 = acquisitions 1-9, phase-difference images; series 0016 = magnitude, echo 1). De-identified (details below the table). Pixel data, echo times, imaging frequency and acquisition times are unchanged. |


De-identification of the GRE DICOM files: Patient's Name and ID were replaced by PHANTOM and PHANTOM01; birth date, sex, age, size, weight, institution name and address, department, station name, referring and performing physician, accession number and device serial number were emptied; study, procedure-step and series/protocol descriptions were replaced by neutral text (PHANTOM_PULSEQ, gre_field_mapping); the two Siemens CSA header blobs (0029,1010) and (0029,1020) were removed. Other Siemens private elements (acquisition parameters, matrix/FoV/coil text and two private copies of the study date) were kept, and so were all acquisition dates and times, because the code and the paper use them to synchronise the GRE scans with the probe log; this is a phantom scan, but the files are not claimed to meet a formal anonymisation profile. Class-type UIDs (SOP Class, Referenced SOP Class, Media Storage SOP Class, Transfer Syntax, Implementation Class) are unchanged; instance and identity UIDs (study, series, SOP instance, frame of reference, referenced SOP instances) were regenerated with one fixed mapping, so references inside and between files stay consistent. Pixel data, echo times, imaging frequency, pixel bandwidth and rescale values are identical to the originals.

## Third-party code

`third_party/mapVBVD/` (Philipp Ehses and contributors, MIT licence, https://github.com/pehses/mapVBVD) reads Siemens twix files. `third_party/pulseq/` (Pulseq authors listed in its `AUTHORS`, MIT licence, https://github.com/pulseq/pulseq) provides the `+mr` package used by `sequence/` and `rev_readout_fov.m`. `code/pocsnew.m` derives from Michael Völker's POCS implementation (BSD 2-clause); see `third_party/pocs/`. The MIT licence in `LICENSE` covers the authors' own code and the released derived data (the `.mat` files, `results/` and the de-identified GRE DICOM files); third-party code keeps its own licences.

## Use of generative AI

Parts of the code were developed with the assistance of generative AI tools (Anthropic Claude Code; OpenAI ChatGPT/Codex) and were reviewed by the authors.

## Contact

Corresponding author: Song Gao, gaoss@pku.edu.cn.
