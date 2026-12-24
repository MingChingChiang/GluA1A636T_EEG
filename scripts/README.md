# Analysis scripts — Gria1-A636T mouse EEG

All scripts are plain MATLAB scripts (no user-defined functions). Open any of
them in MATLAB and press **Run**; every path is resolved relative to the
`scripts` folder, so the whole project folder can be copied to another computer.

## Requirements
- MATLAB R2024b (tested), Statistics and Machine Learning Toolbox, Signal Processing Toolbox, Image Processing Toolbox (`bwconncomp`, for the time-frequency cluster test)
- Open Ephys analysis-tools (`load_open_ephys_data_faster.m`) for the two scripts that read the raw
  stimulus-free recordings, found the same way as EEGLAB (`<project>/toolboxes/analysis-tools*`)
- EEGLAB 2020.0 (only `S1_extract_ERP_features.m` uses `newtimef.m`, for the [3 0.5] ERSP/ITC that is now a sensitivity setting; the primary C15 time-frequency data come from `S1b_TF_rerun.m`).
  Either have EEGLAB on the MATLAB path or copy an EEGLAB folder to
  `<project>/toolboxes/eeglab*` — `config_project.m` finds it automatically.

## Run order

Script file names keep the figure numbers of an earlier draft; the last column
gives the figure or table each script feeds after the 2026-12-19 revision
for Neurobiology of Disease (the earlier number follows in brackets where it
changed). The final layout is assembled from the panel files by
`Gemini_playground/compose_figure_NBD.py` (outside this repository) at the
journal's full page width of 190 mm, into
`Gemini_playground/Composed_Figures_NBD/`. The aperiodic (1/f) panels were
removed from the manuscript in that revision and are no longer exported. Each figure script also writes every subplot on its own as
`.svg` + `.png` into `Figures/<figure>/`, named by the final figure number and panel letter (for example `Figures/Fig2/Fig2a1.svg`; earlier versions are in `Figures/archive/<manuscript version>/`),
for layout in Inkscape, and first moves earlier outputs to
`Figures/<figure>/archive/<timestamp>/`.

**Statistics and plotting are separate scripts (2026-12-19).** Each figure
has a statistics script (the name in the table below) that computes every
number, writes the tables to `Results/` and saves what the figure needs to
`Results/derived/plotdata_<figure>.mat`, and a plotting script with the same
name plus `_plot` (for example `Fig2_AEP_VEP_plot.m`) that only draws and
exports the panels, in seconds. Run the statistics script once, then the
plotting script as often as the style changes. No script writes a MATLAB
whole-figure file any more, and no window opens: the composed figures come
from the Python composer above.

Every statistics table carries what the journal (Neurobiology of Disease)
asks for, added as extra columns after the earlier ones: the t value, its
degrees of freedom (`df`, the df behind the reported p), and the number of
animals and sessions per genotype (`nAnimals_WT`, `nAnimals_Het`,
`nSessions_WT`, `nSessions_Het`; the pre/post tables give the sessions per
block). The cluster-permutation tables give the cluster mass, the permutation
p and the number of permutations. `Results/*_sample_size.csv` gives the
number of animals and sessions per genotype and the range of sessions each
animal contributed.

| Step | Script | Purpose | Manuscript | Runtime |
|---|---|---|---|---|
| 0 | `S0_build_session_table.m` | session / animal / cohort table | - | seconds |
| 1 | `S1_extract_ERP_features.m` | reads the 14 GB of single trials once; ERP, components, ERSP/ITC | - | ~75 min |
| 1b | `S2_extract_connectivity_spectra.m` | reads the trials again for per-frequency wPLI (needed by the cluster test) | - | ~25 min |
| 2 | `Fig2_AEP_VEP.m` | evoked-potential traces, fixed-window mean potentials (the primary evoked measure) and peak components | Fig. 3 | ~1 min |
| 2b | `Fig2b_ERP_window_means.m` | standalone window-mean statistics, including the confirmatory Holm family | Table 1 | seconds |
| 3 | `Fig3_ERSP_ITC.m` | time-frequency maps with cluster outlines, band x area summaries, early-window gamma ITC (primary wavelet setting C15; C30 and the EEGLAB [3 0.5] setting as sensitivity analyses; set `tfSource` to the same value before the statistics and the `_plot` script) | Fig. 4 (ERSP), Fig. 5 (ITC): a time-frequency maps, b band x area box plots, c band x area t maps; Fig. 5 d, e early-window gamma ITC (panels in `Figures/Fig4` and `Figures/Fig5`, named by the final letters) | ~2 min |
| 3b | `Fig3b_early_gamma_ITC.m` | early-window gamma ITC statistics with raw-ITC estimates and 95% CI, on the C15 wavelet setting (read from `S1b_TF_rerun.m` output) | Table 2 | seconds |
| 4 | `Fig4_connectivity.m` | wPLI area matrices and network views + cluster permutation test | Fig. S3 (area matrices: a sound, b light, c between stimuli; was Fig. 6 and S3) | ~70 min first run, seconds after; `_plot` seconds |
| 4b | `Fig4_make_composite.m` | assembles the connectivity composites (superseded by the single-panel export) | Fig. S3 | seconds |
| 5 | `Fig5_basal_PSD.m` | post-stimulation resting spectra of all animals + basal features | Fig. S1 (was Fig. 6) | seconds |
| 5a | `Fig5pre_prestim_basal_PSD.m` | pre-stimulus resting spectra (from the raw recordings) | Fig. 2a-c | minutes |
| 5b | `Fig5prepost_paired_PSD.m` | same-day pre- vs post-stimulation comparison | Fig. 2d-f | minutes |
| 6 | `Fig6_LASSO_classification.m` | stimulus-free classifier, 30 repeated inner splits (needs 2 and 5) | not reported (removed from the manuscript in v11; was Fig. 7a-c) | ~15 min |
| 6b | `Fig6b_LASSO_windowmean.m` | feature-set comparison: spectra alone, + window means, + peaks (needs 2b and 5) | not reported (was Fig. 7d-f) | ~20 min |
| 7 | `Fig1_design_overview.m` | experimental design (needs outputs of 1); the article figure was finished by hand (montage drawing, histology, rig photo) | Fig. 1 | seconds |
| S | `FigS4_peak_censoring.m` | peak latencies of every component and the P2 window-edge censoring | Fig. S2 (was S1) | seconds |
| 9 | `S9_export_source_data.m` | run last: per-session values behind every statistical panel (Excel, one sheet per panel) and animal means for GraphPad Prism, into `Results/SourceData/`, named by the current figure numbers; refits every model and stops unless the published statistics are reproduced | Source Data | ~1 min |

Analyses run for the paper but not reported as figures (quality control,
cohort effects, effect size and ICC, connectivity estimator): `FigS1_QC.m`,
`FigS2_cohort.m`, `FigS3_effectsize_ICC.m`, `FigS3b_ICC_windowmean_earlyITC.m`,
`FigS5_connectivity_estimator.m`, `band_sensitivity.m`.

`config_project.m` holds every shared setting (paths, channel map, bands,
colours, ERP component windows) and is executed by each script.

Outputs: `Figures/<figure>/*.png` + `*.svg` (single panels), `Results/*.csv` (statistics tables),
`Results/derived/*.mat` (intermediate data).

Two scripts cache their slowest step in `Results/derived/`: `Fig4_connectivity.m`
(the 20000-shuffle permutation test) and `Fig6_LASSO_classification.m` (the
cross-validation). Delete the corresponding `.mat` file to force a full re-run.

## Analysis notes

**Line-noise notch in the resting spectra.** The spectrum panels draw the
notch-filtered spectra, so 60 Hz appears as a narrow dip. Band power uses the unfiltered spectra with 55-65 Hz excluded, because the notch
pushes power below its true value inside the stop band.

**Frequency bands.** `config_project.m` defines

```matlab
bandEdges = [1 4; 5 8; 9 12; 14 30; 31 55; 65 100];   % both ends inclusive
```

which is non-overlapping, with small unassigned gaps between bands and the
55-65 Hz line-noise exclusion. The article gives the bands in this form.
`band_sensitivity.m` repeats the resting-spectra statistics with the contiguous
(1-4, 4-8, ...) and half-open conventions; only theta is sensitive to where
its lower edge sits, because power falls steeply between 4 and 5 Hz.

## Final NBD figure-to-script mapping

Authoritative mapping between the final Neurobiology of Disease figures and the
scripts (script file names keep the numbers of an earlier draft; see the run
order table above).

| Final figure | Statistics script | Plotting script | Panels |
|---|---|---|---|
| Fig. 1 | `Fig1_design_overview.m` (finished by hand: montage, histology, rig photo) | same script | design overview |
| Fig. 2a-c | `Fig5pre_prestim_basal_PSD.m` | `Fig5pre_prestim_basal_PSD_plot.m` | pre-stimulus resting PSD |
| Fig. 2d-f | `Fig5prepost_paired_PSD.m` | `Fig5prepost_paired_PSD_plot.m` | same-day pre vs post PSD |
| Fig. 3 | `Fig2_AEP_VEP.m` (traces, window means, peaks); `Fig2b_ERP_window_means.m` (Table 1, Holm family) | `Fig2_AEP_VEP_plot.m` | AEP / VEP |
| Fig. 4a-c (ERSP) | `Fig3_ERSP_ITC.m` | `Fig3_ERSP_ITC_plot.m` | a map, b band box plots, c band x area t map |
| Fig. 5a-e (ITC) | `Fig3_ERSP_ITC.m`; `Fig3b_early_gamma_ITC.m` (Table 2) | `Fig3_ERSP_ITC_plot.m` | a map, b box plots, c t map, d-e early-window gamma ITC |
| Fig. S1 | `Fig5_basal_PSD.m` | `Fig5_basal_PSD_plot.m` | post-stimulation resting PSD |
| Fig. S2 | `FigS4_peak_censoring.m` | same script | peak latencies / P2 censoring |
| Fig. S3 | `Fig4_connectivity.m` | `Fig4_connectivity_plot.m` | wPLI area matrices |

## Sample size and animal identifiers

- **Animal-ID mapping.** `WT098` and `WT143` in the raw file names belong to the
  **Het** group (`Raw_Data_List.txt` lists them as Het098 / Het143). The genotype is
  taken from the folder, not from the file name, in `Fig5pre_prestim_basal_PSD.m`;
  this is reflected in `Fig5pre_QC_per_session.csv`.
- **Total animals.** 26 unique mice: 13 WT and 13 Het. The 2021 cohort has 7 WT
  and 8 Het; the 2022 cohort has 6 WT and 5 Het. `WT702` contributes VEP and
  basal recordings only and `WT937` contributes AEP and pre-stimulus recordings
  only, so each modality has 25 mice.

## Analysis parameters

- **Time-resolved ERP (`Fig2_AEP_VEP.m`).** `tStep = 5 ms`. The BH-FDR correction is
  applied jointly across all time points x 4 cortical areas (`pTime(:)`).
- **Welch PSD (`Fig5pre_prestim_basal_PSD.m`).** `epochLen = 4000` samples (2 s at
  2 kHz), 50 % overlap, `nfft = 10000` (2.5x zero-padding), so the bin spacing is
  0.2 Hz. The effective (Rayleigh) resolution of a 2-s window is about 0.65 Hz with
  the Hamming window.
- **Band edges.** The endpoints 55 Hz and 65 Hz are included in the low- and
  high-gamma bands; frequencies strictly between 55 and 65 Hz (bins 55.2-64.8 Hz)
  are excluded.
