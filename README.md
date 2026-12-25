# Gria1-A636T mouse EEG: analysis code

Analysis code for the article *A gain-of-function AMPA receptor mutation produces
a quieter cortex with larger, more stereotyped sensory EEG responses*
(Chiang, Yang, Lin and Chiu; submitted to *Molecular Autism*).

Chronic eight-channel epidural EEG was recorded over prefrontal, somatosensory,
auditory and visual cortex of male heterozygous *Gria1*-A636T knock-in mice
(n = 13) and wild-type littermates (n = 12). Each session contained a
stimulus-free block, white-noise bursts, 500 ms light pulses and a second
stimulus-free block. The scripts compute evoked potentials (fixed-window mean
potentials), time-frequency power and inter-trial coherence, cross-area
connectivity (debiased wPLI), resting spectra with their aperiodic component,
and cross-validated genotype classifiers. Statistics use linear mixed-effects
models with the mouse as the biological unit.

## Contents

```
scripts/             MATLAB scripts: feature extraction, every figure and table
                     of the article, and the statistics (see scripts/README.md)
Results/SourceData/  Source data (per-session values and animal means) for all
                     figures and tables
LICENSE              MIT
CITATION.cff         citation metadata (read by GitHub and Zenodo)
```

The repository holds the analysis code and all figure/table source data
(`Results/SourceData/`). The ~27 GB raw continuous Open Ephys recordings and
intermediate derived data are not included (see Data availability).

## Requirements

- MATLAB R2024b (tested) with the Signal Processing, Statistics and Machine
  Learning, and Image Processing Toolboxes
- [EEGLAB](https://sccn.ucsd.edu/eeglab/) 2020.0, for `newtimef` (ERSP and ITC)
- [Open Ephys analysis-tools](https://github.com/open-ephys/analysis-tools),
  for reading the raw `.continuous` files of the pre-stimulus block

Put both toolboxes on the MATLAB path, or into `toolboxes/eeglab*` and
`toolboxes/analysis-tools*` next to `scripts/`; `scripts/config_project.m`
finds them there.

## How to run

The scripts expect the project layout below, with the data placed under
`Data/` (one level above `scripts/`):

```
Data/raw/ERP/All_{WT,Het}_{AEP,VEP}.mat          single-trial evoked data
Data/raw/basal_PSD/Basal_PSD.mat                 post-stimulation resting spectra
Data/raw/Pre-Stim_Basal/{WT,Het}/<session>/      pre-stimulus raw recordings
Data/config/filelist_*_sessions.txt              session lists
```

1. Run `scripts/S0_build_session_table.m`, then `S1_extract_ERP_features.m`
   (~75 min) and `S2_extract_connectivity_spectra.m` (~25 min).
2. Run the figure scripts in the order listed in
   [scripts/README.md](scripts/README.md), which also maps every script to its
   figure or table in the article.

Every script is a plain MATLAB script that resolves its paths relative to the
`scripts` folder. Results are written to `Results/` (statistics tables as CSV,
intermediate data in `Results/derived/`) and figures to `Figures/`.
`config_project.m` holds every shared setting (paths, channel map, frequency
bands, analysis windows) and is executed by each script.

## Data availability

All figure and table source data (`Results/SourceData/`) are included in this
repository alongside the analysis scripts. The raw continuous Open Ephys
recordings (~27 GB), the upstream preprocessing (filtering, independent
component analysis and epoching into single trials) and the session-level
derived data belong to Academia Sinica and are not covered by the licence of
this repository; they are available from the corresponding author, Shu-Ling
Chiu, upon reasonable request.

## Licence

The code is released under the MIT licence (see `LICENSE`).

## Use of AI tools

The code was written and revised by Ming-Ching Chiang with the assistance of
large language models, Claude Sonnet 5.5 and Claude Opus 5.5 (Anthropic), used
through Claude Code in 2026. The author specified every analysis, reviewed every
line of code and verified its output. The models are not authors of this work.
