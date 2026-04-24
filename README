# gedai-ica-comparison

A MATLAB pipeline for comparing two EEG artifact removal approaches; **ICA + ICLabel** and **GEDAI**, on the same dataset, with different visualization tools for evaluating their outputs.

GEDAI (Generalized Eigenvalue De-Artifacting Instrument) is an unsupervised, leadfield-constrained denoising method based on generalized eigenvalue decomposition. THis repository provides scripts to run GEDAI on preprocessed EEG data, compare its output to a standard ICA-based pipeline, and visualize the results through PSD plots, removed-signal topographies, and cross-pipeline correlation maps.

---

## Repository Structure
```
gedai-ica-comparison/
├── data/
│   ├── sub-001/
│   │   ├── 04_reref/      ← input: post-rereference .set file
│   │   ├── 06_ica/        ← ICA + ICLabel cleaned .set file
│   │   └── 99_gedai/      ← GEDAI output (written by s1_run_gedai.m)
│   └── sub-002/
│       └── ...
├── figures/
│   ├── psd/               ← PSD comparison figures (s2)
│   ├── gedai_topo/        ← removed-signal topographies (s3)
│   └── corr/              ← cross-pipeline correlation figures (s4)
├── corr_mats/             ← aligned .mat data files (s4 Part A output)
├── s1_run_gedai.m
├── s2_psd_comparison.m
├── s3_gedai_topo.m
├── s4_cross_pipeline_corr.m
└── README.md
```

---

## Dependencies

| Dependency | Version tested | Link |
|---|---|---|
| MATLAB | R2022b+ | - |
| EEGLAB | 2025.1.0 | https://eeglab.org |
| GEDAI plugin | v1.6 | https://github.com/neurotuning/GEDAI-master |

The GEDAI plugin must be installed in the EEGLAB `plugins/` directory. After installation, verify the correct version is loaded with:

```matlab
which GEDAI
nargin('GEDAI') % should return 10
```

---

## Data

The included data (`sub-001`, `sub-002`) are from the **CNED dataset** (26ByBiosemi, 62-electrode cap, 500 Hz), preprocessed through the following steps prior to the scripts in this repository:

1. Bandpass filter: 0.5-40 Hz (FIR)
2. Notch filter: 60 Hz
3. Resample: 500 Hz
4. Average rereference

**`04_reref/`** contains the output of step 4; continuous EEG with channel locations assigned, ready for artifact removal.
**`06_ica/`** contains the output of Extended Infomax ICA with ICLabel automated component rejection.
**`99_gedai/`** is written by `s1_run_gedai.m`.

---

## Scripts

### `s1_run_gedai.m` — Run GEDAI
Runs GEDAI on `data/<sub>/04_reref/` and writes the cleaned `.set` to `data/<sub>/99_gedai/`. Logs SENSAI score, mean ENOVA, epochs rejected, and runtime to `data/gedai_run_log.txt`.
 
**Key parameters** (edit at the top of the script):
 
| Parameter | Default | Description |
|---|---|---|
| `gedai_threshold` | `'auto'` | Denoising strength: `'auto'`, `'auto+'`, `'auto-'` |
| `gedai_epoch_cycles` | `12` | Internal epoch size in wave cycles |
| `gedai_lowcut_hz` | `0.5` | Internal high-pass cut-off (Hz) |
| `gedai_leadfield` | `'precomputed'` | `'precomputed'` for standard 10-5 labels; `'interpolated'` for XYZ coordinates |
| `gedai_enova_thresh` | `0.9` | Epoch rejection threshold (ENOVA); set to `[]` to disable |
| `gedai_parallel` | `false` | Enable if Parallel Computing Toolbox is available |
 
---
 
### `s2_psd_comparison.m` — PSD Comparison
Computes channel-averaged power spectral density (Welch's method) at three stages — raw (`04_reref`), ICA-cleaned (`06_ica`), and GEDAI-cleaned (`99_gedai`) — and overlays them on a single plot per subject. The alpha band (8–12 Hz) is highlighted.
 
Output: `figures/psd/<sub>_psd_comparison.png`
 
---
 
### `s3_gedai_topo.m` — Removed Signal Topography
Computes the signal subtracted by GEDAI (`pre - post`) and plots the per-channel RMS energy as a scalp topography. The GEDAI epoch rejection mask (`EEG.etc.GEDAI.samples_to_keep`) is applied to the pre-GEDAI recording before subtraction to ensure temporal alignment.
 
Output: `figures/gedai_topo/<sub>_gedai_removed_topo.png`
 
---
 
### `s4_cross_pipeline_corr.m` — Cross-Pipeline Correlation
**Part A**: loads the ICA and GEDAI cleaned recordings, aligns them in time using the GEDAI epoch mask, aligns channel sets, and saves matched matrices to `corr_mats/`.
 
**Part B**: computes Pearson r channel-by-channel and globally, prints a summary to the console, and produces two figures:
- Scalp topography of per-channel r values (warm = high agreement)
- Bar chart of per-channel r with global r and threshold reference lines
Output:
- `corr_mats/corr_data_<sub>.mat`
- `figures/corr/<sub>_corr_topoplot.png`
- `figures/corr/<sub>_corr_bar.png`
> **Note**: this analysis measures pipeline agreement, not data quality. High r means both methods converged on the same signal. Low r at frontal/temporal channels is expected given different handling of ocular and muscle artifacts. Low r at posterior channels warrants closer inspection.
 
---
 
## Running the Pipeline

```matlab
% In MATLAB, from the repository root:
run('s1_run_gedai.m') % GEDAI cleaning
run('s2_psd_comparison') % PSD comparison
run('s3_gedai_topo') % Removed signal topography
run('s4_cross_pipeline_corr.m') % Cross-pipeline correlation
```

All paths are resolved relative to the script location using `mfilename('full path')`, so no manual path editing is required after cloning.

---

## Reference

Ros, T., & Michela, A. (2025). *Return of the GEDAI: Unsupervised EEG Denoising based on Leadfield Filtering*. bioRxiv. https://doi.org/10.1101/2025.10.04.680449
