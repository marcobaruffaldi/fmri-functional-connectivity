# Resting-state fMRI functional connectivity

University group project for **Imaging for Neuroscience**, University of Padua — **Homework 1, Group 2**.

A MATLAB pipeline for estimating individual and group-level functional connectivity from resting-state fMRI and comparing network descriptors obtained with Pearson and partial correlation.

## Overview

The project uses data from **22 healthy participants**, with **225 time points** and **99 initial regions of interest (ROIs)** per participant. Seven regions are excluded, retaining 92 cortical and subcortical ROIs for connectivity analysis.

## Processing workflow

1. Select the cortical and subcortical ROIs.
2. Apply a second-order Butterworth high-pass filter with a cutoff of **1/128 Hz**.
3. Select white-matter and CSF principal components using **50%** and **70%** explained-variance thresholds; use **18 WM** and **5 CSF** components at group level.
4. Regress standardized motion parameters, their first derivatives, and WM/CSF components from the time series.
5. Estimate **Pearson** and **unregularized partial-correlation** connectivity matrices.
6. Apply hard thresholding with **Bonferroni correction**.
7. Build group-level connectivity matrices using Fisher z-transformation, averaging and inverse transformation; assess subject-to-group similarity.
8. Compare **global efficiency (GE)** and **characteristic path length (CPL)** across participants and connectivity methods.

## Findings presented

The [final presentation](presentation/Imaging_for_Neuroscience_Final.pdf) reports:

- Both connectivity methods produced good subject-to-group similarity: mean correlations of approximately **0.769 for Pearson** and **0.797 for partial correlation**.
- The choice of connectivity estimator affected the distributions of the network descriptors.
- Global efficiency showed greater inter-subject variability with Pearson correlation; partial-correlation GE had the lowest observed variability.
- The reported difference in CPL variability between the two estimators was less pronounced.

These are the conclusions documented in the final coursework presentation. The repository preserves the original analysis script and presentation together.

## Repository structure

```text
run_project.m             Entry point that sets up the project paths
de_def.m                  Original MATLAB analysis script
functions/                Supplied network-analysis functions
data/                     Input-data documentation and atlas labels
data/Label-Information.xlsx
docs/                     Recovered assignment
presentation/             Final presentation used for the coursework
```

## Run in MATLAB

Requirements: **MATLAB**, **Signal Processing Toolbox**, and **Statistics and Machine Learning Toolbox**. The project was developed with MATLAB; the analysis uses `butter`, `filtfilt`, `pca`-derived inputs, `corr` and `partialcorr`.

The participant-level fMRI inputs are not distributed in this repository.
To reproduce the original analysis, first place the authorized input files in
`data/A2MB/<participant_id>/`, following [the data specification](data/README.md).
Then open the repository folder in MATLAB and run:

```matlab
run_project
```

The script processes the input data and displays the connectivity and network-descriptor figures. The supplied functions are added to the MATLAB path by the entry point.

Without the participant-level inputs, the code and presentation remain available
for review, while the original analysis cannot be rerun in full.

## Materials and credits

- **Analysis:** `de_def.m`, preserved from the original coursework files.
- **Presentation:** the final 15-slide PDF used by the group.
- **Assignment:** the recovered assignment PDF is retained under its original Homework 2 heading; the final presentation identifies the work as Homework 1, Group 2.
- **Group:** Marco Baruffaldi, Lorenzo Bazzica, Filippo Lo Giudice, Lorenzo Rostro, Camilla Sabbion.
- **Network functions:** the original author credits are retained in `charpath.m` and `efficiency_wei.m`.

The presentation includes the references used for the project.
