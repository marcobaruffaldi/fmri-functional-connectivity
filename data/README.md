# Input data

The original dataset comprises 22 participant folders under `A2MB/` with nonconsecutive identifiers.
The participant-level MAT files are not included in this repository. This document describes the inputs needed to run the analysis with authorized data.

Each participant folder contains:

- `atlas_sampled_timeseries.mat`: the `malfROI` structure with 99 ROI time series, anatomical names and labels.
- `estimated_motion.mat`: six motion parameters, white-matter and CSF principal components, and their explained variance.

Each acquisition contains 225 time points. `Label-Information.xlsx` provides the atlas label descriptions.

Place the authorized input files in this directory structure before running the MATLAB entry point. The final presentation documents the results of the original coursework analysis.
