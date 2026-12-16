# Input data

The dataset contains 22 participant folders under `A2MB/`. The original participant identifiers are retained and are not consecutive.

Each participant folder contains:

- `atlas_sampled_timeseries.mat`: the `malfROI` structure with 99 ROI time series, anatomical names and labels.
- `estimated_motion.mat`: six motion parameters, white-matter and CSF principal components, and their explained variance.

Each acquisition contains 225 time points. `Label-Information.xlsx` provides the atlas label descriptions.

The input files are preserved from the original course materials. The MATLAB entry point expects this directory structure.
