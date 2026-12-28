[![DOI](https://img.shields.io/badge/DOI-10.82901%2Fnemar.nm000614-blue)](https://doi.org/10.82901/nemar.nm000614)

# Common signatures of loss of responsiveness in human and macaque electrocorticogram

This BIDS-iEEG derivative contains only the human frontal subdural ECoG epochs from the propofol study. Eight participants contribute 11 single-channel BrainVision files. The 9,692 noncontiguous epochs contain 1,948,092 samples in total (0.5411 hours of stored data).

## Source

Monash University Figshare, version 1, DOI [10.26180/32817989.v1](https://doi.org/10.26180/32817989.v1). The creators are Daisuke Shimaoka, Hemmi Chikayo, Angus Leung, Nicholas Price, Matthew I. Banks, Kirill V. Nourski, Nao Tsuchiya. The dataset is distributed under CC-BY-4.0 (see LICENSE). Please cite the dataset and the [Stage 2 registered report](https://doi.org/10.31234/osf.io/7gync_v2).

## Scope and labels

The converter scanned the ten figure MATLAB files of the source release. It took 692 human epochs first encountered in `data_figure2A.mat` and 9,000 in `data_figure6.mat`, checking repeated epoch keys for identical values. The other eight files added no unique human epochs. The release excludes macaque data, full continuous recordings, original MATLAB files, separate analysis products and redundant NumPy arrays.

`task-propofol` denotes the propofol titration protocol. The session labels follow the source tables and the paper's Summary Table.

- `ses-2018` covers five auditory stimulation sets.
- `ses-2020` covers five no-task resting sets. Two participants also contributed auditory data.
- `ses-pilot` separates the Stage 1 discovery epochs from the evaluation sets. The paper links them to an auditory participant, so this label does not indicate a ninth person or a separate visit. The pilot demographics in the Methods differ from the release labels. The participant table follows the release.

## Processing and timing

The authors used a Tucker-Davis Technologies RZ2. For the auditory protocol they describe acquisition at 2034.5 Hz, downsampling to 1000 Hz and denoising. They describe mean subtraction and Chronux line noise removal for the pilot. The no-task Methods do not separately specify the original sampling rate. The analysis rate of 1000 Hz comes from the paper. The source does not specify the voltage unit or reference for the deposited series.

The converter in `code/conv32817989.py` writes IEEE float32 samples back to back. Each epoch spans 200 ms from first to last sample and occupies 201 sample intervals (0.201 s) in the file. A New Segment marker and an event row mark each start. Event onsets refer to the concatenated file. The state labels are `awake`, `sedated` and `unconscious` (unresponsive). The dose and epoch numbers come from the source labels.

## Ethics

From the Methods section of the Stage 2 report

> Research protocols involving human ECoG recording were approved by the University of Iowa Institutional Review Board and the National Institutes of Health, and written informed consent was obtained from all subjects.

## File Organization

This dataset follows the BIDS-iEEG layout:

- `dataset_description.json`, `participants.tsv`, `participants.json`, `README.md`, `CHANGES`, `LICENSE`: dataset-level metadata and documentation.
- `code/`: conversion script (`conv32817989.py`), a short summary (`summary.json`) and a `README.md`. The script is kept for reference. It cannot be run as it is, because it reads a conversion report that is not part of this release.
- `sub-*/ieeg/`: BrainVision iEEG recordings (`.vhdr`, `.vmrk`, `.eeg`) with corresponding `*_ieeg.json`, `*_channels.tsv`, `*_events.tsv`, and electrode files.
- `derivatives/neuralreport/report.html`: automated QC report.
