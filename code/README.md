# Reproducing the BrainVision conversion

Run `python code/dep1024e_conv32817989.py INPUT OUTPUT` from this dataset with NumPy, pandas and a MATLAB reader providing `matio.load_from_mat`. INPUT must contain the ten figure MAT files whose SHA-256 checksums appear in `conversion_report.json`. OUTPUT must be a new directory. The script uses the curated metadata in this tree and checks the float32 files against the converted samples. NeuralReport runs separately.

The original conversion report also records a float64 round-trip check performed during conversion. Those intermediate arrays and source label tables are excluded from the release.
