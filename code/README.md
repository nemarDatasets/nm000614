# BrainVision conversion script

`conv32817989.py` is the script that converted the ten figure MAT files of the source release. It is kept for reference and cannot be run as it is: it checks the MAT files against the SHA-256 checksums in `conversion_report.json`, and that report is not part of this release. The script used the curated metadata in this tree and checked the float32 files against the converted samples. NeuralReport ran separately.

The conversion report also recorded a float64 round-trip check performed during conversion. Those intermediate arrays and source label tables are excluded from the release.
