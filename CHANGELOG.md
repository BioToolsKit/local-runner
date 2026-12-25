# Changelog

## 0.5.1

- Fix P2Rank 2.5.1 invocation by removing unsupported `export_points`,
  `export_points_format`, and `pred_max_pockets` command-line parameters.
- Read SAS point coordinates from P2Rank's standard
  `visualizations/data/*_points.pdb.gz` output and convert PDB coordinate,
  pocket-rank, and B-factor fields into BioToolsKit's internal points CSV.
- Apply the selected maximum pocket count in Dock and filter the returned
  pocket and point CSV artifacts to the selected ranks.
- Add POSIX, Windows/Git Bash, point-file parsing, box-calculation, and output
  filtering regression coverage.

## 0.5.0

- Add optional local P2Rank 2.5.1 installation and pocket prediction.
