# Changelog

## 0.7.3

- Replace the arbitrary ±1000 Å docking-box center limit with validation that the Vina box overlaps the selected receptor's parsed PDBQT coordinate extent. Translated coordinate frames remain supported.
- Enforce the receptor-aware overlap check in API submissions and CLI docking runs, with regression coverage for translated receptors and boxes placed away from the receptor.

## 0.7.2

- Enforce the same docking-box center and dimension limits in the shared Vina settings validator, including CLI runs (center coordinates: -1000 to 1000 Å; each dimension: 1 to 50 Å).
- Add regression tests for invalid and boundary-value docking boxes.

## 0.7.1

- Require an explicit coordinate-model selection in guided receptor preparation;
  model 1 is no longer selected automatically.
- Export docked Vina poses as a multi-model PDB and create a best-affinity
  protein–ligand complex PDB by combining the prepared receptor with the matching
  ligand pose.
- Keep the structured run report in the local job directory for diagnostics,
  but remove it from the downloadable job artifacts.

## 0.6.0

- Release the guided receptor-preparation workflow with non-destructive PDB/mmCIF
  inspection, reviewed model/chain/component selection, PDBFixer/OpenMM repair
  assessment, selected-pH hydrogen placement, Meeko parameterization and
  preparation diagnostics.
- Add ligand inspection and preparation from SDF, MOL2, isolated single-residue
  PDB, and SMILES inputs. Coordinate-file inputs are normalized through RDKit
  before Meeko; PDB inputs are restricted to one isolated residue and include
  bond-connectivity review warnings.
- Expose supported ligand formats and preparation capabilities through the
  authenticated local API, and synchronize the reported CLI version with
  installed package metadata.

## 0.5.2

- Normalize whitespace-padded P2Rank CSV headers and values when parsing pocket
  predictions and filtering downloadable pocket/point CSV artifacts.
- Add a regression test based on actual P2Rank 2.5.1 pockets.csv and points.csv
  output, including the resulting Vina search-box calculation.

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
