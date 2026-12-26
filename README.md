# BioToolsKit Dock

A local execution engine for BioToolsKit scientific tools. It prepares
molecular docking inputs with **Meeko + RDKit** and executes **AutoDock Vina**
on the visitor's computer. Its opt-in localhost API supports authenticated,
bounded docking jobs using prepared receptor and ligand PDBQT files.

The current synchronized BioToolsKit release is **0.8.2** for both the Molecular Docking Studio website and this local Dock backend. The backend package version is the source used by `biotoolskit-dock --version`.

The BioToolsKit Dock API powers the single-page Molecular Docking Studio on the BioToolsKit website. The preferred Windows/Linux/macOS command is `biotoolskit-dock`. The old
`biotoolskit-runner` command remains installed as a compatibility alias for
existing scripts. The GitHub repository path remains
`BioToolsKit/biotoolskit-dock` as the canonical source repository.

## Current capabilities

| Input | Preparation | Output |
|---|---|---|
| Receptor PDB | Meeko RDKit parser with automatic fallback to its bundled ProDy parser | Receptor PDBQT + Meeko JSON + parser diagnostics |
| Ligand SDF (one molecule) | RDKit reads bond orders, adds missing hydrogens, creates 3D coordinates if needed and optionally minimizes; Meeko parameterizes | Ligand PDBQT |
| Ligand MOL2 (one molecule) | RDKit reads Tripos atom/bond types, normalizes to SDF and prepares with Meeko | Ligand PDBQT |
| Ligand PDB (one isolated residue) | RDKit reads coordinates and CONECT/proximity bonds, normalizes to SDF and prepares with Meeko | Ligand PDBQT |