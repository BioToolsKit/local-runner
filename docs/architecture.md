# Local Runner architecture

## Current milestone (v0.2.0)

The local CLI now contains three scientific stages:

1. **Receptor preparation:** Meeko reads a PDB receptor using its RDKit parser
   and writes a rigid receptor PDBQT plus Meeko's receptor JSON.
2. **Ligand preparation:** RDKit reads one SDF molecule or parses a SMILES
   string, ensures a 3D conformer and explicit hydrogens, and optionally
   minimizes the geometry with MMFF94s or UFF. Meeko writes ligand PDBQT.
3. **Docking:** AutoDock Vina runs against the prepared PDBQT files and a
   user-defined binding box.

External tools are called with argument arrays and `shell=False`. Every
preparation step writes a log and JSON report. Existing output files are not
overwritten.

## Scientific assumptions that remain explicit

- No pH-based protonation, tautomer enumeration or charge prediction is done.
- The input representation's formal charge and stereochemistry are retained.
- SDF must contain exactly one molecule per file.
- 2D/no-coordinate ligand structures receive an RDKit ETKDGv3 conformer.
- RDKit MMFF94s is preferred for ligand minimization; UFF is used when MMFF
  parameters are unavailable. The minimization is not a substitute for
  protonation-state selection or a full molecular mechanics workflow.
- Meeko receptor preparation does not automatically decide which waters,
  ions, cofactors, alternate locations or unresolved residues are scientifically
  appropriate. Users must inspect the receptor, Meeko JSON and logs.
- No binding-site prediction is performed; users provide a validated Vina box.
- The current receptor command emits a rigid receptor. Flexible side-chain
  selection and specialized metal/cofactor treatment are future work.

## Local API milestone (planned)

Add a local HTTP API and job manager only after a security review. Requirements:

- bind only to `127.0.0.1`;
- choose an available random port and create a short-lived pairing secret;
- require explicit user pairing initiated by the website;
- validate the exact allowed website origin and handle browser Local Network
  Access permission where supported;
- reject arbitrary command execution and arbitrary filesystem paths;
- expose only allow-listed preparation and docking operations;
- limit upload sizes, job concurrency, CPU allocation and runtime;
- use job-scoped working directories and safe generated filenames;
- provide cancellation and cleanup;
- never expose pairing credentials in page markup, URL query strings or logs.

## Desktop packaging milestone (planned)

Package reproducible Windows, Linux and macOS builds. Install or locate Vina
separately, verify its version and architecture, and present clear dependency
diagnostics. Add signing/update mechanisms only when the distribution process
is ready.

## Scientific validation milestone (planned)

Before calling this production-ready, validate a complete PDB + SDF/SMILES →
PDBQT → Vina workflow with a curated receptor/co-crystallized ligand example.
Compare preparation and docking output against the corresponding official
Meeko/Vina tutorial. Document expected atom handling, box coordinates, scoring
and limitations.
