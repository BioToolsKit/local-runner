# Local Runner architecture

## Milestone 1 (current)

A command-line wrapper runs a locally installed AutoDock Vina executable using
prepared receptor and ligand PDBQT files. Each run receives a new output folder
containing the docked poses, Vina log, runner log and a JSON report.

The runner:
- validates required input files and basic docking parameters;
- invokes Vina with an argument list (shell=False), never a shell command string;
- enforces a configurable timeout;
- records stdout, stderr, exit code, elapsed time, input SHA-256 hashes and settings;
- parses the affinity table when present;
- does not upload files or open a network port.

## Milestone 2

Add receptor and ligand preparation. The planned command-line integration is
Meeko (mk_prepare_receptor.py, mk_prepare_ligand.py) and RDKit. Preparation
settings, protonation assumptions, water/cofactor handling and metal handling
must be exposed and documented rather than silently guessed.

## Milestone 3

Add a local HTTP API and job manager. Security requirements before enabling it:
- bind only to 127.0.0.1;
- choose an available random port and create a short-lived pairing secret;
- require explicit pairing initiated by the user;
- validate the exact allowed website origin and use the browser's local-network
  permission flow where supported;
- reject arbitrary command execution and arbitrary filesystem paths;
- expose only allow-listed operations and job-scoped files;
- limit upload sizes, job concurrency, CPU allocation and runtime;
- use per-job working directories and safe generated filenames;
- provide cancellation and cleanup;
- never expose the pairing secret through page markup, URL query strings or logs.

## Milestone 4

Package signed/reproducible Windows, Linux and macOS distributions. Add an
installer/update mechanism only after the local API security review.

## Important scope boundary

This project does not currently accept PDB, SDF, MOL2 or SMILES as docking
inputs. It only runs Vina on prepared PDBQT inputs. Preparation support is a
separate milestone because protonation, missing atoms, cofactors, disulfides,
metal centres and ligand stereochemistry require explicit scientific choices.
