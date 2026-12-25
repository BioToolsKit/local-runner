# BioToolsKit Local Runner

A local execution engine for BioToolsKit scientific applications. The first
milestone wraps the **AutoDock Vina command-line executable** so docking runs
on the visitor's own computer instead of a BioToolsKit compute server.

> **Current scope (v0.1.0):** runs Vina with receptor and ligand files that are
> already prepared in PDBQT format. It does not yet prepare PDB/SDF/MOL2/SMILES
> inputs, provide a browser API, or include a desktop installer.

## Why a local runner?

- BioToolsKit does not pay for visitors' compute time.
- Molecular structures can remain on the visitor's computer.
- The runner can later expose a carefully restricted local API to the website.
- The same execution foundation can support other local bioinformatics tools.

## Requirements

- Python 3.10 or newer.
- AutoDock Vina command-line executable installed separately.
- Prepared receptor and ligand PDBQT files.

Download Vina from the [official AutoDock Vina releases](https://github.com/ccsb-scripps/AutoDock-Vina/releases).
See the [official Vina manual](https://vina.scripps.edu/manual/) for installation and command-line options. The Vina executable and its optional Python bindings are separate installations; installing Python bindings alone does not provide the command-line executable.

## Install the runner

### Windows PowerShell

```powershell
py -3 -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
python -m pip install -e ".[test]"

# Change this to the location where vina.exe is installed.
$env:BIOTOOLSKIT_VINA_BIN = "C:\Tools\AutoDock-Vina\vina.exe"

biotoolskit-runner check
```

If PowerShell blocks virtual-environment activation, use the Python executable
inside `.venv` directly:

```powershell
.\.venv\Scripts\python.exe -m pip install -e ".[test]"
.\.venv\Scripts\biotoolskit-runner.exe check
```

### Linux / macOS

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -e ".[test]"

# Set this if the Vina executable is not already on PATH.
export BIOTOOLSKIT_VINA_BIN="/usr/local/bin/vina"

biotoolskit-runner check
```

## Run a docking job

The files passed to this command must be **prepared PDBQT files**. The binding
box coordinates and dimensions must be selected for the target binding site;
the example values below are placeholders, not scientifically validated
settings.

```bash
biotoolskit-runner dock \
  --receptor prepared_receptor.pdbqt \
  --ligand prepared_ligand.pdbqt \
  --center-x 10.0 --center-y 12.0 --center-z 8.0 \
  --size-x 20.0 --size-y 20.0 --size-z 20.0 \
  --cpu 4 \
  --exhaustiveness 8 \
  --num-modes 9
```

PowerShell users can run the equivalent command on one line or use the example
at [`examples/windows-run.ps1`](examples/windows-run.ps1).

The runner creates a new directory under `biotoolskit_runs/` unless `--workdir`
is supplied. Existing output directories are never overwritten.

Each job directory contains:

| File | Contents |
|---|---|
| `docked_poses.pdbqt` | Vina docked poses |
| `vina.log` | Vina's own log, when created |
| `runner.log` | Exact command, stdout and stderr |
| `run.json` | Settings, input hashes, software version, exit code and parsed scores |

## Useful commands

```bash
biotoolskit-runner --version
biotoolskit-runner check
biotoolskit-runner dock --help
python -m pytest
```

## Error handling

The runner returns a non-zero exit code on invalid input, missing Vina,
execution errors or timeouts. The user-facing error points to the job directory
and its logs. A failed run also writes `run.json` when the inputs were valid
and a job directory was created.

## Scientific scope and limitations

This version does not prepare receptor or ligand structures. Meeko documents
separate commands for preparing a receptor PDB/CIF to PDBQT and an SDF ligand
to PDBQT:

- [Meeko receptor preparation](https://meeko.readthedocs.io/en/develop/cli_rec_prep.html)
- [Meeko ligand preparation](https://meeko.readthedocs.io/en/develop/lig_prep_basic.html)

Those will be integrated in a later milestone with explicit controls for
protonation, hydrogens, cofactors, metals, flexible residues and box setup.
The runner does not infer binding sites or guarantee that docking inputs are
scientifically appropriate. Users must review preparation and box settings.

## Security boundary

The current release is a local CLI only. It does not start a server, accept
network requests, or execute commands received from a website. A local API
will be added only after origin checks, local-network browser permissions,
pairing, filesystem isolation, resource limits and command allow-listing are
implemented and tested.

## Development status

- [x] Standalone Vina command wrapper
- [x] Basic PDBQT and parameter validation
- [x] Per-job output directory and JSON report
- [x] stdout/stderr logging and timeout handling
- [x] Unit tests with a mocked Vina executable
- [ ] Automated PDB/SDF preparation with Meeko and RDKit
- [ ] Local job API
- [ ] Website pairing and connection UI
- [ ] Windows installer
- [ ] Linux and macOS packages

## License

License has not yet been selected. Do not redistribute this project as an
open-source release until the BioToolsKit maintainers choose and add a license.
