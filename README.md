# BioToolsKit Local Runner

A local execution engine for BioToolsKit scientific tools. The current release
prepares molecular docking inputs with **Meeko + RDKit** and executes
**AutoDock Vina** on the visitor's computer.

This is a local CLI prototype. It does not yet run a web API, connect to the
BioToolsKit website, or include a desktop installer.

## Current capabilities

| Input | Preparation | Output |
|---|---|---|
| Receptor PDB | Meeko receptor preparation | Receptor PDBQT + Meeko JSON |
| Ligand SDF (one molecule) | RDKit adds missing hydrogens, creates 3D coordinates if needed, optionally minimizes; Meeko parameterizes | Ligand PDBQT |
| Ligand SMILES | RDKit creates a molecule, adds hydrogens, generates a 3D conformer and optionally minimizes; Meeko parameterizes | Ligand PDBQT |
| Receptor + ligand PDBQT | AutoDock Vina | Docked poses, logs, affinity table and JSON report |

## Important scientific limitations

- **No automatic pH-based protonation or tautomer enumeration.** The supplied
  SMILES/SDF formal charge and stereochemistry are retained. Choose the intended
  protonation and tautomer state before preparation.
- Receptor preparation does not automatically decide whether waters, ions,
  cofactors, alternate conformations or missing residues should be retained.
  Review the input and Meeko warnings before docking.
- The receptor preparation command creates a rigid receptor PDBQT. Flexible
  side-chain selection is not exposed in this initial CLI.
- SDF input must contain exactly one molecule. Multi-molecule SDFs are rejected
  to avoid silently docking an unintended record.
- A binding site must be defined by the user. BioToolsKit does not yet infer a
  binding pocket. Use co-crystallized ligand coordinates or a validated pocket
  definition to set the Vina box.
- The default MMFF94s/UFF geometry minimization is not a pH or force-field
  parametrization of the receptor. It only minimizes the RDKit ligand conformer.
- Docking scores are model outputs, not experimental binding affinities.

## Requirements

- Python 3.10 or newer.
- Meeko 0.9.0 and RDKit for structure preparation.
- AutoDock Vina command-line executable for docking.
- Windows, Linux or macOS.

Meeko's documentation recommends conda-forge/micromamba for a coordinated
scientific Python environment. Its PyPI installation requires dependencies
including SciPy, RDKit, Gemmi and tqdm.

## Install

### Recommended: micromamba / conda-forge

From the repository root:

```bash
micromamba env create -f environment.yml
micromamba activate biotoolskit-runner
python -m pip install -e ".[test]"
```

### Windows Command Prompt (CMD)

If you are using **Command Prompt** (the prompt looks like `C:\Users\...>`), use this section. Run each command on its own line.

#### 1. Enter the repository and create the Python environment

```bat
cd /d C:\Users\%USERNAME%\local-runner
py -0p
py -3.11 -m venv .venv
call .venv\Scripts\activate.bat
python --version
where python
```

Use a registered 64-bit CPython 3.11 installation. `python --version` should report Python 3.11.x, and the first path from `where python` should point to `.venv\Scripts\python.exe`. Do not use the Python bundled with UCSF Chimera or another application.

If `py -0p` does not list Python 3.11, install 64-bit CPython 3.11 with the Windows Python Launcher, open a new Command Prompt, and repeat these steps.

#### 2. Install BioToolsKit Local Runner and chemistry dependencies

```bat
python -m pip install --upgrade pip
python -m pip install -e ".[chemistry,test]"
```

#### 3. Download the standalone AutoDock Vina executable

The Python packages installed above do **not** include the standalone Vina command-line executable. Download it separately from the official [AutoDock Vina v1.2.7 release](https://github.com/ccsb-scripps/AutoDock-Vina/releases/tag/v1.2.7). In the release's **Assets** list, select `vina_1.2.7_win.exe` for Windows.

Create a stable folder and copy the downloaded file from Downloads, renaming it to `vina.exe`:

```bat
mkdir %USERPROFILE%\Tools\AutoDock-Vina
copy "%USERPROFILE%\Downloads\vina_1.2.7_win.exe" "%USERPROFILE%\Tools\AutoDock-Vina\vina.exe"
```

If your browser saved the file somewhere else, change the source path in the `copy` command. Do not use a placeholder path.

#### 4. Verify Vina and tell the runner where it is

```bat
"%USERPROFILE%\Tools\AutoDock-Vina\vina.exe" --version
"%USERPROFILE%\Tools\AutoDock-Vina\vina.exe" --help
set "BIOTOOLSKIT_VINA_BIN=%USERPROFILE%\Tools\AutoDock-Vina\vina.exe"
biotoolskit-runner check --chemistry
```

The version command should identify AutoDock Vina 1.2.7. The help command should display its command-line options. The `set` command applies to the current Command Prompt window; run it again in a new CMD window, or configure the variable persistently in Windows Environment Variables.

Finally, run the test suite:

```bat
python -m pytest
```

In CMD, use `call .venv\Scripts\activate.bat` and `set "NAME=value"`. PowerShell activation (`.\.venv\Scripts\Activate.ps1`) and `$env:NAME = "value"` syntax are different and should not be pasted into CMD.

### Alternative: pip

```bash
python -m venv .venv
# Windows PowerShell:
.\.venv\Scripts\Activate.ps1
# Linux/macOS:
# source .venv/bin/activate

python -m pip install --upgrade pip
python -m pip install -e ".[chemistry,test]"
```

Install AutoDock Vina separately from the
[official releases](https://github.com/ccsb-scripps/AutoDock-Vina/releases).
Set its path when it is not on PATH:

**Windows PowerShell**
```powershell
$env:BIOTOOLSKIT_VINA_BIN = "%USERPROFILE%\Tools\AutoDock-Vina\vina.exe"
```

**Linux/macOS**
```bash
export BIOTOOLSKIT_VINA_BIN="/usr/local/bin/vina"
```

## Check the installation

```bash
biotoolskit-runner --version
biotoolskit-runner check --chemistry
```

The check confirms that Vina, RDKit and the Meeko receptor/ligand preparation
commands can be found.

## Prepare a receptor

Input: a receptor PDB file.

```bash
biotoolskit-runner prepare-receptor \
  --input receptor.pdb \
  --output prepared_receptor.pdbqt
```

Meeko writes:
- `prepared_receptor.pdbqt` – rigid receptor for Vina.
- `prepared_receptor.meeko.json` – parameterized receptor metadata.
- `prepared_receptor.prepare.json` – BioToolsKit preparation report.
- `prepared_receptor.prepare.log` – original command and diagnostics.

Meeko uses its RDKit PDB parser through `--read_pdb`. This first version
accepts PDB input; mmCIF and specialized receptor handling will be added later.

## Prepare a ligand from SDF

SDF files must contain exactly one molecule. If the file has 2D/no coordinates,
RDKit generates a deterministic 3D conformer. Explicit hydrogens are added
before Meeko parameterization.

```bash
biotoolskit-runner prepare-ligand \
  --input ligand.sdf \
  --output prepared_ligand.pdbqt
```

By default RDKit attempts MMFF94s minimization and falls back to UFF when
MMFF94s parameters are unavailable. To skip minimization:

```bash
biotoolskit-runner prepare-ligand \
  --input ligand.sdf \
  --output prepared_ligand.pdbqt \
  --no-optimize
```

## Generate a ligand from SMILES

```bash
biotoolskit-runner prepare-ligand \
  --smiles "CCO" \
  --name ethanol \
  --output ethanol.pdbqt \
  --seed 2026
```

The SMILES must encode the intended stereochemistry and formal charge. RDKit
does not infer a target pH or automatically enumerate protonation/tautomer
states in this release.

## Run docking

Use the prepared PDBQT files and provide a validated binding box. The
coordinates and dimensions below are placeholders; they are not recommended
settings for an arbitrary protein.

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

Each job uses a new directory under `biotoolskit_runs/` by default. It contains
the docked PDBQT poses, Vina log, runner log and `run.json` report.

## Output and diagnostics

Preparation writes a `.prepare.log` and a `.prepare.json` report. Docking
writes `runner.log`, `vina.log` and `run.json`. Non-zero process exit codes,
missing outputs and timeouts are reported as errors. Existing output files are
not overwritten.

## Development and tests

```bash
python -m pip install -e ".[chemistry,test]"
python -m pytest
```

The GitHub Actions workflow runs core tests on Python 3.10–3.13 and an
additional chemistry test job with RDKit and Meeko installed. Mocked Meeko
process tests verify integration and file handling; they do not replace a
real receptor/ligand preparation or docking validation with a scientifically
curated structure pair.

## Security boundary

This release is a CLI only. It does not start a network service, accept web
requests, or execute commands received from a website. A local API will be
added only after origin checks, browser local-network permission handling,
pairing, job isolation, file restrictions and resource limits are implemented
and tested.

## Development status

- [x] AutoDock Vina command wrapper
- [x] Receptor PDB preparation with Meeko
- [x] Ligand SDF preparation with RDKit + Meeko
- [x] SMILES-to-3D ligand generation with RDKit + Meeko
- [x] Reports and logs for preparation and docking
- [x] Core and chemistry CI tests
- [ ] Full end-to-end validation using a curated receptor/ligand example
- [ ] Local job API
- [ ] Website pairing and connection UI
- [ ] Windows installer
- [ ] Linux and macOS packages

## Acknowledgements

BioToolsKit uses [Meeko](https://github.com/forlilab/Meeko) for AutoDock
parameterization, [RDKit](https://www.rdkit.org/) for cheminformatics and
[AutoDock Vina](https://github.com/ccsb-scripps/AutoDock-Vina) for docking.
Please cite the corresponding software publications when using scientific
results from this workflow.

## License

A project license has not yet been selected. Do not redistribute this project
as an open-source release until the BioToolsKit maintainers choose and add a
license. Meeko, RDKit and AutoDock Vina retain their respective licenses.
