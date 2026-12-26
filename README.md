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
| Ligand SMILES | RDKit creates a molecule, adds hydrogens, generates a 3D conformer and optionally minimizes; Meeko parameterizes | Ligand PDBQT |
| Receptor + ligand PDBQT | AutoDock Vina | Multi-model docked_poses.pdb, best-affinity receptor–ligand complex PDB, raw poses PDBQT and logs |

## Important scientific limitations

- The standalone CLI preserves the supplied molecular representation and does
  not silently choose pH-dependent protomers or tautomers. The Dock 0.7.1 guided
  web workflow can optionally enumerate candidate states for explicit user
  selection; verify the selected state before docking.
- Receptor preparation does not automatically decide whether waters, ions,
  cofactors, alternate conformations or missing residues should be retained.
  Review the input and Meeko warnings before docking.
- The receptor preparation command creates a rigid receptor PDBQT. Flexible
  side-chain selection is not exposed in this initial CLI.
- File-based ligand input must represent exactly one ligand. SDF and MOL2 must
  contain one record; PDB must contain one isolated non-hydrogen residue, not a
  protein or protein–ligand complex. PDB bond orders may be inferred from CONECT
  records and/or coordinates, so verify connectivity and aromaticity carefully.
  Prefer SDF or MOL2 when authoritative bond orders are available.
- A binding site must be reviewed before docking. The local website can use
  P2Rank to rank candidate pockets, but the user remains responsible for
  confirming the biologically relevant site. Co-crystallized ligand coordinates
  are another useful reference when available.
- Docking-box centers are validated against the uploaded receptor PDBQT
  coordinates: the search box must overlap the receptor's coordinate extent on
  all three axes. There is no arbitrary absolute coordinate-origin limit, so
  translated structures remain supported. Each box dimension must be between
  1 and 50 Å, and the website requires explicit confirmation before submission.
- The default MMFF94s/UFF geometry minimization is not a pH or force-field
  parametrization of the receptor. It only minimizes the RDKit ligand conformer.
- Docking scores are model outputs, not experimental binding affinities.

## Requirements

- Python 3.10 or newer.
- Meeko 0.9.0 and RDKit for structure preparation. Meeko includes the PDB/mmCIF parsers used by its ProDy input mode; a separate ProDy installation is not required.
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
micromamba activate biotoolskit-dock
python -m pip install -e ".[test]"
```

### Windows Command Prompt (CMD)

For a fresh Windows x86-64 installation, clone the repository and run the included setup script:

```bat
git clone https://github.com/BioToolsKit/biotoolskit-dock.git biotoolskit-dock
cd /d biotoolskit-dock
call setup_windows.bat
```

The setup script:
1. Creates a Python 3.11 virtual environment if one does not already exist.
2. Installs BioToolsKit Dock, RDKit, Meeko and chemistry dependencies.
3. Downloads and validates the official AutoDock Vina 1.2.7 Windows executable.
4. Runs `biotoolskit-dock check --chemistry` to verify the installation.
When you run the script from an open Command Prompt, it leaves that window in the repository with the virtual environment activated.

Vina is deliberately stored **outside the Python virtual environment**, so recreating .venv will not remove it. Its default per-user location is:

```text
%LOCALAPPDATA%\BioToolsKit\tools\AutoDock-Vina\1.2.7\vina.exe
```

This normally resolves to a folder under C:\Users\<your-user>\AppData\Local. It does not require administrator permissions. The runner automatically searches this managed location after checking the system PATH, so no environment variable needs to be configured for the default installation.

#### Manual setup

If you prefer to run the commands yourself, use **Command Prompt** (the prompt looks like C:\Users\...>) and run each command on its own line:

```bat
cd /d C:\Users\%USERNAME%\biotoolskit-dock
py -0p
py -3.11 -m venv .venv
call .venv\Scripts\activate.bat
python --version
where python
python -m pip install --upgrade pip
python -m pip install -e ".[chemistry,test]"
biotoolskit-dock install-vina
set "BIOTOOLSKIT_VINA_BIN="
biotoolskit-dock check --chemistry
python -m pytest
```

Use a registered 64-bit CPython 3.11 installation. python --version should report Python 3.11.x, and the first path from where python should point to .venv\Scripts\python.exe. Do not use the Python bundled with UCSF Chimera or another application.

If py -0p does not list Python 3.11, install 64-bit CPython 3.11 with the Windows Python Launcher, open a new Command Prompt, and repeat the steps.

The install-vina command retrieves the pinned Windows executable from the official [AutoDock Vina v1.2.7 GitHub release](https://github.com/forlilab/AutoDock-Vina/releases/tag/v1.2.7), validates the release metadata, asset size and Windows executable signature, and then checks the executable's reported version before installation. GitHub currently publishes no SHA-256 digest for this release asset; the installer reports the locally calculated SHA-256 but does not claim it is an official checksum. Use biotoolskit-dock install-vina --force to download and replace the managed executable again.

In CMD, use call .venv\Scripts\activate.bat and set "NAME=value". PowerShell activation and $env:NAME = "value" syntax are different and should not be pasted into CMD.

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

On Linux and macOS, install the matching Vina executable separately from the
[official releases](https://github.com/forlilab/AutoDock-Vina/releases).
Set its path when it is not on PATH:

**Windows PowerShell**

The default managed installation is discovered automatically, so no environment variable is required. For a custom executable path:

```powershell
$env:BIOTOOLSKIT_VINA_BIN = "$env:USERPROFILE\Tools\AutoDock-Vina\vina.exe"
```
**Linux/macOS**
```bash
export BIOTOOLSKIT_VINA_BIN="/usr/local/bin/vina"
```

### Linux and macOS

For Linux and macOS, use Conda or Miniforge. The checked-in `environment.yml`
creates the Python 3.11 chemistry environment; install the Vina 1.2.7 command
from conda-forge into that same environment.

Requires Git and Conda/Miniforge with shell activation configured:

```bash
git clone https://github.com/BioToolsKit/biotoolskit-dock.git biotoolskit-dock
cd "$HOME/biotoolskit-dock"
conda env create -f environment.yml
conda activate biotoolskit-dock
conda install -c conda-forge "vina=1.2.7"
python -m pip install -e .
biotoolskit-dock --version
biotoolskit-dock check --chemistry
```

The conda-forge Vina package provides the command-line executable for Linux
and macOS (Intel and Apple silicon): [Vina on conda-forge](https://anaconda.org/conda-forge/vina).
The Windows setup script is separate because it installs and validates the
pinned Windows executable in BioToolsKit's per-user tools directory.

## Start the local Dock service

Installation is a one-time step. Start the service whenever you want to use
the website. Keep the terminal window open while docking or while the browser
is connected.

**Windows Command Prompt (CMD)**

```bat
cd /d %USERPROFILE%\biotoolskit-dock
call .venv\Scripts\activate.bat
biotoolskit-dock serve
```

**Linux and macOS terminal**

```bash
cd "$HOME/biotoolskit-dock"
conda activate biotoolskit-dock
biotoolskit-dock serve
```

Each time the Dock process starts, the terminal prints its local URL and a
new one-time pairing code. Use those details for a new pairing after a Dock
restart. If the same Dock process is still running and this browser tab still
has its saved token, use **Connect / Verify runner** to check the saved
connection; no reinstall or new pairing code is needed.

## Check the installation

```bash
biotoolskit-dock --version
biotoolskit-dock check --chemistry
```

The check confirms that Vina, RDKit and the Meeko receptor/ligand preparation
commands can be found.



## Local pocket prediction with P2Rank

BioToolsKit Dock can optionally install the stable P2Rank 2.5.1 release locally.
The release archive is approximately 276 MiB and is downloaded only when the
user explicitly runs `biotoolskit-dock install-p2rank`; it is not downloaded
during the normal Dock setup.

Requirements:
- Java 17 or later on PATH.
- Windows: Git for Windows / Git Bash. P2Rank's official guide recommends
  running its launcher from Git Bash on Windows.

Install and check:
```cmd
biotoolskit-dock install-p2rank
biotoolskit-dock check --pocket
```

The paired API exposes local asynchronous pocket prediction for PDB and mmCIF
structures. Choose `default` for X-ray crystal structures and `alphafold`
for AlphaFold, ESMFold, NMR or cryo-EM structures. P2Rank returns ranked pocket
scores, calibrated probabilities and residues. Dock reads the SAS-point
PDB file generated by P2Rank 2.5.1 at
`visualizations/data/{structure}_points.pdb.gz`, where the PDB residue-sequence
field stores the pocket rank and the B-factor stores the point score. BioToolsKit
converts those coordinates into its internal CSV representation and derives
candidate Vina boxes from each pocket's point bounds. The requested maximum
pocket count (1–25) is applied to the returned pocket list and downloaded
pocket/point CSV files by Dock, rather than passed as an unsupported P2Rank
2.5.1 command-line parameter. Dock also normalizes whitespace-padded CSV
column names and values emitted by P2Rank 2.5.1 before parsing or filtering
pocket records. If a prepared ligand PDBQT is supplied, the box
margin is at least half its longest coordinate dimension; otherwise a
configurable 6 Å default margin is used.

A generated box is marked unusable when any dimension exceeds Dock's 50 Å
per-axis limit. This first P2Rank milestone does not yet implement blind
whole-protein docking or partition a large search space into overlapping boxes.

References: [P2Rank releases](https://github.com/rdk/p2rank/releases),
[P2Rank user guide](https://github.com/rdk/p2rank/blob/develop/documentation/user-guide.md),
[P2Rank docking-box guidance](https://github.com/rdk/p2rank/blob/develop/documentation/docking.md).

## Local structure-preparation API (Dock 0.7.1; introduced in 0.4.4)

BioToolsKit Dock 0.7.1 exposes local asynchronous preparation operations through
the same paired loopback API used by docking:

- `POST /v1/preparations` accepts a receptor PDB, a single-molecule SDF/MOL2,
  an isolated single-residue ligand PDB, or a SMILES string. File uploads are
  limited to 8 MiB and all requests require the paired browser bearer token and
  the exact allowed website origin.
- `GET /v1/preparations/{preparation_id}` reports queued, running, completed
  or failed state.
- `GET /v1/preparations/{preparation_id}/files/{filename}` downloads only
  files generated for that preparation task.
- `POST /v1/preparations/{preparation_id}/cleanup` removes the task directory
  after it has reached a terminal state.

One preparation or docking task may run at a time. The standalone receptor
preparation command accepts PDB and uses the Meeko parser path; the guided web
workflow can inspect PDB/mmCIF structures before reviewed receptor conversion.
Ligand preparation accepts one SDF or MOL2 molecule, an isolated single-residue
PDB ligand, or SMILES; it generates 3D coordinates when needed, adds explicit
hydrogens, optionally optimizes with MMFF94s/UFF, then calls Meeko for PDBQT
parameterization. The Dock 0.7.1 guided web workflow provides non-destructive
structure inspection, user-reviewed receptor model/chain/component choices,
PDBFixer/OpenMM repair assessment, hydrogen placement at a selected pH,
optional ligand-state enumeration and PDBQT diagnostics. Local P2Rank 2.5.1
pocket prediction remains optional. Preparation files are stored locally under
the BioToolsKit jobs directory.

## Prepare a receptor

Input: a receptor PDB file.

```bash
biotoolskit-dock prepare-receptor \
  --input receptor.pdb \
  --output prepared_receptor.pdbqt
```

Meeko writes:
- `prepared_receptor.pdbqt` – rigid receptor for Vina.
- `prepared_receptor.meeko.json` – parameterized receptor metadata.
- `prepared_receptor.prepare.json` – BioToolsKit preparation report.
- `prepared_receptor.prepare.log` – original command and diagnostics.

By default, BioToolsKit tries Meeko's RDKit PDB parser first and automatically
retries with Meeko's bundled ProDy parser if the first parse/preparation attempt
fails. This handles some PDB files with interrupted or discontinuous residues
that the RDKit parser rejects. The preparation report records the parser
selected and each parser attempt; the preparation log preserves both sets of
diagnostics. The ProDy parser is included with Meeko 0.9.0, so no separate
ProDy package needs to be installed.

Select a parser explicitly when needed:

```bash
# Automatic: RDKit first, then bundled ProDy fallback (default)
biotoolskit-dock prepare-receptor --input receptor.pdb --output receptor.pdbqt

# Force the bundled ProDy parser
biotoolskit-dock prepare-receptor --input receptor.pdb --output receptor.pdbqt --parser prody

# Force the RDKit PDB parser
biotoolskit-dock prepare-receptor --input receptor.pdb --output receptor.pdbqt --parser rdkit
```

Meeko's parser options are documented in its
[receptor CLI reference](https://meeko.readthedocs.io/en/develop/rec_cli_options.html)
and [installation guide](https://meeko.readthedocs.io/en/develop/installation.html).

## Prepare a ligand from SDF, MOL2 or PDB

File inputs must contain exactly one ligand. PDB inputs must be an isolated
single-residue ligand; whole proteins and protein–ligand complexes are rejected.
PDB bond orders may be inferred from CONECT records and/or coordinates, so
verify connectivity and aromaticity. SDF or MOL2 is preferred when authoritative
bond orders are available. If coordinates are 2D or absent, RDKit generates a
deterministic 3D conformer. Explicit hydrogens are added before Meeko.

```bash
biotoolskit-dock prepare-ligand \
  --input ligand.sdf \
  --output prepared_ligand.pdbqt
```

By default RDKit attempts MMFF94s minimization and falls back to UFF when
MMFF94s parameters are unavailable. To skip minimization:

```bash
biotoolskit-dock prepare-ligand \
  --input ligand.sdf \
  --output prepared_ligand.pdbqt \
  --no-optimize
```

## Generate a ligand from SMILES

```bash
biotoolskit-dock prepare-ligand \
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
biotoolskit-dock dock \
  --receptor prepared_receptor.pdbqt \
  --ligand prepared_ligand.pdbqt \
  --center-x 10.0 --center-y 12.0 --center-z 8.0 \
  --size-x 20.0 --size-y 20.0 --size-z 20.0 \
  --cpu 4 \
  --exhaustiveness 8 \
  --num-modes 9
```

Each job uses a new directory under `biotoolskit_runs/` by default. Successful
docking produces `docked_poses.pdbqt`, a multi-model `docked_poses.pdb`, and
`best_affinity_complex.pdb` (the prepared receptor plus the ligand pose with
the lowest (most negative) Vina docking score). Vina and runner logs are also retained locally.
The structured `run.json` report is kept for diagnostics but is not exposed as
a downloadable artifact.

## Output and diagnostics

Preparation writes a `.prepare.log` and a `.prepare.json` report. Docking
writes all-pose PDB/PDBQT files, the best-affinity receptor–ligand complex PDB,
`runner.log`, `vina.log` and a private `run.json` report. Only the pose PDB,
pose PDBQT, complex PDB and diagnostic logs are downloadable through the local
job API. Non-zero process exit codes, missing outputs and timeouts are reported
as errors. Existing output files are not overwritten.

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

## Real docking integration validation

An opt-in integration test reproduces the 1IEP c-Abl–imatinib tutorial using
pinned input structures from an immutable AutoDock Vina repository commit. It
runs receptor preparation (including the RDKit-to-ProDy fallback), ligand
preparation, real Vina docking at exhaustiveness 32, Meeko pose export through
its Python API, and symmetry-corrected heavy-atom RMSD against the
crystallographic ligand.

The regular CI suite does not run this slower network-dependent test. To run
it locally, make sure the chemistry dependencies and a working Vina executable
are installed, then set the opt-in variable.

**Windows Command Prompt**
```bat
set "BIOTOOLSKIT_RUN_INTEGRATION=1"
python -m pytest -m integration -v
set "BIOTOOLSKIT_RUN_INTEGRATION="
```

**Linux/macOS**
```bash
export BIOTOOLSKIT_RUN_INTEGRATION=1
python -m pytest -m integration -v
unset BIOTOOLSKIT_RUN_INTEGRATION
```

The test needs internet access to download the two small example input files
from the pinned AutoDock Vina source commit, plus a working Vina executable.
It checks that at least one docked pose has a symmetry-corrected heavy-atom
RMSD below 2.0 Å. A passing result validates this reference system; it does
not establish accuracy for arbitrary proteins, ligands, protonation states,
or docking sites.

## Security boundary

The opt-in Local API binds only to 127.0.0.1. It uses exact Origin and Host
checks, one-time pairing, a process-scoped bearer token, request-size limits,
pairing rate-limits, bounded PDBQT inputs, generated per-job directories,
one-active-job scheduling, resource limits, subprocess cancellation, and
allowlisted result downloads. It never accepts arbitrary commands,
executable paths, or arbitrary filesystem paths.

## Development status

- [x] AutoDock Vina command wrapper
- [x] Receptor PDB preparation with Meeko
- [x] Ligand SDF, MOL2 and isolated PDB preparation with RDKit + Meeko
- [x] SMILES-to-3D ligand generation with RDKit + Meeko
- [x] Reports and logs for preparation and docking
- [x] Dock 0.7.2: authenticated non-destructive inspection, guided preparation and shared docking-box validation
- [x] Dock 0.7.3: receptor-aware docking-box overlap validation for API and CLI runs
- [x] Core and chemistry CI tests
- [x] Manual 1IEP–imatinib end-to-end redocking and crystallographic pose recovery
- [x] Opt-in 1IEP–imatinib redocking integration test with symmetry-corrected RMSD
- [x] Local API connection and one-time pairing
- [x] Authenticated local docking job API with isolated job directories
- [x] Job status, cancellation, artifact download and cleanup endpoints
- [x] Website pairing and connection UI
- [x] Website docking browser regression checks for bounds, confirmation and valid job submission
- [x] Website docking-job submission, progress, cancellation, results and cleanup UI
- [x] Browser-level Dock page regression tests (Playwright)
- [x] Website docking-job submission form
- [x] Windows setup script (CLI bootstrap; not a packaged desktop installer)
- [ ] Windows desktop installer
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

## Local API and docking jobs

The Local API is an opt-in local service. It binds only to IPv4 loopback
(127.0.0.1) and selects an available port by default. It does not listen on
the LAN or the public internet.

Start it from the activated runner environment with:

    biotoolskit-dock serve

The terminal prints the chosen localhost URL and a one-time pairing code. The
code expires after ten minutes, is accepted once, and is never placed in a URL
or written to request logs. The browser client must send the exact configured
website Origin. The default is https://biotoolskit.github.io.

For local website development, explicitly set the development origin:

    biotoolskit-dock serve --origin http://localhost:5173

The server rejects other origins and Host values, restricts CORS methods and
headers, limits pairing request bodies, rate-limits pairing attempts, and
issues a random in-memory bearer token after successful pairing. The token is
valid only while that runner process is alive. Restarting the runner requires
pairing again. The website initiates the connection only after a user gesture.

Current endpoints:
- GET /v1/health — service readiness and pairing state.
- POST /v1/pair — exchange the terminal pairing code for a session token.
- GET /v1/capabilities — authenticated API stage and enabled operations.
- POST /v1/structures/inspect — non-destructive local inspection of receptor PDB/mmCIF or ligand SDF/MOL2/PDB/SMILES input; returns an inventory and warnings without changing the structure.
- POST /v1/jobs — submit a local docking job using base64-encoded PDBQT file contents and validated settings.
- GET /v1/jobs/{job_id} — retrieve job state, affinity rows and available artifact names.
- POST /v1/jobs/{job_id}/cancel — cancel a queued or running job and terminate its Vina process.
- GET /v1/jobs/{job_id}/files/{filename} — download an allowlisted artifact after the job reaches a terminal state.
- POST /v1/jobs/{job_id}/cleanup — delete a completed, failed or cancelled job folder.

### Dock 0.7.1: guided structure preparation

Dock 0.7.1 expands structure inspection into a single reviewable preparation
workflow. The original upload is never modified. Every cleanup decision and
repair action is written to a separate audit report.

On Windows, run the optional structure-tools installer once from the cloned
repository:

    setup_structure_preparation.bat

On Linux/macOS:

    bash ./setup_structure_preparation.sh

The installers create a separate worker environment and install the pinned
PDBFixer, OpenMM and MolScrub dependencies alongside the existing chemistry
dependencies. They do not replace or modify the primary Dock environment.
Restart BioToolsKit Dock after installation. The authenticated capabilities
response reports whether the optional worker is available.

**Receptor workflow**
1. Inspect a PDB or mmCIF file and inventory models, chains, alternate
   locations, waters, ions, bound ligands/cofactors, modified residues and
   reference-sequence gaps where sequence metadata exists.
2. Select the coordinate model and chain set. Alternate locations require an
   explicit policy. Waters, ions and other heterogens are retained by default;
   users can choose to remove a component category or selected residue.
3. Review PDBFixer's missing-residue, missing-heavy-atom, terminal-atom and
   nonstandard-residue proposals. Missing-loop construction is off by default
   because it generates modeled coordinates rather than experimental data.
4. Choose whether to repair missing heavy atoms, rebuild sequence gaps, apply
   suggested nonstandard-residue substitutions, add hydrogens, and the pH used
   for hydrogen placement. Hydrogens are added with PDBFixer/OpenMM and their positions are relaxed using
   an OpenMM restrained minimization that keeps heavy-atom coordinates close to
   the selected repaired structure. This is a standard residue pKa-based
   preparation, not a constant-pH simulation.
5. Retained non-protein heterogens are restored after protein repair. Meeko
   prepares the selected receptor, accepts explicit residue-template overrides,
   and emits its parameterization metadata.
6. The final outputs include cleaned_receptor.pdb, prepared_receptor.pdbqt,
   receptor_cleaning_report.json, receptor_repair.json, Meeko metadata, a
   preparation report and a log. PDBQT QC checks atom records, finite partial
   charges, AutoDock atom types, and the ligand torsion tree where applicable.
   Outputs remain local and separate from the original input.

A structure containing multiple coordinate models must have one model
selected for ordinary single-receptor docking. Users who want ensemble docking
must prepare and dock each model independently. Retained ligands, metals,
waters and other cofactors are not guaranteed to be supported as Meeko receptor
templates; review Meeko diagnostics and explicitly remove or resolve unsupported
components rather than assuming they were silently handled.

**Ligand workflow**

Ligand inspection checks SDF/MOL2/isolated PDB/SMILES validity, fragments,
formal charge, stereochemistry and 3D coordinates. Optional MolScrub state
enumeration creates separate pH-dependent protomer/tautomer candidates. A sole
returned candidate is selected automatically; when multiple candidates are
returned, the user reviews and chooses one. RDKit prepares hydrogens and 3D
geometry and Meeko generates PDBQT using a selected charge model. The output
report records the charge model and PDBQT validation results. RDKit also
enumerates unassigned stereocentres into explicit stereoisomer candidates
alongside the protomer/tautomer microstates. Multiple chemical or stereochemical
candidates require an explicit user choice.

The default ligand charge model is Gasteiger. NAGL, Espaloma and zero-charge
modes are exposed by Meeko but may require their own installed optional
dependencies. A charge-model choice is not a substitute for chemical-state
review.

The runner still accepts prepared PDBQT only for the Vina docking-job endpoint.
Preparation output is explicitly transferred to Step 03 only after the user
selects Add to Step 03. The complete guided workflow is included in the
BioToolsKit Dock 0.7.1 release.

### Job input contract and limits

The job API accepts **prepared receptor and ligand PDBQT text only**. The
client sends the file contents as base64; it cannot submit local file paths,
output paths, command-line strings, or executable paths. Each input is limited
to 8 MiB and the combined inputs to 12 MiB. The JSON request body is limited
to 24 MiB.

The required settings keys are center_x, center_y, center_z, size_x, size_y,
and size_z. Optional keys are cpu, exhaustiveness, num_modes, energy_range,
min_rmsd, and seed. The API reports the detected logical CPU count and the effective job CPU
limit in the authenticated capabilities response. The website uses that local
runner value as the CPU-thread input maximum. The API validates finite numeric
values and bounds: the docking box must overlap the receptor's PDBQT
coordinate extent, each box dimension is 1–50 Å, CPU is from 1 to at most
8 cores (and never above the detected logical CPU count),
exhaustiveness 1–32,
modes 1–20, energy range 0–10, and minimum RMSD 0–5. The runner enforces a
one-hour maximum execution time and allows only one queued or running job.

Each request receives a generated job ID and its own directory under
%LOCALAPPDATA%/BioToolsKit/jobs/ on Windows (or the user's BioToolsKit data
directory on Linux/macOS). The API exposes only the allowlisted pose, log and
JSON report files. Job status is kept in memory for the lifetime of the runner
process. While the runner is running, a terminal job can be deleted through its
cleanup endpoint. If the runner is restarted, older job folders remain on disk
but their in-memory status records are lost; remove those old folders manually
from the BioToolsKit jobs directory. Do not restart the runner while a job is
running.

The docking-job submission endpoint still consumes prepared receptor and
ligand PDBQT files and a user-reviewed Vina search box. The Molecular Docking
Studio website exposes the guided structure-preparation workflow included in
Dock 0.7.1, alongside optional P2Rank pocket discovery.

Modern Chrome may prompt for Loopback Network Access when an HTTPS website
connects to \`127.0.0.1\`. That browser permission is separate from BioToolsKit
pairing. The website must initiate the connection from a user gesture and
handle permission denial or unsupported browser APIs gracefully.


## Dock 0.7.2 docking-box validation

The website begins with blank center/dimension fields and requires the user to
confirm the reviewed box. Changing any box field clears the confirmation.
P2Rank suggestions populate the same fields and still require user review
before docking.

## Dock 0.7.3 receptor-aware docking-box validation

The local Vina runner now parses prepared receptor PDBQT atom coordinates and
requires the user-defined search box to overlap the receptor's coordinate
extent on all three axes. This check is shared by API submissions and CLI
docking runs; it replaces the former arbitrary ±1000 Å center limit and
supports structures whose coordinate origin has been translated. The 1–50 Å
per-axis dimension limit and explicit website confirmation remain in place.
