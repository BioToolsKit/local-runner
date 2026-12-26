# BioToolsKit Dock architecture

## Current milestone (v0.3.0)

The local CLI contains three scientific stages:

1. **Receptor preparation:** Meeko reads a PDB receptor using its RDKit parser
   and writes a rigid receptor PDBQT plus Meeko's receptor JSON.
2. **Ligand preparation:** RDKit reads one SDF molecule or parses a SMILES
   string, ensures a 3D conformer and explicit hydrogens, and optionally
   minimizes the geometry with MMFF94s or UFF. Meeko writes ligand PDBQT.
3. **Docking:** AutoDock Vina runs against the prepared PDBQT files and a
   user-defined binding box.

External tools are called with argument arrays and \`shell=False\`. Every
preparation step writes a log and JSON report. Existing output files are not
overwritten.

The first local HTTP API milestone adds a connectivity and pairing layer but
does not yet submit scientific jobs.

## Local API security boundary

- The service binds only to \`127.0.0.1\`; the port is selected by the OS by
  default. It does not bind to \`0.0.0.0\`, a LAN address, or IPv6 wildcard.
- One exact website origin is allowed. The default is
  \`https://biotoolskit.github.io\`; HTTP is accepted only for explicit
  localhost development origins.
- Requests must include that exact \`Origin\` and the exact loopback \`Host\`
  header. This also reduces DNS-rebinding exposure.
- CORS permits only GET, POST and the Authorization/Content-Type headers.
- Pairing uses a short-lived, single-use random code displayed in the terminal.
  There are at most five attempts. Pairing returns a high-entropy bearer token
  held only in memory; it is never stored in a URL or server log.
- JSON request bodies are size-limited. No arbitrary command, executable path,
  or local filesystem path is accepted.
- The current API exposes health, pairing and capability discovery only.
  Job submission is explicitly disabled.
- Browser Local Network Access permission is a separate browser-enforced gate.
  The website must initiate the first loopback request from an explicit user
  action and handle permission denial.

### Connectivity endpoints

- \`GET /v1/health\`: unauthenticated readiness and pairing state.
- \`POST /v1/pair\`: exchange a one-time terminal code for a process-scoped
  bearer token.
- \`GET /v1/capabilities\`: authenticated stage and enabled-operation metadata.

## Next API milestone: isolated job lifecycle

Before enabling scientific operations, implement and test:

1. A job manager with a strict state machine and a bounded worker queue.
2. Browser file uploads into server-generated per-job directories; never accept
   arbitrary paths from the website.
3. Allow-listed receptor preparation, ligand preparation and docking actions
   with typed JSON schemas.
4. File-size and format validation, CPU and memory-aware quotas, concurrency
   limits and wall-clock timeouts.
5. Cancellation that terminates the actual child process, not just its future.
6. Job status/result endpoints, safe artifact downloads and automatic cleanup.
7. Tests for cross-job isolation, path traversal, malformed uploads, quota
   enforcement, cancellation and unauthorized requests.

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

## Desktop packaging milestone (planned)

Package reproducible Windows, Linux and macOS builds. Install or locate Vina
separately, verify its version and architecture, and present clear dependency
diagnostics. Add signing/update mechanisms only when the distribution process
is ready.

## Scientific validation milestone

The opt-in 1IEP c-Abl–imatinib redocking test runs receptor preparation
(including RDKit-to-ProDy fallback), ligand preparation, real Vina docking and
symmetry-corrected heavy-atom RMSD against the crystallographic ligand. It
validates that reference case only; it does not establish accuracy for
arbitrary proteins, ligands, protonation states, or docking sites.
