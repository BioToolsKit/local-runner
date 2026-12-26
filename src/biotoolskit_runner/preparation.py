"""Meeko/RDKit preparation helpers for AutoDock Vina.

Ligand files are normalized through RDKit before Meeko parameterization.
Protonation/tautomer choice and the docking site remain explicit user decisions.
"""
from __future__ import annotations

import importlib.metadata
import json
import math
import os
import re
import shutil
import subprocess
import tempfile
import time
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any

from .errors import (
    ConfigurationError,
    PreparationExecutionError,
    PreparationTimeoutError,
    InputValidationError,
)


@dataclass(frozen=True)
class PreparationResult:
    """Files created by one receptor or ligand preparation operation."""

    structure_type: str
    input_file: str
    output_file: str
    log_file: str
    report_file: str
    metadata_file: str | None
    meeko_version: str
    preparation_mode: str | None = None


def _import_rdkit() -> tuple[Any, Any]:
    try:
        from rdkit import Chem
        from rdkit.Chem import AllChem
    except ImportError as exc:
        raise ConfigurationError(
            "RDKit is required for ligand preparation. Install the chemistry "
            "dependencies with: python -m pip install -e '.[chemistry]'."
        ) from exc
    return Chem, AllChem


def _get_meeko_version() -> str:
    try:
        return importlib.metadata.version("meeko")
    except importlib.metadata.PackageNotFoundError as exc:
        raise ConfigurationError(
            "Meeko is required for PDBQT preparation. Install the chemistry "
            "dependencies with: python -m pip install -e '.[chemistry]'."
        ) from exc


def resolve_meeko_binary(
    structure_type: str,
    binary: str | Path | None = None,
) -> str:
    """Resolve the installed Meeko CLI without invoking a shell."""
    if structure_type not in {"receptor", "ligand"}:
        raise ValueError("structure_type must be 'receptor' or 'ligand'")
    env_name = (
        "BIOTOOLSKIT_MEEKO_RECEPTOR_BIN"
        if structure_type == "receptor"
        else "BIOTOOLSKIT_MEEKO_LIGAND_BIN"
    )
    candidate = str(binary).strip() if binary is not None else ""
    candidate = candidate or os.environ.get(env_name, "").strip()
    names = (
        [candidate] if candidate else
        (["mk_prepare_receptor.py", "mk_prepare_receptor", "mk_prepare_receptor.exe"]
         if structure_type == "receptor" else
         ["mk_prepare_ligand.py", "mk_prepare_ligand", "mk_prepare_ligand.exe"])
    )
    for name in names:
        if not name:
            continue
        path = Path(name).expanduser()
        if path.is_absolute() or path.parent != Path("."):
            resolved = path.resolve()
            if resolved.is_file():
                return str(resolved)
        else:
            found = shutil.which(name)
            if found:
                return str(Path(found).resolve())
    raise ConfigurationError(
        f"Meeko {structure_type} preparation command was not found. "
        "Install Meeko in the active BioToolsKit environment or set "
        f"{env_name} to the command's full path."
    )


def check_chemistry_dependencies() -> dict[str, str]:
    """Return versions and validate RDKit and Meeko command-line tools."""
    _import_rdkit()
    import rdkit

    meeko_version = _get_meeko_version()
    resolve_meeko_binary("receptor")
    resolve_meeko_binary("ligand")
    return {
        "rdkit": str(rdkit.__version__),
        "meeko": meeko_version,
        "receptor_preparation": "available",
        "ligand_preparation": "available",
    }


def _validate_input_file(
    value: str | Path,
    label: str,
    allowed_suffixes: set[str],
) -> Path:
    path = Path(value).expanduser().resolve()
    if not path.exists() or not path.is_file():
        raise InputValidationError(f"{label} file was not found: {path}")
    if path.suffix.lower() not in allowed_suffixes:
        allowed = ", ".join(sorted(allowed_suffixes))
        raise InputValidationError(
            f"{label} must use one of these extensions: {allowed}. Received: {path.suffix or '(none)'}"
        )
    if path.stat().st_size == 0:
        raise InputValidationError(f"{label} file is empty: {path}")
    return path


def _new_output_path(value: str | Path, expected_suffix: str) -> Path:
    path = Path(value).expanduser().resolve()
    if path.suffix.lower() != expected_suffix:
        raise InputValidationError(f"Output filename must end with {expected_suffix}.")
    if path.exists():
        raise InputValidationError(
            f"Refusing to overwrite an existing file: {path}. Choose a new output filename."
        )
    path.parent.mkdir(parents=True, exist_ok=True)
    return path


def _ensure_auxiliary_paths_available(paths: list[Path]) -> None:
    existing = [str(path) for path in paths if path.exists()]
    if existing:
        raise InputValidationError(
            "Refusing to overwrite existing preparation files: "
            + ", ".join(existing)
            + ". Choose another output basename or move the previous files."
        )


def _run_meeko(
    command: list[str],
    log_file: Path,
    timeout_seconds: int,
    operation: str,
) -> tuple[str, str]:
    if timeout_seconds < 1:
        raise InputValidationError("Preparation timeout must be at least one second.")
    started = time.monotonic()
    try:
        completed = subprocess.run(
            command,
            capture_output=True,
            text=True,
            check=False,
            timeout=timeout_seconds,
            shell=False,
        )
    except subprocess.TimeoutExpired as exc:
        stdout = exc.stdout.decode(errors="replace") if isinstance(exc.stdout, bytes) else (exc.stdout or "")
        stderr = exc.stderr.decode(errors="replace") if isinstance(exc.stderr, bytes) else (exc.stderr or "")
        log_file.write_text(
            f"{operation} timed out after {timeout_seconds} seconds.\n"
            f"Elapsed: {time.monotonic() - started:.2f} seconds\n\n"
            f"STDOUT:\n{stdout}\n\nSTDERR:\n{stderr}\n",
            encoding="utf-8",
        )
        raise PreparationTimeoutError(
            f"{operation} exceeded the {timeout_seconds}-second time limit. See {log_file}."
        ) from exc
    except OSError as exc:
        raise ConfigurationError(f"Could not start {operation}: {exc}") from exc

    stdout = completed.stdout or ""
    stderr = completed.stderr or ""
    log_file.write_text(
        f"COMMAND: {command!r}\n"
        f"EXIT CODE: {completed.returncode}\n"
        f"ELAPSED: {time.monotonic() - started:.2f} seconds\n\n"
        f"STDOUT:\n{stdout}\n\nSTDERR:\n{stderr}\n",
        encoding="utf-8",
    )
    if completed.returncode != 0:
        details = (stderr.strip() or stdout.strip() or "No diagnostic text was returned.")
        raise PreparationExecutionError(
            f"{operation} failed with exit code {completed.returncode}: {details[-1600:]}. "
            f"See {log_file}."
        )
    return stdout, stderr


def _validate_created_pdbqt(path: Path, label: str) -> None:
    if not path.exists() or not path.is_file() or path.stat().st_size == 0:
        raise PreparationExecutionError(
            f"Meeko reported success but did not create a non-empty {label} PDBQT file: {path}"
        )
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        has_atoms = any(line.startswith(("ATOM  ", "HETATM")) for line in handle)
    if not has_atoms:
        raise PreparationExecutionError(
            f"The generated {label} PDBQT file contains no ATOM/HETATM records: {path}"
        )



def _pdbqt_quality_control(
    path: Path,
    structure_type: str,
    *,
    expected_formal_charge: int | None = None,
) -> dict[str, Any]:
    """Validate PDBQT atom records, finite charges, atom types and ligand torsions."""
    allowed_types = {
        "C", "A", "N", "NA", "NS", "O", "OA", "OS", "S", "SA", "P",
        "F", "Cl", "Br", "I", "H", "HD", "HS", "B", "Si", "Mg",
        "Mn", "Zn", "Ca", "Fe", "Cu", "Co", "Ni", "Se", "W", "TZ",
        "G0", "G1", "G2", "G3", "CG0", "CG1", "CG2", "CG3",
    }
    atom_count = 0
    atom_types: set[str] = set()
    invalid_types: list[str] = []
    unrecognized_types: set[str] = set()
    nonfinite_charges: list[int] = []
    charge_sum = 0.0
    branch_depth = 0
    root_depth = 0
    branch_errors: list[str] = []
    torsdof_values: list[int] = []
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for line_number, line in enumerate(handle, start=1):
            if line.startswith(("ATOM  ", "HETATM")):
                fields = line.split()
                atom_count += 1
                if len(fields) < 2:
                    invalid_types.append(f"line {line_number}: missing atom type/charge")
                    continue
                atom_type = fields[-1]
                atom_types.add(atom_type)
                if not atom_type or not re.fullmatch(r"[A-Za-z][A-Za-z0-9]{0,3}", atom_type):
                    invalid_types.append(f"line {line_number}: malformed or missing AutoDock atom type")
                elif atom_type not in allowed_types:
                    # Preserve valid/custom Meeko extensions in the output.
                    # An unfamiliar type is a compatibility warning, not a
                    # reason to discard an otherwise valid PDBQT artifact.
                    unrecognized_types.add(atom_type)
                try:
                    charge = float(fields[-2])
                    if not math.isfinite(charge):
                        nonfinite_charges.append(line_number)
                    else:
                        charge_sum += charge
                except (ValueError, OverflowError):
                    nonfinite_charges.append(line_number)
            elif line.startswith("BRANCH"):
                branch_depth += 1
            elif line.startswith("ENDBRANCH"):
                branch_depth -= 1
                if branch_depth < 0:
                    branch_errors.append(f"line {line_number}: ENDBRANCH without BRANCH")
                    branch_depth = 0
            elif line.startswith("ROOT"):
                root_depth += 1
            elif line.startswith("ENDROOT"):
                root_depth -= 1
                if root_depth < 0:
                    branch_errors.append(f"line {line_number}: ENDROOT without ROOT")
                    root_depth = 0
            elif line.startswith("TORSDOF"):
                fields = line.split()
                if len(fields) >= 2:
                    try:
                        torsdof_values.append(int(fields[1]))
                    except ValueError:
                        branch_errors.append(f"line {line_number}: invalid TORSDOF value")

    fatal_errors: list[str] = []
    warnings: list[str] = []
    if atom_count == 0:
        fatal_errors.append("PDBQT contains no ATOM/HETATM records.")
    if nonfinite_charges:
        fatal_errors.append(
            f"{len(nonfinite_charges)} atom record(s) contain missing or non-finite partial charges."
        )
    if invalid_types:
        fatal_errors.append(
            f"{len(invalid_types)} atom record(s) contain malformed or missing AutoDock atom types."
        )
    if unrecognized_types:
        warnings.append(
            "Unrecognized/custom AutoDock atom types were emitted and need downstream-engine compatibility review: "
            + ", ".join(sorted(unrecognized_types))
        )
    if structure_type == "ligand":
        if branch_depth != 0 or root_depth != 0 or branch_errors:
            fatal_errors.append("Ligand PDBQT ROOT/BRANCH records are unbalanced.")
        if len(torsdof_values) != 1 or (torsdof_values and torsdof_values[0] < 0):
            fatal_errors.append("Ligand PDBQT must contain exactly one non-negative TORSDOF record.")
    if expected_formal_charge is not None and abs(charge_sum - expected_formal_charge) > 0.15:
        warnings.append(
            "The sum of PDBQT partial charges differs from the RDKit formal charge; review the selected charge model."
        )
    return {
        "status": "failed" if fatal_errors else ("passed_with_warnings" if warnings else "passed"),
        "ready_for_user_review": not fatal_errors,
        "atom_count": atom_count,
        "atom_types": sorted(atom_types),
        "unsupported_atom_types": invalid_types,
        "unrecognized_atom_types": sorted(unrecognized_types),
        "partial_charge_sum": round(charge_sum, 6),
        "nonfinite_charge_lines": nonfinite_charges,
        "torsdof": torsdof_values[0] if len(torsdof_values) == 1 else None,
        "open_branch_count": branch_depth,
        "branch_errors": branch_errors,
        "fatal_errors": fatal_errors,
        "warnings": warnings,
    }

def _write_report(
    report_file: Path,
    structure_type: str,
    input_file: Path,
    output_file: Path,
    log_file: Path,
    metadata_file: Path | None,
    meeko_version: str,
    details: dict[str, Any],
) -> None:
    report = {
        "schema_version": 1,
        "status": "completed",
        "structure_type": structure_type,
        "input_file": str(input_file),
        "output_file": str(output_file),
        "log_file": str(log_file),
        "metadata_file": str(metadata_file) if metadata_file else None,
        "meeko_version": meeko_version,
        **details,
    }
    report_file.write_text(json.dumps(report, indent=2), encoding="utf-8")


def prepare_receptor(
    input_file: str | Path,
    output_file: str | Path,
    *,
    meeko_binary: str | Path | None = None,
    timeout_seconds: int = 900,
    parser: str = "auto",
    template_overrides: str | None = None,
) -> PreparationResult:
    """Prepare a rigid PDB receptor with Meeko.

    Auto mode first uses Meeko's RDKit PDB parser and retries with Meeko's
    bundled ProDy parser if RDKit-based parsing fails. A separate ProDy
    installation is not required.
    """
    if parser not in {"auto", "rdkit", "prody"}:
        raise InputValidationError("Receptor parser must be one of: auto, rdkit, prody.")
    if template_overrides is not None and (
        not isinstance(template_overrides, str) or len(template_overrides) > 4096
    ):
        raise InputValidationError("Receptor template overrides must be a string no longer than 4096 characters.")

    source = _validate_input_file(input_file, "Receptor", {".pdb"})
    with source.open("r", encoding="utf-8", errors="replace") as handle:
        if not any(line.startswith(("ATOM  ", "HETATM")) for line in handle):
            raise InputValidationError("Receptor PDB contains no ATOM/HETATM records.")

    output = _new_output_path(output_file, ".pdbqt")
    log_file = output.with_suffix(".prepare.log")
    report_file = output.with_suffix(".prepare.json")
    metadata_file = output.with_name(output.stem + ".meeko.json")
    _ensure_auxiliary_paths_available([log_file, report_file, metadata_file])

    binary = resolve_meeko_binary("receptor", meeko_binary)
    meeko_version = _get_meeko_version()
    parser_plan = ["rdkit", "prody"] if parser == "auto" else [parser]
    attempt_records: list[dict[str, str]] = []
    selected_parser: str | None = None
    last_error: PreparationExecutionError | None = None
    timeout_error: PreparationTimeoutError | None = None

    for parser_name in parser_plan:
        with tempfile.TemporaryDirectory(
            prefix=f".{output.stem}.{parser_name}.",
            dir=str(output.parent),
        ) as temporary_directory:
            temporary_dir = Path(temporary_directory)
            temporary_output = temporary_dir / "prepared_receptor.pdbqt"
            temporary_metadata = temporary_dir / "prepared_receptor.json"
            temporary_log = temporary_dir / "attempt.log"
            parser_option = "--read_pdb" if parser_name == "rdkit" else "--read_with_prody"
            command = [
                binary,
                parser_option, str(source),
                "--write_pdbqt", str(temporary_output),
                "--write_json", str(temporary_metadata),
            ]
            if template_overrides:
                command.extend(["--set_template", template_overrides])
            try:
                _run_meeko(
                    command,
                    temporary_log,
                    timeout_seconds,
                    f"Meeko receptor preparation ({parser_name} parser)",
                )
                _validate_created_pdbqt(temporary_output, "receptor")
                if not temporary_metadata.exists() or temporary_metadata.stat().st_size == 0:
                    raise PreparationExecutionError(
                        "Meeko produced receptor PDBQT but its parameterization JSON is missing."
                    )

                temporary_output.replace(output)
                temporary_metadata.replace(metadata_file)
                selected_parser = parser_name
                attempt_status = "SUCCESS"
                attempt_error = ""
            except PreparationTimeoutError as exc:
                timeout_error = exc
                attempt_status = "TIMED OUT"
                attempt_error = str(exc)
            except PreparationExecutionError as exc:
                last_error = exc
                attempt_status = "FAILED"
                attempt_error = str(exc)

            log_contents = (
                temporary_log.read_text(encoding="utf-8", errors="replace")
                if temporary_log.exists()
                else attempt_error
            )
            attempt_records.append({
                "parser": parser_name,
                "status": attempt_status,
                "diagnostics": log_contents,
            })

        # A timeout is not a parser compatibility failure; do not start a
        # second long-running preparation attempt.
        if timeout_error is not None or selected_parser is not None:
            break

    with log_file.open("w", encoding="utf-8") as handle:
        handle.write(f"Input receptor: {source}\n")
        handle.write(f"Requested parser: {parser}\n")
        for attempt in attempt_records:
            handle.write(
                f"\n===== {attempt['parser'].upper()} PARSER: {attempt['status']} =====\n"
            )
            handle.write(attempt["diagnostics"])
            if not attempt["diagnostics"].endswith("\n"):
                handle.write("\n")

    if timeout_error is not None:
        raise PreparationTimeoutError(
            f"Meeko receptor preparation timed out. Review {log_file}."
        ) from timeout_error
    if selected_parser is None:
        attempted = ", ".join(record["parser"] for record in attempt_records)
        details = str(last_error) if last_error else "No parser attempt completed."
        raise PreparationExecutionError(
            f"Meeko receptor preparation failed using parser(s): {attempted}. "
            f"{details} Review {log_file}."
        ) from last_error

    quality_control = _pdbqt_quality_control(output, "receptor")
    if quality_control["fatal_errors"]:
        raise PreparationExecutionError(
            "Generated receptor PDBQT failed quality control: "
            + "; ".join(quality_control["fatal_errors"])
        )

    preparation_mode = (
        "Meeko --read_pdb (RDKit PDB parser)"
        if selected_parser == "rdkit"
        else "Meeko --read_with_prody (bundled ProDy PDB parser)"
    )
    _write_report(
        report_file, "receptor", source, output, log_file, metadata_file,
        meeko_version,
        {
            "input_format": "PDB",
            "requested_parser": parser,
            "selected_parser": selected_parser,
            "parser_attempts": [
                {"parser": item["parser"], "status": item["status"]}
                for item in attempt_records
            ],
            "preparation_mode": preparation_mode,
            "template_overrides": template_overrides,
            "quality_control": quality_control,
            "notes": [
                "No automatic binding-site prediction was performed.",
                "Review waters, ions, cofactors, missing residues and alternate locations before docking.",
                "Review Meeko's receptor JSON and preparation log for structural warnings.",
                "The ProDy parser is bundled with Meeko; no separate ProDy installation is required.",
            ],
        },
    )
    return PreparationResult(
        "receptor", str(source), str(output), str(log_file),
        str(report_file), str(metadata_file), meeko_version, preparation_mode,
    )


def _optimize_ligand(molecule: Any, all_chem: Any, max_iterations: int) -> str:
    if all_chem.MMFFHasAllMoleculeParams(molecule):
        status = all_chem.MMFFOptimizeMolecule(
            molecule, mmffVariant="MMFF94s", maxIters=max_iterations
        )
        return "MMFF94s" if status == 0 else "MMFF94s (optimization did not converge)"
    if all_chem.UFFHasAllMoleculeParams(molecule):
        status = all_chem.UFFOptimizeMolecule(molecule, maxIters=max_iterations)
        return "UFF" if status == 0 else "UFF (optimization did not converge)"
    raise InputValidationError(
        "RDKit could not assign MMFF94s or UFF parameters to this ligand. "
        "Check its elements, valence and charge, or prepare it externally and provide PDBQT."
    )


def _ensure_3d_explicit_hydrogens(
    molecule: Any,
    chem: Any,
    all_chem: Any,
    *,
    seed: int,
    optimize: bool,
    max_iterations: int,
) -> tuple[Any, bool, str | None]:
    if seed < 1 or seed > 2_147_483_647:
        raise InputValidationError("Conformer seed must be between 1 and 2147483647.")
    if max_iterations < 1:
        raise InputValidationError("Optimization iterations must be at least 1.")

    generated_3d = not (
        molecule.GetNumConformers() > 0 and molecule.GetConformer().Is3D()
    )
    if generated_3d:
        molecule = chem.RemoveHs(molecule)
        molecule.RemoveAllConformers()
        molecule = chem.AddHs(molecule)
        parameters = all_chem.ETKDGv3()
        parameters.randomSeed = seed
        status = all_chem.EmbedMolecule(molecule, parameters)
        if status != 0:
            raise InputValidationError(
                "RDKit could not generate a 3D conformer for this ligand. "
                "Check its structure, stereochemistry, charge and flexibility."
            )
    else:
        molecule = chem.AddHs(molecule, addCoords=True)

    if molecule.GetNumConformers() == 0:
        raise InputValidationError("Ligand has no 3D conformer after coordinate generation.")
    conformer = molecule.GetConformer()
    for atom_index in range(molecule.GetNumAtoms()):
        point = conformer.GetAtomPosition(atom_index)
        if not all(math.isfinite(value) for value in (point.x, point.y, point.z)):
            raise InputValidationError("Ligand contains non-finite 3D coordinates.")

    force_field = _optimize_ligand(molecule, all_chem, max_iterations) if optimize else None
    return molecule, generated_3d, force_field


def _write_normalized_sdf(molecule: Any, chem: Any, output_file: Path) -> None:
    writer = chem.SDWriter(str(output_file))
    if writer is None:
        raise PreparationExecutionError(f"Could not create normalized SDF file: {output_file}")
    try:
        writer.write(molecule)
    finally:
        writer.close()
    if not output_file.exists() or output_file.stat().st_size == 0:
        raise PreparationExecutionError(f"RDKit did not write a non-empty SDF file: {output_file}")


def _prepare_ligand_molecule(
    molecule: Any,
    *,
    name: str,
    seed: int,
    optimize: bool,
    max_iterations: int,
) -> tuple[Any, bool, str | None]:
    chem, all_chem = _import_rdkit()
    if molecule is None:
        raise InputValidationError("RDKit could not parse the ligand structure.")
    if molecule.GetNumAtoms() == 0:
        raise InputValidationError("Ligand contains no atoms.")
    molecule, generated_3d, force_field = _ensure_3d_explicit_hydrogens(
        molecule, chem, all_chem, seed=seed,
        optimize=optimize, max_iterations=max_iterations,
    )
    molecule.SetProp("_Name", name)
    return molecule, generated_3d, force_field


def _load_single_ligand_file(source: Path, input_format: str, chem: Any) -> Any:
    """Read exactly one ligand from SDF, MOL2 or an isolated single-residue PDB."""
    normalized = input_format.lower().lstrip(".")
    try:
        text = source.read_text(encoding="utf-8-sig")
    except (OSError, UnicodeDecodeError) as exc:
        raise InputValidationError(f"Could not read ligand {normalized.upper()} file: {exc}") from exc

    if normalized == "sdf":
        try:
            supplier = chem.SDMolSupplier(str(source), sanitize=True, removeHs=False)
            molecules = list(supplier)
        except Exception as exc:
            raise InputValidationError(f"Could not read ligand SDF: {exc}") from exc
        if len(molecules) != 1:
            raise InputValidationError(
                f"SDF input must contain exactly one molecule; found {len(molecules)} records."
            )
        molecule = molecules[0]
        if molecule is None:
            raise InputValidationError("RDKit could not parse the molecule in the SDF file.")
        return molecule

    if normalized == "mol2":
        if text.count("@<TRIPOS>MOLECULE") != 1:
            raise InputValidationError("MOL2 input must contain exactly one @<TRIPOS>MOLECULE record.")
        try:
            molecule = chem.MolFromMol2Block(
                text, sanitize=True, removeHs=False, cleanupSubstructures=True
            )
        except Exception as exc:
            raise InputValidationError(f"Could not parse ligand MOL2: {exc}") from exc
        if molecule is None:
            raise InputValidationError(
                "RDKit could not parse the MOL2 molecule. Check its atom types, bond table and Tripos sections."
            )
        return molecule

    if normalized == "pdb":
        if sum(line.startswith("MODEL ") for line in text.splitlines()) > 1:
            raise InputValidationError(
                "Ligand PDB input must contain one coordinate model. Split the desired model into its own file first."
            )
        if not any(line.startswith(("ATOM  ", "HETATM")) for line in text.splitlines()):
            raise InputValidationError("Ligand PDB contains no ATOM/HETATM coordinate records.")
        try:
            molecule = chem.MolFromPDBBlock(
                text, sanitize=True, removeHs=False, proximityBonding=True
            )
        except Exception as exc:
            raise InputValidationError(f"Could not parse ligand PDB: {exc}") from exc
        if molecule is None:
            raise InputValidationError(
                "RDKit could not parse the ligand PDB. Supply an isolated ligand residue with valid coordinates."
            )
        residue_keys = set()
        for atom in molecule.GetAtoms():
            if atom.GetAtomicNum() <= 1:
                continue
            info = atom.GetPDBResidueInfo()
            if info is not None:
                residue_keys.add((
                    info.GetChainId(),
                    info.GetResidueNumber(),
                    info.GetInsertionCode(),
                    info.GetResidueName().strip(),
                ))
        if len(residue_keys) != 1:
            raise InputValidationError(
                "Ligand PDB must contain exactly one non-hydrogen residue. "
                "Do not upload a whole protein or protein–ligand complex as the ligand."
            )
        return molecule

    raise InputValidationError("Ligand file format must be SDF, MOL2 or PDB.")


def prepare_ligand_from_file(
    input_file: str | Path,
    output_file: str | Path,
    *,
    input_format: str | None = None,
    meeko_binary: str | Path | None = None,
    timeout_seconds: int = 600,
    optimize: bool = True,
    seed: int = 2026,
    max_iterations: int = 500,
    charge_model: str = "gasteiger",
) -> PreparationResult:
    """Prepare one SDF, MOL2 or isolated ligand PDB structure into PDBQT."""
    source_path = Path(input_file).expanduser()
    normalized_format = (
        input_format.lower().lstrip(".")
        if isinstance(input_format, str) and input_format.strip()
        else source_path.suffix.lower().lstrip(".")
    )
    suffixes = {"sdf": ".sdf", "mol2": ".mol2", "pdb": ".pdb"}
    if normalized_format not in suffixes:
        raise InputValidationError("Ligand file format must be SDF, MOL2 or PDB.")
    source = _validate_input_file(input_file, "Ligand", {suffixes[normalized_format]})
    if charge_model not in {"gasteiger", "nagl", "espaloma", "zero"}:
        raise InputValidationError("Ligand charge_model must be gasteiger, nagl, espaloma, or zero.")
    output = _new_output_path(output_file, ".pdbqt")
    _ensure_auxiliary_paths_available([
        output.with_suffix(".prepare.log"),
        output.with_suffix(".prepare.json"),
        output.with_name(output.stem + ".normalized.sdf"),
    ])
    chem, _ = _import_rdkit()
    molecule = _load_single_ligand_file(source, normalized_format, chem)
    molecule, generated_3d, force_field = _prepare_ligand_molecule(
        molecule, name=source.stem, seed=seed,
        optimize=optimize, max_iterations=max_iterations,
    )
    return _run_ligand_meeko(
        molecule, source, output, chem, meeko_binary, timeout_seconds,
        input_format=normalized_format.upper(), generated_3d=generated_3d,
        force_field=force_field, optimize=optimize, seed=seed,
        charge_model=charge_model,
    )


def prepare_ligand_from_sdf(
    input_file: str | Path,
    output_file: str | Path,
    *,
    meeko_binary: str | Path | None = None,
    timeout_seconds: int = 600,
    optimize: bool = True,
    seed: int = 2026,
    max_iterations: int = 500,
    charge_model: str = "gasteiger",
) -> PreparationResult:
    """Prepare exactly one molecule from SDF into a ligand PDBQT file."""
    return prepare_ligand_from_file(
        input_file, output_file, input_format="sdf",
        meeko_binary=meeko_binary, timeout_seconds=timeout_seconds,
        optimize=optimize, seed=seed, max_iterations=max_iterations,
        charge_model=charge_model,
    )


def prepare_ligand_from_mol2(
    input_file: str | Path, output_file: str | Path, **options: Any
) -> PreparationResult:
    """Prepare one MOL2 ligand into PDBQT."""
    return prepare_ligand_from_file(input_file, output_file, input_format="mol2", **options)


def prepare_ligand_from_pdb(
    input_file: str | Path, output_file: str | Path, **options: Any
) -> PreparationResult:
    """Prepare one isolated single-residue PDB ligand into PDBQT."""
    return prepare_ligand_from_file(input_file, output_file, input_format="pdb", **options)


def prepare_ligand_from_smiles(
    smiles: str,
    output_file: str | Path,
    *,
    name: str = "ligand",
    meeko_binary: str | Path | None = None,
    timeout_seconds: int = 600,
    optimize: bool = True,
    seed: int = 2026,
    max_iterations: int = 500,
    charge_model: str = "gasteiger",
) -> PreparationResult:
    """Generate a 3D ligand from SMILES and parameterize it using Meeko."""
    if charge_model not in {"gasteiger", "nagl", "espaloma", "zero"}:
        raise InputValidationError("Ligand charge_model must be gasteiger, nagl, espaloma, or zero.")
    if not smiles or not smiles.strip():
        raise InputValidationError("SMILES string cannot be empty.")
    if not name or not name.strip():
        raise InputValidationError("Ligand name cannot be empty.")
    output = _new_output_path(output_file, ".pdbqt")
    _ensure_auxiliary_paths_available([
        output.with_suffix(".prepare.log"),
        output.with_suffix(".prepare.json"),
        output.with_name(output.stem + ".normalized.sdf"),
    ])
    chem, _ = _import_rdkit()
    try:
        molecule = chem.MolFromSmiles(smiles.strip())
    except Exception as exc:
        raise InputValidationError(f"RDKit could not parse the SMILES string: {exc}") from exc
    if molecule is None:
        raise InputValidationError("RDKit could not parse the SMILES string. Check its syntax and valence.")

    molecule, generated_3d, force_field = _prepare_ligand_molecule(
        molecule, name=name.strip(), seed=seed,
        optimize=optimize, max_iterations=max_iterations,
    )
    normalized_sdf = output.with_name(output.stem + ".normalized.sdf")
    _write_normalized_sdf(molecule, chem, normalized_sdf)
    return _run_ligand_meeko(
        molecule, normalized_sdf, output, chem, meeko_binary, timeout_seconds,
        input_format="SMILES", generated_3d=generated_3d,
        force_field=force_field, optimize=optimize, seed=seed,
        original_smiles=smiles.strip(),
        charge_model=charge_model,
    )


def _run_ligand_meeko(
    molecule: Any,
    source: Path,
    output: Path,
    chem: Any,
    meeko_binary: str | Path | None,
    timeout_seconds: int,
    *,
    input_format: str,
    generated_3d: bool,
    force_field: str | None,
    optimize: bool,
    seed: int,
    original_smiles: str | None = None,
    charge_model: str = "gasteiger",
) -> PreparationResult:
    meeko_binary_path = resolve_meeko_binary("ligand", meeko_binary)
    meeko_version = _get_meeko_version()
    normalized_sdf = output.with_name(output.stem + ".normalized.sdf")
    if source.resolve() != normalized_sdf.resolve():
        _write_normalized_sdf(molecule, chem, normalized_sdf)
    log_file = output.with_suffix(".prepare.log")
    report_file = output.with_suffix(".prepare.json")
    command = [
        meeko_binary_path,
        "-i", str(normalized_sdf),
        "-o", str(output),
        "--charge_model", charge_model,
    ]
    _run_meeko(command, log_file, timeout_seconds, "Meeko ligand preparation")
    _validate_created_pdbqt(output, "ligand")
    quality_control = _pdbqt_quality_control(
        output, "ligand",
        expected_formal_charge=int(sum(atom.GetFormalCharge() for atom in molecule.GetAtoms())),
    )
    if quality_control["fatal_errors"]:
        raise PreparationExecutionError(
            "Generated ligand PDBQT failed quality control: "
            + "; ".join(quality_control["fatal_errors"])
        )
    _write_report(
        report_file, "ligand", source, output, log_file, None,
        meeko_version,
        {
            "input_format": input_format,
            "original_smiles": original_smiles,
            "generated_3d_coordinates": generated_3d,
            "explicit_hydrogens": True,
            "force_field_optimization": force_field if optimize else "not requested",
            "conformer_seed": seed,
            "charge_model": charge_model,
            "quality_control": quality_control,
            "notes": [
                "No pH-based protonation or tautomer enumeration was performed.",
                "Formal charges and stereochemistry were taken from the supplied molecular representation.",
                "Confirm ligand protonation, tautomer and stereochemistry before interpreting docking scores.",
                *(
                    ["PDB input may not encode full bond orders. RDKit used CONECT records and/or coordinate-based proximity bonding; verify connectivity, aromaticity and stereochemistry."]
                    if input_format == "PDB" else []
                ),
                *(
                    ["MOL2 atom and bond typing was interpreted by RDKit; review the normalized SDF and Meeko diagnostics before docking."]
                    if input_format == "MOL2" else []
                ),
            ],
        },
    )
    return PreparationResult(
        "ligand", str(source), str(output), str(log_file),
        str(report_file), None, meeko_version,
    )
