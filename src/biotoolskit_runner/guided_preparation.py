"""Guided, reviewable receptor cleanup and ligand-state enumeration.

The main runner keeps structure edits local and non-destructive.  PDBFixer and
MolScrub are invoked through a small optional worker environment so OpenMM and
ligand-state dependencies do not have to be installed into the Dock runner's
active environment.
"""
from __future__ import annotations

import base64
import importlib.metadata
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

from .structure_inspection import inspect_protein_structure


_MAX_WORKER_SECONDS = 900
_WATER_NAMES = {"HOH", "WAT", "H2O", "DOD"}
_ION_ELEMENTS = {
    "LI", "NA", "K", "RB", "CS", "MG", "CA", "SR", "BA", "MN", "FE",
    "CO", "NI", "CU", "ZN", "CD", "HG", "F", "CL", "BR", "I",
}
_PROTEIN_RESIDUES = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS",
    "ILE", "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR",
    "SEC", "PYL", "MSE", "HID", "HIE", "HIP",
}


def _version(distribution: str) -> str | None:
    try:
        return importlib.metadata.version(distribution)
    except importlib.metadata.PackageNotFoundError:
        return None


def _worker_python() -> str | None:
    configured = os.environ.get("BIOTOOLSKIT_STRUCTURE_TOOLS_PYTHON", "").strip()
    if not configured:
        if os.name == "nt":
            config_path = Path(os.environ.get("LOCALAPPDATA", Path.home() / "AppData/Local")) / "BioToolsKit" / "Dock" / "structure-tools.json"
        else:
            config_path = Path(os.environ.get("XDG_CONFIG_HOME", Path.home() / ".config")) / "biotoolskit-dock" / "structure-tools.json"
        try:
            configured = str(json.loads(config_path.read_text(encoding="utf-8")).get("python_executable", "")).strip()
        except (OSError, ValueError, TypeError):
            configured = ""
    if configured and Path(configured).is_file():
        return str(Path(configured).resolve())
    # Developer/CI environments may install the pinned optional extra directly.
    try:
        import importlib.util
        if (
            importlib.util.find_spec("pdbfixer")
            and importlib.util.find_spec("openmm")
            and importlib.util.find_spec("molscrub")
        ):
            return sys.executable
    except (ImportError, ValueError):
        pass
    return None


def structure_tools_status() -> dict[str, Any]:
    worker = _worker_python()
    versions: dict[str, str] = {}
    if worker is not None:
        current_interpreter = Path(worker).resolve() == Path(sys.executable).resolve()
        if current_interpreter:
            # The optional tools are installed in the API environment itself.
            # Read distribution metadata in-process instead of starting Python again.
            names = ("pdbfixer", "openmm", "molscrub", "rdkit", "gemmi")
            versions = {
                name: version
                for name in names
                if (version := _version(name)) is not None
            }
        else:
            # A separately configured worker environment must be queried using
            # that interpreter so reported capabilities match the actual worker.
            probe = "import importlib.metadata as m, json; names=('pdbfixer','openmm','molscrub','rdkit','gemmi'); out={}; [out.__setitem__(n,m.version(n)) for n in names if m.packages_distributions().get(n)]; print(json.dumps(out))"
            try:
                completed = subprocess.run([worker, "-c", probe], capture_output=True, text=True, check=False, timeout=15, shell=False)
                if completed.returncode == 0:
                    versions = json.loads(completed.stdout.strip() or "{}")
            except (OSError, subprocess.TimeoutExpired, ValueError):
                versions = {}
    receptor_enabled = bool(worker and versions.get("pdbfixer") and versions.get("openmm") and versions.get("gemmi"))
    ligand_enabled = bool(worker and versions.get("molscrub") and versions.get("rdkit"))
    return {
        "worker_available": receptor_enabled or ligand_enabled,
        "worker_python": worker,
        "pdbfixer_version": versions.get("pdbfixer"),
        "openmm_version": versions.get("openmm"),
        "molscrub_version": versions.get("molscrub"),
        "receptor_repair_enabled": receptor_enabled,
        "ligand_state_enumeration_enabled": ligand_enabled,
        "setup_instructions": "Run setup_structure_preparation.bat on Windows or setup_structure_preparation.sh on Linux/macOS, then restart BioToolsKit Dock.",
    }


def _run_worker(
    operation: str,
    input_path: Path,
    output_path: Path,
    options: dict[str, Any],
    *,
    timeout_seconds: int = _MAX_WORKER_SECONDS,
) -> dict[str, Any]:
    worker = _worker_python()
    if worker is None:
        raise RuntimeError(
            "The optional Dock structure-preparation tools are not installed. "
            "Run the BioToolsKit Dock structure-preparation installer and restart Dock."
        )
    output_path.parent.mkdir(parents=True, exist_ok=True)
    options_path = output_path.parent / f".{output_path.stem}.{operation}.options.json"
    options_path.write_text(json.dumps(options, separators=(",", ":")), encoding="utf-8")
    try:
        completed = subprocess.run(
            [
                worker, "-m", "biotoolskit_runner.structure_worker",
                operation, str(input_path), str(output_path), str(options_path),
            ],
            capture_output=True,
            text=True,
            check=False,
            timeout=timeout_seconds,
            shell=False,
            cwd=str(output_path.parent),
        )
    except subprocess.TimeoutExpired as exc:
        raise RuntimeError(f"Structure worker timed out after {timeout_seconds} seconds.") from exc
    except OSError as exc:
        raise RuntimeError(f"Could not start the structure-preparation worker: {exc}") from exc
    finally:
        options_path.unlink(missing_ok=True)
    if completed.returncode != 0:
        details = (completed.stderr.strip() or completed.stdout.strip() or "No diagnostic text returned.")
        raise RuntimeError(f"Structure worker failed: {details[-1800:]}")
    if operation == "preview-receptor":
        return json.loads(output_path.read_text(encoding="utf-8"))
    report_name = options.get("report_path")
    if not report_name:
        raise RuntimeError("Structure worker did not have a report output path.")
    return json.loads(Path(report_name).read_text(encoding="utf-8"))


def _single_model_pdb_text(data: bytes, input_format: str, model_number: int) -> str:
    text = data.decode("utf-8")
    if input_format == "pdb":
        lines = text.splitlines()
        model_blocks: list[list[str]] = []
        preamble: list[str] = []
        current: list[str] | None = None
        has_models = any(line.startswith("MODEL ") for line in lines)
        if not has_models:
            return text if text.endswith("\n") else text + "\n"
        for line in lines:
            if line.startswith("MODEL "):
                current = []
            elif line.startswith("ENDMDL"):
                if current is not None:
                    model_blocks.append(current)
                    current = None
            elif current is not None:
                current.append(line)
            elif not model_blocks and not line.startswith(("END",)):
                preamble.append(line)
        if not 1 <= model_number <= len(model_blocks):
            raise ValueError(f"model_number must be between 1 and {len(model_blocks)}.")
        selected = preamble + model_blocks[model_number - 1]
        selected = [line for line in selected if not line.startswith(("MODEL ", "ENDMDL", "END   "))]
        return "\n".join(selected + ["END"]) + "\n"

    try:
        import gemmi
    except ImportError as exc:
        raise RuntimeError("Gemmi is required to normalize mmCIF structures.") from exc
    with tempfile.TemporaryDirectory(prefix="biotoolskit-cif-") as temp_dir:
        source = Path(temp_dir) / "input.cif"
        source.write_bytes(data)
        try:
            structure = gemmi.read_structure(str(source))
        except Exception as exc:
            raise ValueError(f"Could not parse the mmCIF structure: {exc}") from exc
        if not 1 <= model_number <= len(structure):
            raise ValueError(f"model_number must be between 1 and {len(structure)}.")
        selected = gemmi.Structure()
        selected.name = structure.name
        selected.cell = structure.cell
        selected.spacegroup_hm = structure.spacegroup_hm
        selected.add_model(structure[model_number - 1].clone())
        selected.setup_entities()
        try:
            return selected.make_pdb_string()
        except AttributeError:
            target = Path(temp_dir) / "selected.pdb"
            selected.write_pdb(str(target))
            return target.read_text(encoding="utf-8")


def _residue_key(line: str) -> str:
    chain = line[21:22].strip() or "_"
    residue = line[17:20].strip()
    number = line[22:27].strip()
    return f"{chain}:{residue}:{number}"


def _record_residue_categories(lines: list[str]) -> dict[str, str]:
    grouped: dict[str, list[str]] = {}
    for line in lines:
        if line.startswith("HETATM"):
            grouped.setdefault(_residue_key(line), []).append(line)
    categories = {}
    for key, records in grouped.items():
        resname = records[0][17:20].strip().upper()
        element = records[0][76:78].strip().upper() if len(records[0]) >= 78 else ""
        if resname in _WATER_NAMES:
            categories[key] = "water"
        elif len(records) == 1 and element in _ION_ELEMENTS:
            categories[key] = "ion"
        else:
            categories[key] = "compound"
    return categories


def _filter_selected_pdb(
    pdb_text: str,
    *,
    chain_ids: list[str] | None,
    altloc_policy: str | None,
    keep_waters: bool,
    keep_ions: bool,
    keep_compounds: bool,
    remove_residues: list[str],
) -> tuple[str, dict[str, Any]]:
    lines = pdb_text.splitlines()
    atom_lines = [line for line in lines if line.startswith(("ATOM  ", "HETATM"))]
    if not atom_lines:
        raise ValueError("Selected receptor model contains no ATOM/HETATM records.")
    detected_chains = sorted({line[21:22].strip() or "_" for line in atom_lines})
    selected_chains = set(detected_chains if chain_ids is None else chain_ids)
    if not selected_chains or not selected_chains.issubset(set(detected_chains)):
        raise ValueError("chain_ids must select one or more chains present in the chosen model.")

    altloc_scores: dict[str, dict[str, float]] = {}
    for line in atom_lines:
        if line[16:17].strip():
            key = _residue_key(line)
            alt = line[16:17].strip()
            try:
                occupancy = float(line[54:60].strip() or "1.0")
            except ValueError:
                occupancy = 1.0
            altloc_scores.setdefault(key, {})[alt] = altloc_scores.setdefault(key, {}).get(alt, 0.0) + occupancy

    if altloc_scores and not altloc_policy:
        raise ValueError("Alternate locations are present. Choose an altloc policy before preparing the receptor.")
    if altloc_policy not in {None, "highest_occupancy"} and (
        not isinstance(altloc_policy, str) or len(altloc_policy) != 1
    ):
        raise ValueError("altloc_policy must be 'highest_occupancy' or one alternate-location identifier.")

    selected_altlocs = {}
    for key, scores in altloc_scores.items():
        if altloc_policy == "highest_occupancy":
            selected_altlocs[key] = sorted(scores.items(), key=lambda item: (-item[1], item[0]))[0][0]
        elif altloc_policy:
            if altloc_policy not in scores:
                raise ValueError(f"Alternate location {altloc_policy!r} is not present for residue {key}.")
            selected_altlocs[key] = altloc_policy

    removed_residues = set(remove_residues)
    categories = _record_residue_categories(atom_lines)
    selected_records = []
    removed_by_category = {"water": 0, "ion": 0, "compound": 0, "unselected_chain": 0, "altloc": 0, "explicit": 0}
    for line in lines:
        record = line[:6].strip()
        if record in {"ATOM", "HETATM"}:
            chain = line[21:22].strip() or "_"
            key = _residue_key(line)
            if chain not in selected_chains:
                removed_by_category["unselected_chain"] += 1
                continue
            category = categories.get(key)
            if category == "water" and not keep_waters:
                removed_by_category["water"] += 1
                continue
            if category == "ion" and not keep_ions:
                removed_by_category["ion"] += 1
                continue
            if category == "compound" and not keep_compounds:
                removed_by_category["compound"] += 1
                continue
            if key in removed_residues:
                removed_by_category["explicit"] += 1
                continue
            altloc = line[16:17].strip()
            if altloc:
                selected_alt = selected_altlocs.get(key)
                if selected_alt is None or altloc != selected_alt:
                    removed_by_category["altloc"] += 1
                    continue
            # Normalize the surviving coordinate to a blank alternate-location
            # identifier so downstream repair/parameterization sees one atom.
            line = line[:16] + " " + line[17:]
            selected_records.append(line)
        elif record == "SEQRES":
            chain = line[11:12].strip() or "_"
            if chain in selected_chains:
                selected_records.append(line)
        elif record in {"TER", "HEADER", "TITLE", "COMPND", "SOURCE", "REMARK", "CRYST1", "DBREF", "DBREF1", "DBREF2"}:
            if record != "TER" or ((line[21:22].strip() or "_") in selected_chains):
                selected_records.append(line)

    if not any(line.startswith("ATOM  ") for line in selected_records):
        raise ValueError("The selected receptor does not contain polymer ATOM records.")
    filtered = "\n".join(selected_records + ["END"]) + "\n"
    category_counts = {
        "waters": sum(value == "water" for value in categories.values()),
        "ions": sum(value == "ion" for value in categories.values()),
        "other_heterogens": sum(value == "compound" for value in categories.values()),
    }
    audit = {
        "detected_chain_ids": detected_chains,
        "selected_chain_ids": sorted(selected_chains),
        "alternate_location_policy": altloc_policy,
        "selected_alternate_locations": selected_altlocs,
        "available_heterogens": category_counts,
        "keep_waters": keep_waters,
        "keep_ions": keep_ions,
        "keep_other_heterogens": keep_compounds,
        "explicitly_removed_residue_ids": sorted(removed_residues),
        "removed_atom_records": removed_by_category,
        "retained_atom_records": sum(line.startswith(("ATOM  ", "HETATM")) for line in selected_records),
    }
    return filtered, audit


def _protein_only_pdb(pdb_text: str) -> tuple[str, list[str]]:
    lines = pdb_text.splitlines()
    heterogen_lines = []
    protein_lines = []
    for line in lines:
        if line.startswith("ATOM  "):
            protein_lines.append(line)
        elif line.startswith("HETATM"):
            residue_name = line[17:20].strip().upper()
            if residue_name in _PROTEIN_RESIDUES:
                protein_lines.append("ATOM  " + line[6:])
            else:
                heterogen_lines.append(line)
        elif line.startswith("SEQRES"):
            protein_lines.append(line)
    if not any(line.startswith("ATOM  ") for line in protein_lines):
        raise ValueError("No protein polymer atoms remain after receptor selection.")
    return "\n".join(protein_lines + ["END"]) + "\n", heterogen_lines


def inspect_receptor_repair_preview(
    data: bytes,
    *,
    filename: str,
    input_format: str,
    model_number: int | None = None,
    chain_ids: list[str] | None = None,
    altloc_policy: str | None = None,
) -> dict[str, Any]:
    inventory = inspect_protein_structure(
        data, filename=filename, input_format=input_format
    )
    tools = structure_tools_status()
    if not tools["receptor_repair_enabled"]:
        inventory["repair_preview"] = {
            "available": False,
            "reason": "Optional PDBFixer/OpenMM tools are not installed.",
            "setup_instructions": tools["setup_instructions"],
        }
        return inventory
    selected_model = model_number or 1
    if not 1 <= selected_model <= inventory["model_count"]:
        raise ValueError(f"model_number must be between 1 and {inventory['model_count']}.")
    with tempfile.TemporaryDirectory(prefix="biotoolskit-preview-") as temp_dir:
        root = Path(temp_dir)
        selected_text = _single_model_pdb_text(data, input_format, selected_model)
        filtered, audit = _filter_selected_pdb(
            selected_text, chain_ids=chain_ids,
            altloc_policy=altloc_policy,
            keep_waters=True, keep_ions=True, keep_compounds=True,
            remove_residues=[],
        )
        protein_text, _ = _protein_only_pdb(filtered)
        protein_path = root / "protein.pdb"
        preview_path = root / "preview.json"
        protein_path.write_text(protein_text, encoding="utf-8")
        preview = _run_worker(
            "preview-receptor", protein_path, preview_path, {}
        )
        inventory["repair_preview"] = {
            **preview,
            "model_number": selected_model,
            "component_inventory": audit["available_heterogens"],
            "note": (
                "Preview uses the selected model, selected chain set and the explicitly selected alternate-location policy. "
                "No input coordinates were modified."
            ),
        }
    return inventory


def enumerate_ligand_states(
    *,
    data: bytes | None,
    smiles: str | None,
    input_format: str,
    ph_low: float,
    ph_high: float,
    max_candidates: int = 12,
) -> dict[str, Any]:
    with tempfile.TemporaryDirectory(prefix="biotoolskit-ligand-states-") as temp_dir:
        root = Path(temp_dir)
        input_path = root / ("input.sdf" if input_format == "sdf" else "input.smi")
        if input_format == "sdf":
            if not isinstance(data, bytes) or not data:
                raise ValueError("A non-empty SDF is required for state enumeration.")
            input_path.write_bytes(data)
        elif input_format == "smiles":
            if not isinstance(smiles, str) or not smiles.strip():
                raise ValueError("A non-empty SMILES string is required for state enumeration.")
            input_path.write_text(smiles.strip(), encoding="utf-8")
        else:
            raise ValueError("Ligand state enumeration supports SDF or SMILES.")
        output_dir = root / "candidates"
        report_path = root / "enumeration.json"
        _run_worker(
            "enumerate-ligand", input_path, output_dir,
            {
                "input_format": input_format,
                "ph_low": ph_low,
                "ph_high": ph_high,
                "max_candidates": max_candidates,
                "report_path": str(report_path),
            },
        )
        report = json.loads(report_path.read_text(encoding="utf-8"))
        for candidate in report["candidates"]:
            candidate_path = output_dir / candidate.pop("filename")
            candidate["sdf_base64"] = base64.b64encode(candidate_path.read_bytes()).decode("ascii")
        return report


def _renumber_pdb_records(lines: list[str]) -> list[str]:
    """Assign unique PDB serials after repaired protein and heterogen records are merged."""
    serial = 1
    renumbered: list[str] = []
    for line in lines:
        if line.startswith(("ATOM  ", "HETATM", "TER   ")):
            if serial > 99999:
                raise ValueError("The cleaned receptor exceeds the PDB 99,999-atom serial limit; use mmCIF output.")
            renumbered.append(line[:6] + f"{serial:5d}" + line[11:])
            serial += 1
        else:
            renumbered.append(line)
    return renumbered

def prepare_guided_receptor(
    data: bytes,
    *,
    filename: str,
    input_format: str,
    output_directory: str | Path,
    options: dict[str, Any],
    meeko_parser: str = "auto",
) -> Any:
    """Apply reviewed cleanup/repair, then run Meeko and create a QC report."""
    from .preparation import PreparationExecutionError, prepare_receptor

    output_dir = Path(output_directory).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    inventory = inspect_protein_structure(data, filename=filename, input_format=input_format)
    if inventory["model_count"] > 1 and options.get("model_number") is None:
        raise ValueError("The receptor has multiple models. Select one model before preparation.")
    model_number = int(options.get("model_number") or 1)
    if not 1 <= model_number <= inventory["model_count"]:
        raise ValueError(f"model_number must be between 1 and {inventory['model_count']}.")

    altloc_policy = options.get("altloc_policy")
    chains = options.get("chain_ids")
    if chains is not None and (
        not isinstance(chains, list) or not all(isinstance(item, str) for item in chains)
    ):
        raise ValueError("chain_ids must be a list of chain identifiers.")
    remove_residues = options.get("remove_residues", [])
    if not isinstance(remove_residues, list) or not all(isinstance(item, str) for item in remove_residues):
        raise ValueError("remove_residues must be a list of residue identifiers.")
    keep_waters = options.get("keep_waters", True)
    keep_ions = options.get("keep_ions", True)
    keep_compounds = options.get("keep_other_heterogens", True)
    for name, value in (
        ("keep_waters", keep_waters), ("keep_ions", keep_ions),
        ("keep_other_heterogens", keep_compounds),
    ):
        if not isinstance(value, bool):
            raise ValueError(f"{name} must be true or false.")
    for name in ("add_missing_heavy_atoms", "repair_missing_residues", "replace_nonstandard_residues", "add_hydrogens"):
        if name in options and not isinstance(options[name], bool):
            raise ValueError(f"{name} must be true or false.")
    ph = float(options.get("pH", 7.4))
    if not 0.0 <= ph <= 14.0:
        raise ValueError("pH must be between 0 and 14.")
    template_overrides = options.get("template_overrides", "")
    if not isinstance(template_overrides, str) or len(template_overrides) > 4096:
        raise ValueError("template_overrides must be a string no longer than 4096 characters.")
    if options.get("add_hydrogens", True) is not True:
        raise ValueError("Guided receptor preparation always adds hydrogens at the selected pH.")

    selected_text = _single_model_pdb_text(data, input_format, model_number)
    filtered, cleanup_audit = _filter_selected_pdb(
        selected_text,
        chain_ids=chains,
        altloc_policy=altloc_policy,
        keep_waters=keep_waters,
        keep_ions=keep_ions,
        keep_compounds=keep_compounds,
        remove_residues=remove_residues,
    )
    selected_path = output_dir / "selected_receptor.pdb"
    selected_path.write_text(filtered, encoding="utf-8")
    protein_text, heterogen_lines = _protein_only_pdb(filtered)
    protein_path = output_dir / "protein_for_repair.pdb"
    protein_path.write_text(protein_text, encoding="utf-8")

    repair_report_path = output_dir / "receptor_repair.json"
    repaired_protein_path = output_dir / "repaired_protein.pdb"
    repair_report = _run_worker(
        "repair-receptor",
        protein_path,
        repaired_protein_path,
        {
            "repair_missing_residues": bool(options.get("repair_missing_residues", False)),
            "add_missing_heavy_atoms": bool(options.get("add_missing_heavy_atoms", True)),
            "replace_nonstandard_residues": bool(options.get("replace_nonstandard_residues", False)),
            "add_hydrogens": True,
            "pH": ph,
            "report_path": str(repair_report_path),
        },
    )

    repaired_lines = [
        line for line in repaired_protein_path.read_text(encoding="utf-8").splitlines()
        if not line.startswith(("END", "CONECT", "MASTER"))
    ]
    merged = _renumber_pdb_records(repaired_lines + heterogen_lines) + ["END"]
    cleaned_path = output_dir / "cleaned_receptor.pdb"
    cleaned_path.write_text("\n".join(merged) + "\n", encoding="utf-8")

    cleaning_report = {
        "schema_version": 1,
        "status": "cleaned_and_repaired",
        "input_file": Path(filename).name,
        "input_format": input_format,
        "model_count_in_input": inventory["model_count"],
        "selected_model_number": model_number,
        "cleanup": cleanup_audit,
        "repair": repair_report,
        "template_overrides": template_overrides,
        "meeko_parser": meeko_parser,
        "important_notes": [
            "The original uploaded file was not modified.",
            "Retained water, ion, cofactor and other non-polymer records were restored without coordinate modification after protein repair.",
            "Retained heterogens may not all be parameterizable as receptor residues by Meeko; inspect its metadata and the final QC report.",
            "PDBFixer repair of missing loops creates modeled coordinates, not experimental observations.",
            "Hydrogen placement at the selected pH uses standard residue rules and is not constant-pH molecular dynamics.",
        ],
    }
    cleaning_report_path = output_dir / "receptor_cleaning_report.json"
    cleaning_report_path.write_text(json.dumps(cleaning_report, indent=2), encoding="utf-8")

    result = prepare_receptor(
        cleaned_path,
        output_dir / "prepared_receptor.pdbqt",
        parser=meeko_parser,
        template_overrides=template_overrides or None,
    )
    return result
