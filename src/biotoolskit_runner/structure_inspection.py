"""Non-destructive local inspection of protein and ligand inputs.

Inspection is deliberately separate from preparation: it inventories the
submitted structure and reports issues without changing atom records,
protonation states, chains, waters, ions, cofactors, or coordinates.
"""
from __future__ import annotations

import tempfile
import base64
import binascii
from collections import Counter
from pathlib import Path
from typing import Any

MAX_INSPECTION_BYTES = 12 * 1024 * 1024
SUPPORTED_RECEPTOR_FORMATS = {"pdb", "cif", "mmcif"}
SUPPORTED_LIGAND_FORMATS = {"sdf", "mol2", "pdb", "smiles"}

_WATER_NAMES = {"HOH", "WAT", "H2O", "DOD"}
_ION_ELEMENTS = {
    "LI", "NA", "K", "RB", "CS", "MG", "CA", "SR", "BA",
    "MN", "FE", "CO", "NI", "CU", "ZN", "CD", "HG",
    "F", "CL", "BR", "I",
}


def _decode_structure_text(data: bytes, label: str) -> str:
    if not isinstance(data, bytes) or not data:
        raise ValueError(f"{label} file is empty.")
    if len(data) > MAX_INSPECTION_BYTES:
        raise ValueError(
            f"{label} file exceeds the {MAX_INSPECTION_BYTES // (1024 * 1024)} MiB inspection limit."
        )
    try:
        return data.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise ValueError(f"{label} file must be UTF-8/ASCII text.") from exc


def _atom_is_hydrogen(atom: Any) -> bool:
    element = getattr(getattr(atom, "element", None), "name", "")
    return str(element).upper() in {"H", "D"} or bool(atom.is_hydrogen())


def inspect_protein_structure(
    data: bytes,
    *,
    filename: str,
    input_format: str,
) -> dict[str, Any]:
    """Inventory a PDB/mmCIF structure without modifying it."""
    normalized_format = input_format.lower().lstrip(".") if isinstance(input_format, str) else ""
    if normalized_format not in SUPPORTED_RECEPTOR_FORMATS:
        raise ValueError("Protein inspection supports PDB and mmCIF files.")
    text = _decode_structure_text(data, "Protein structure")
    suffix = ".pdb" if normalized_format == "pdb" else ".cif"

    try:
        import gemmi
    except ImportError as exc:
        raise RuntimeError(
            "Gemmi is required for local protein-structure inspection. "
            "Install the BioToolsKit Dock chemistry dependencies."
        ) from exc

    with tempfile.TemporaryDirectory(prefix="biotoolskit-inspect-") as temp_dir:
        structure_path = Path(temp_dir) / ("input" + suffix)
        structure_path.write_text(text, encoding="utf-8")
        try:
            structure = gemmi.read_structure(str(structure_path))
            # PDB files may not carry explicit entity annotations. Gemmi's
            # documented setup step assigns polymer/non-polymer entity types.
            structure.setup_entities()
            structure.assign_label_seq_id()
        except Exception as exc:
            raise ValueError(f"Could not parse the {normalized_format.upper()} structure: {exc}") from exc

    models = list(structure)
    if not models:
        raise ValueError("The structure contains no coordinate models.")

    entity_by_subchain: dict[str, Any] = {}
    for entity in getattr(structure, "entities", []):
        if getattr(entity, "entity_type", None) == gemmi.EntityType.Polymer:
            for subchain in getattr(entity, "subchains", []):
                entity_by_subchain[str(subchain)] = entity

    model_reports: list[dict[str, Any]] = []
    total_atoms = 0
    total_heavy_atoms = 0
    total_hydrogens = 0
    total_polymer_residues = 0
    total_waters = 0
    total_ions = 0
    total_compounds = 0
    total_altloc_atoms = 0
    total_partial_occupancy_atoms = 0
    missing_residue_records: list[dict[str, Any]] = []
    modified_polymer_residues: list[dict[str, Any]] = []
    nonpolymer_compounds: list[dict[str, Any]] = []
    ion_records: list[dict[str, Any]] = []

    for model_index, model in enumerate(models, start=1):
        chain_reports: list[dict[str, Any]] = []
        model_atoms = 0
        model_heavy = 0
        model_hydrogens = 0
        model_polymer = 0
        model_waters = 0
        model_ions = 0
        model_compounds = 0
        model_altloc = 0
        model_partial = 0

        for chain in model:
            residues = list(chain)
            chain_polymer = 0
            chain_waters = 0
            chain_ions = 0
            chain_compounds = 0
            chain_atoms = 0
            chain_heavy = 0
            chain_hydrogens = 0
            chain_altloc = 0
            residue_names: Counter[str] = Counter()
            subchain_ids: set[str] = set()

            for residue in residues:
                residue_name = str(residue.name).strip().upper()
                atoms = list(residue)
                atom_count = len(atoms)
                heavy_count = sum(not _atom_is_hydrogen(atom) for atom in atoms)
                hydrogen_count = atom_count - heavy_count
                altloc_atoms = [
                    atom for atom in atoms
                    if bool(atom.has_altloc()) and str(atom.altloc).strip() not in {"", "\x00"}
                ]
                partial_atoms = [
                    atom for atom in atoms
                    if float(getattr(atom, "occ", 1.0)) < 0.999
                ]
                entity_type = getattr(residue, "entity_type", None)
                is_water = bool(residue.is_water()) or residue_name in _WATER_NAMES
                is_polymer = entity_type == gemmi.EntityType.Polymer
                atom_elements = [
                    str(getattr(getattr(atom, "element", None), "name", "")).upper()
                    for atom in atoms
                ]
                is_ion = (
                    not is_water
                    and not is_polymer
                    and atom_count == 1
                    and bool(atom_elements)
                    and atom_elements[0] in _ION_ELEMENTS
                )

                chain_atoms += atom_count
                chain_heavy += heavy_count
                chain_hydrogens += hydrogen_count
                chain_altloc += len(altloc_atoms)
                residue_names[residue_name] += 1
                subchain = str(getattr(residue, "subchain", "") or "")
                if subchain:
                    subchain_ids.add(subchain)

                residue_id = str(getattr(residue, "seqid", ""))
                if is_water:
                    chain_waters += 1
                    model_waters += 1
                    total_waters += 1
                elif is_polymer:
                    chain_polymer += 1
                    model_polymer += 1
                    total_polymer_residues += 1
                    if str(getattr(residue, "het_flag", "A")) == "H":
                        modified_polymer_residues.append({
                            "model": model_index,
                            "chain": str(chain.name),
                            "residue_id": residue_id,
                            "residue_name": residue_name,
                        })
                elif is_ion:
                    chain_ions += 1
                    model_ions += 1
                    total_ions += 1
                    ion_records.append({
                        "model": model_index,
                        "chain": str(chain.name),
                        "residue_id": residue_id,
                        "residue_name": residue_name,
                        "element": atom_elements[0],
                    })
                else:
                    chain_compounds += 1
                    model_compounds += 1
                    total_compounds += 1
                    nonpolymer_compounds.append({
                        "model": model_index,
                        "chain": str(chain.name),
                        "residue_id": residue_id,
                        "residue_name": residue_name,
                        "atom_count": atom_count,
                    })

                model_atoms += atom_count
                model_heavy += heavy_count
                model_hydrogens += hydrogen_count
                model_altloc += len(altloc_atoms)
                model_partial += len(partial_atoms)

            # Estimate sequence gaps only when a reference sequence is present
            # in the file; do not infer missing residues from residue numbering.
            for subchain in sorted(subchain_ids):
                entity = entity_by_subchain.get(subchain)
                full_sequence = list(getattr(entity, "full_sequence", []) or []) if entity else []
                if not full_sequence:
                    continue
                observed = {
                    int(residue.label_seq)
                    for residue in residues
                    if str(getattr(residue, "subchain", "") or "") == subchain
                    and getattr(residue, "label_seq", None) not in (None, 0)
                    and getattr(residue, "entity_type", None) == gemmi.EntityType.Polymer
                }
                missing = [position for position in range(1, len(full_sequence) + 1) if position not in observed]
                if missing:
                    missing_residue_records.append({
                        "model": model_index,
                        "chain": str(chain.name),
                        "subchain": subchain,
                        "reference_sequence_length": len(full_sequence),
                        "missing_sequence_positions": missing,
                        "missing_residue_names": [full_sequence[position - 1] for position in missing],
                    })

            chain_reports.append({
                "chain_id": str(chain.name),
                "residue_count": len(residues),
                "polymer_residue_count": chain_polymer,
                "water_residue_count": chain_waters,
                "ion_residue_count": chain_ions,
                "nonpolymer_compound_count": chain_compounds,
                "atom_count": chain_atoms,
                "heavy_atom_count": chain_heavy,
                "hydrogen_atom_count": chain_hydrogens,
                "alternate_location_atom_count": chain_altloc,
                "residue_names": dict(sorted(residue_names.items())),
            })

        model_reports.append({
            "model_number": model_index,
            "chain_count": len(chain_reports),
            "chains": chain_reports,
            "atom_count": model_atoms,
            "heavy_atom_count": model_heavy,
            "hydrogen_atom_count": model_hydrogens,
            "polymer_residue_count": model_polymer,
            "water_residue_count": model_waters,
            "ion_residue_count": model_ions,
            "nonpolymer_compound_count": model_compounds,
            "alternate_location_atom_count": model_altloc,
            "partial_occupancy_atom_count": model_partial,
        })
        total_atoms += model_atoms
        total_heavy_atoms += model_heavy
        total_hydrogens += model_hydrogens
        total_altloc_atoms += model_altloc
        total_partial_occupancy_atoms += model_partial

    if total_atoms == 0:
        raise ValueError("The structure contains no atom records.")

    warnings: list[str] = []
    if len(models) > 1:
        warnings.append(
            "Multiple coordinate models are present. Select the model to prepare before docking."
        )
    if total_altloc_atoms:
        warnings.append(
            "Alternate atom locations are present. Review the alternate conformations before preparation."
        )
    if total_waters:
        warnings.append(
            "Water molecules are present. Decide explicitly whether to retain or remove each relevant water set."
        )
    if total_ions:
        warnings.append(
            "Single-atom ions are present. Review metal/ion retention and parameterization before docking."
        )
    if total_compounds:
        warnings.append(
            "Non-polymer compounds are present. Review bound ligands and cofactors; none were removed."
        )
    if missing_residue_records:
        warnings.append(
            "Reference sequence positions are absent from the observed polymer coordinates. Review the reported gaps before repair."
        )
    if modified_polymer_residues:
        warnings.append(
            "Modified polymer residues are present. Confirm that the selected preparation templates support them."
        )

    return {
        "schema_version": 1,
        "status": "inspected",
        "structure_type": "receptor",
        "input_format": normalized_format,
        "filename": Path(filename).name if isinstance(filename, str) else "input",
        "model_count": len(models),
        "models": model_reports,
        "summary": {
            "atom_count": total_atoms,
            "heavy_atom_count": total_heavy_atoms,
            "hydrogen_atom_count": total_hydrogens,
            "polymer_residue_count": total_polymer_residues,
            "water_residue_count": total_waters,
            "ion_residue_count": total_ions,
            "nonpolymer_compound_count": total_compounds,
            "alternate_location_atom_count": total_altloc_atoms,
            "partial_occupancy_atom_count": total_partial_occupancy_atoms,
            "possible_missing_residue_count": sum(
                len(item["missing_sequence_positions"]) for item in missing_residue_records
            ),
        },
        "chains": [chain for model in model_reports for chain in model["chains"]],
        "missing_residues": missing_residue_records,
        "modified_polymer_residues": modified_polymer_residues,
        "ions": ion_records,
        "nonpolymer_compounds": nonpolymer_compounds,
        "assessment": {
            "missing_heavy_atoms": "not_assessed_in_inventory_stage",
            "missing_loops": "not_assessed_in_inventory_stage",
            "protonation_states": "not_assessed_in_inventory_stage",
            "partial_charges": "not_assessed_before_Meeko_parameterization",
            "structure_modified": False,
        },
        "warnings": warnings,
        "notes": [
            "This inspection did not alter the input structure.",
            "Possible missing residues are reported only when the input contains a reference polymer sequence.",
            "Missing heavy atoms and loop geometry require the guided repair assessment stage.",
            "Non-polymer compounds, waters and ions were inventoried and retained.",
        ],
    }


def inspect_ligand_structure(
    *,
    input_format: str,
    filename: str = "ligand",
    data: bytes | None = None,
    smiles: str | None = None,
) -> dict[str, Any]:
    """Inspect one ligand from SDF, MOL2, PDB or SMILES without modifying it."""
    normalized_format = input_format.lower().lstrip(".") if isinstance(input_format, str) else ""
    if normalized_format not in SUPPORTED_LIGAND_FORMATS:
        raise ValueError("Ligand inspection supports SDF, MOL2, isolated PDB and SMILES.")
    try:
        from rdkit import Chem
        from rdkit.Chem import rdMolDescriptors
    except ImportError as exc:
        raise RuntimeError(
            "RDKit is required for local ligand inspection. Install the BioToolsKit Dock chemistry dependencies."
        ) from exc

    if normalized_format == "sdf":
        text = _decode_structure_text(data or b"", "Ligand SDF")
        records = [record.rstrip("\r\n") for record in text.split("$$$$") if record.strip()]
        if len(records) != 1:
            raise ValueError(
                "SDF inspection requires exactly one valid molecule; "
                f"found {len(records)} record(s)."
            )
        molecule = Chem.MolFromMolBlock(records[0], removeHs=False, sanitize=True)
        if molecule is None:
            raise ValueError(
                "SDF inspection contains one record, but RDKit could not parse or sanitize the molecule."
            )
    elif normalized_format == "mol2":
        text = _decode_structure_text(data or b"", "Ligand MOL2")
        if text.count("@<TRIPOS>MOLECULE") != 1:
            raise ValueError("MOL2 inspection requires exactly one @<TRIPOS>MOLECULE record.")
        molecule = Chem.MolFromMol2Block(
            text, sanitize=True, removeHs=False, cleanupSubstructures=True
        )
        if molecule is None:
            raise ValueError("RDKit could not parse or sanitize the MOL2 molecule.")
    elif normalized_format == "pdb":
        text = _decode_structure_text(data or b"", "Ligand PDB")
        if sum(line.startswith("MODEL ") for line in text.splitlines()) > 1:
            raise ValueError("Ligand PDB inspection requires exactly one coordinate model.")
        if not any(line.startswith(("ATOM  ", "HETATM")) for line in text.splitlines()):
            raise ValueError("Ligand PDB contains no ATOM/HETATM coordinate records.")
        molecule = Chem.MolFromPDBBlock(
            text, sanitize=True, removeHs=False, proximityBonding=True
        )
        if molecule is None:
            raise ValueError("RDKit could not parse or sanitize the ligand PDB.")
        residues = {
            (
                atom.GetPDBResidueInfo().GetChainId(),
                atom.GetPDBResidueInfo().GetResidueNumber(),
                atom.GetPDBResidueInfo().GetInsertionCode(),
                atom.GetPDBResidueInfo().GetResidueName().strip(),
            )
            for atom in molecule.GetAtoms()
            if atom.GetAtomicNum() > 1 and atom.GetPDBResidueInfo() is not None
        }
        if len(residues) != 1:
            raise ValueError(
                "Ligand PDB must contain exactly one non-hydrogen residue. "
                "Upload an isolated ligand, not a protein or protein–ligand complex."
            )
    else:
        if not isinstance(smiles, str) or not smiles.strip() or len(smiles) > 8192:
            raise ValueError("SMILES must be a non-empty string of at most 8192 characters.")
        molecule = Chem.MolFromSmiles(smiles)
        if molecule is None:
            raise ValueError("RDKit could not parse the supplied SMILES string.")

    fragments = Chem.GetMolFrags(molecule, asMols=False, sanitizeFrags=False)
    stereocentres = Chem.FindMolChiralCenters(
        molecule, includeUnassigned=True, includeCIP=True
    )
    unspecified_stereocentres = [
        int(index) for index, label in stereocentres if label == "?"
    ]
    heavy_atom_count = sum(atom.GetAtomicNum() > 1 for atom in molecule.GetAtoms())
    hydrogen_atom_count = sum(atom.GetAtomicNum() == 1 for atom in molecule.GetAtoms())
    formal_charge = sum(atom.GetFormalCharge() for atom in molecule.GetAtoms())
    conformer = molecule.GetConformer() if molecule.GetNumConformers() else None
    has_3d_coordinates = bool(conformer is not None and conformer.Is3D())

    warnings: list[str] = []
    if len(fragments) > 1:
        warnings.append(
            "The input contains multiple disconnected fragments. Review salts/counterions and select the intended docking component."
        )
    if unspecified_stereocentres:
        warnings.append(
            "Unspecified stereocentres are present. Confirm the intended ligand stereochemistry before docking."
        )
    warnings.append(
        "The input protonation and tautomer state was preserved; pH-dependent state enumeration has not been run."
    )
    if not has_3d_coordinates:
        warnings.append(
            "No 3D conformer is present. The ligand preparation stage must generate 3D coordinates."
        )
    if normalized_format == "pdb":
        warnings.append(
            "PDB files may not encode full bond orders. RDKit uses CONECT records and/or coordinate-based proximity bonding; verify connectivity, aromaticity and stereochemistry. Prefer SDF or MOL2 when available."
        )
    elif normalized_format == "mol2":
        warnings.append(
            "Review MOL2 atom types, bond orders and formal charges in the normalized SDF before docking."
        )

    return {
        "schema_version": 1,
        "status": "inspected",
        "structure_type": "ligand",
        "input_format": normalized_format,
        "filename": Path(filename).name if isinstance(filename, str) else "ligand",
        "molecule_count": 1,
        "atom_count": int(molecule.GetNumAtoms()),
        "heavy_atom_count": int(heavy_atom_count),
        "hydrogen_atom_count": int(hydrogen_atom_count),
        "bond_count": int(molecule.GetNumBonds()),
        "formal_charge": int(formal_charge),
        "fragment_count": len(fragments),
        "molecular_formula": rdMolDescriptors.CalcMolFormula(molecule),
        "canonical_smiles": Chem.MolToSmiles(molecule, isomericSmiles=True),
        "has_3d_coordinates": has_3d_coordinates,
        "stereocentre_count": len(stereocentres),
        "unspecified_stereocentre_atom_indices": unspecified_stereocentres,
        "assessment": {
            "valence_and_sanitization": "passed",
            "protonation_state": "input_state_preserved",
            "tautomer_enumeration": "not_run_in_inventory_stage",
            "partial_charges": "not_assessed_before_Meeko_parameterization",
            "structure_modified": False,
        },
        "warnings": warnings,
        "notes": [
            "This inspection did not add atoms, change stereochemistry, enumerate protomers/tautomers, or alter coordinates.",
            "File input must represent exactly one ligand; PDB files must contain one isolated residue.",
        ],
    }


def _decode_base64_field(def _decode_base64_field(encoded: Any, label: str) -> bytes:
    if not isinstance(encoded, str):
        raise ValueError(f"{label} must be a base64 string.")
    maximum_encoded = ((MAX_INSPECTION_BYTES + 2) // 3) * 4
    if len(encoded) > maximum_encoded:
        raise ValueError(
            f"{label} exceeds the {MAX_INSPECTION_BYTES // (1024 * 1024)} MiB inspection limit."
        )
    try:
        data = base64.b64decode(encoded, validate=True)
    except (binascii.Error, ValueError) as exc:
        raise ValueError(f"{label} is not valid base64.") from exc
    if len(data) > MAX_INSPECTION_BYTES:
        raise ValueError(
            f"{label} exceeds the {MAX_INSPECTION_BYTES // (1024 * 1024)} MiB inspection limit."
        )
    return data


def inspect_structure_request(payload: dict[str, Any]) -> dict[str, Any]:
    """Inspect uploaded structures and optionally provide repair/state proposals."""
    if not isinstance(payload, dict):
        raise ValueError("Inspection request must be a JSON object.")
    structure_type = payload.get("structure_type")
    input_format = payload.get("input_format")
    filename = payload.get("filename", "input")
    if not isinstance(filename, str) or not filename.strip() or len(filename) > 255:
        raise ValueError("filename must contain 1 to 255 characters.")

    if structure_type == "receptor":
        allowed = {
            "structure_type", "input_format", "filename", "file_base64",
            "include_repair_preview", "model_number", "chain_ids", "altloc_policy",
        }
        if set(payload) - allowed or not {"structure_type", "input_format", "file_base64"}.issubset(payload):
            raise ValueError("Protein inspection accepts structure_type, input_format, filename, file_base64, and optional repair-preview/model settings.")
        if input_format not in SUPPORTED_RECEPTOR_FORMATS:
            raise ValueError("Protein inspection supports PDB and mmCIF.")
        include_preview = payload.get("include_repair_preview", False)
        if not isinstance(include_preview, bool):
            raise ValueError("include_repair_preview must be true or false.")
        model_number = payload.get("model_number")
        if model_number is not None and (
            isinstance(model_number, bool) or not isinstance(model_number, int) or not 1 <= model_number <= 10000
        ):
            raise ValueError("model_number must be an integer between 1 and 10000.")
        chain_ids = payload.get("chain_ids")
        if chain_ids is not None and (
            not isinstance(chain_ids, list) or not chain_ids
            or not all(isinstance(chain, str) and len(chain) <= 4 for chain in chain_ids)
            or len(set(chain_ids)) != len(chain_ids)
        ):
            raise ValueError("chain_ids must be a non-empty list of unique chain identifiers.")
        altloc_policy = payload.get("altloc_policy")
        if altloc_policy is not None and (
            not isinstance(altloc_policy, str)
            or (altloc_policy != "highest_occupancy" and len(altloc_policy) != 1)
        ):
            raise ValueError("altloc_policy must be highest_occupancy or one alternate-location identifier.")
        data = _decode_base64_field(payload["file_base64"], "file_base64")
        if include_preview:
            from .guided_preparation import inspect_receptor_repair_preview
            return inspect_receptor_repair_preview(
                data, filename=filename, input_format=input_format,
                model_number=model_number, chain_ids=chain_ids,
                altloc_policy=altloc_policy,
            )
        return inspect_protein_structure(data, filename=filename, input_format=input_format)

    if structure_type == "ligand":
        enumeration_keys = {"enumerate_states", "ph_low", "ph_high", "max_candidates"}
        enumerate_states = payload.get("enumerate_states", False)
        if not isinstance(enumerate_states, bool):
            raise ValueError("enumerate_states must be true or false.")
        if input_format in {"sdf", "mol2", "pdb"}:
            allowed = {"structure_type", "input_format", "filename", "file_base64"} | enumeration_keys
            if set(payload) - allowed or not {"structure_type", "input_format", "file_base64"}.issubset(payload):
                raise ValueError("File-based ligand inspection accepts structure_type, input_format, filename, file_base64, and optional state-enumeration settings.")
            data = _decode_base64_field(payload["file_base64"], "file_base64")
            result = inspect_ligand_structure(
                input_format=input_format, filename=filename, data=data
            )
            state_data = data if input_format == "sdf" else None
            state_smiles = None if input_format == "sdf" else result["canonical_smiles"]
            state_input_format = "sdf" if input_format == "sdf" else "smiles"
        elif input_format == "smiles":
            allowed = {"structure_type", "input_format", "filename", "smiles"} | enumeration_keys
            if set(payload) - allowed or not {"structure_type", "input_format", "smiles"}.issubset(payload):
                raise ValueError("SMILES inspection accepts structure_type, input_format, filename, smiles, and optional state-enumeration settings.")
            result = inspect_ligand_structure(
                input_format="smiles", filename=filename, smiles=payload["smiles"]
            )
            state_data = None
            state_smiles = payload["smiles"]
            state_input_format = "smiles"
        else:
            raise ValueError("Ligand inspection supports SDF, MOL2, isolated PDB and SMILES.")

        if enumerate_states:        if enumerate_states:
            ph_low = payload.get("ph_low", 7.4)
            ph_high = payload.get("ph_high", ph_low)
            if (
                isinstance(ph_low, bool) or not isinstance(ph_low, (int, float))
                or isinstance(ph_high, bool) or not isinstance(ph_high, (int, float))
                or not 0 <= float(ph_low) <= float(ph_high) <= 14
            ):
                raise ValueError("pH range must satisfy 0 <= ph_low <= ph_high <= 14.")
            max_candidates = payload.get("max_candidates", 12)
            if isinstance(max_candidates, bool) or not isinstance(max_candidates, int) or not 1 <= max_candidates <= 24:
                raise ValueError("max_candidates must be an integer between 1 and 24.")
            from .guided_preparation import enumerate_ligand_states
            states = enumerate_ligand_states(
                data=state_data,
                smiles=state_smiles,
                input_format=state_input_format,
                ph_low=float(ph_low),
                ph_high=float(ph_high),
                max_candidates=max_candidates,
            )
            result["chemical_state_candidates"] = states
            result["assessment"]["tautomer_enumeration"] = "candidate_states_generated_user_selection_required"
            result["warnings"] = [
                warning for warning in result["warnings"]
                if "pH-dependent state enumeration has not been run" not in warning
            ]
            result["warnings"].append(
                "Alternative protomer/tautomer candidates were generated; none was selected automatically."
            )
        return result

    raise ValueError("structure_type must be 'receptor' or 'ligand'.")
