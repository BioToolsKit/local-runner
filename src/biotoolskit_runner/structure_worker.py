"""Optional PDBFixer/MolScrub worker used by the local Dock runner.

This module is intentionally invoked as a subprocess.  It keeps OpenMM and
MolScrub imports out of the main runner process and accepts only paths created
inside a BioToolsKit preparation job directory.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any


def _residue_key(residue: Any) -> str:
    return f"{residue.chain.id}:{residue.name}:{residue.id}"


def _preview_receptor(input_path: Path) -> dict[str, Any]:
    """Inventory PDBFixer repair proposals without changing coordinates."""
    from pdbfixer import PDBFixer

    fixer = PDBFixer(filename=str(input_path))
    fixer.findMissingResidues()
    chains = list(fixer.topology.chains())
    missing_residues = [
        {
            "chain_id": str(chains[chain_index].id) if chain_index < len(chains) else str(chain_index),
            "insertion_index": int(residue_index),
            "residue_names": [str(name) for name in names],
        }
        for (chain_index, residue_index), names in sorted(fixer.missingResidues.items())
    ]
    fixer.findNonstandardResidues()
    nonstandard = [
        {"residue": _residue_key(residue), "suggested_replacement": str(replacement)}
        for residue, replacement in fixer.nonstandardResidues
    ]
    fixer.findMissingAtoms()
    missing_atoms = [
        {"residue": _residue_key(residue), "atom_names": sorted(str(atom) for atom in atoms)}
        for residue, atoms in fixer.missingAtoms.items()
    ]
    missing_terminals = [
        {"residue": _residue_key(residue), "atom_names": sorted(str(atom) for atom in atoms)}
        for residue, atoms in fixer.missingTerminals.items()
    ]
    return {
        "available": True,
        "missing_residues": missing_residues,
        "missing_heavy_atoms": missing_atoms,
        "missing_terminal_atoms": missing_terminals,
        "nonstandard_residues": nonstandard,
        "missing_residue_assessment": "available_from_PDBFixer_sequence_metadata",
        "notes": [
            "This is a proposal only. No coordinates were modified.",
            "Loop/residue additions are modeled coordinates and are not experimental observations.",
            "Missing residues can only be proposed when usable sequence metadata is present.",
        ],
    }


def _repair_receptor(input_path: Path, output_path: Path, options: dict[str, Any]) -> dict[str, Any]:
    """Apply only the user-selected repairs, add hydrogens and relax them."""
    from pdbfixer import PDBFixer
    from openmm.app import PDBFile

    fixer = PDBFixer(filename=str(input_path))
    fixer.findMissingResidues()
    proposed_missing_residues = [
        {
            "chain_index": int(chain_index),
            "insertion_index": int(residue_index),
            "residue_names": [str(name) for name in names],
        }
        for (chain_index, residue_index), names in sorted(fixer.missingResidues.items())
    ]
    if not options.get("repair_missing_residues", False):
        fixer.missingResidues = {}

    fixer.findNonstandardResidues()
    proposed_nonstandard = [
        {"residue": _residue_key(residue), "suggested_replacement": str(replacement)}
        for residue, replacement in fixer.nonstandardResidues
    ]
    if options.get("replace_nonstandard_residues", False):
        fixer.replaceNonstandardResidues()

    fixer.findMissingAtoms()
    proposed_missing_atoms = [
        {"residue": _residue_key(residue), "atom_names": sorted(str(atom) for atom in atoms)}
        for residue, atoms in fixer.missingAtoms.items()
    ]
    proposed_terminal_atoms = [
        {"residue": _residue_key(residue), "atom_names": sorted(str(atom) for atom in atoms)}
        for residue, atoms in fixer.missingTerminals.items()
    ]
    if not options.get("add_missing_heavy_atoms", True):
        fixer.missingAtoms = {}
        fixer.missingTerminals = {}
    if fixer.missingAtoms or fixer.missingTerminals or fixer.missingResidues:
        fixer.addMissingAtoms()

    hydrogen_added = False
    pH = float(options.get("pH", 7.4))
    hydrogen_minimization: dict[str, Any] = {"status": "not_requested"}
    if options.get("add_hydrogens", True):
        fixer.addMissingHydrogens(pH=pH)
        hydrogen_added = True
        fixer.positions, hydrogen_minimization = _restrained_hydrogen_minimization(
            fixer.topology, fixer.positions
        )

    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8", newline="\n") as handle:
        PDBFile.writeFile(fixer.topology, fixer.positions, handle, keepIds=True)

    return {
        "available": True,
        "repair_options": {
            "repair_missing_residues": bool(options.get("repair_missing_residues", False)),
            "add_missing_heavy_atoms": bool(options.get("add_missing_heavy_atoms", True)),
            "replace_nonstandard_residues": bool(options.get("replace_nonstandard_residues", False)),
            "add_hydrogens": bool(options.get("add_hydrogens", True)),
            "pH": pH,
        },
        "proposed_missing_residues": proposed_missing_residues,
        "proposed_missing_heavy_atoms": proposed_missing_atoms,
        "proposed_missing_terminal_atoms": proposed_terminal_atoms,
        "proposed_nonstandard_residues": proposed_nonstandard,
        "hydrogens_added": hydrogen_added,
        "output_atom_count": sum(1 for _ in fixer.topology.atoms()),
        "output_residue_count": sum(1 for _ in fixer.topology.residues()),
        "hydrogen_placement": "PDBFixer/OpenMM Modeller.addHydrogens at the selected pH." if hydrogen_added else "not_requested",
        "hydrogen_minimization": hydrogen_minimization,
        "notes": [
            "Only selected polymer coordinates are repaired; retained heterogens are restored by the parent runner.",
            "PDBFixer uses standard residue pKa rules; pH is not a full protein-wide constant-pH calculation.",
            "Inserted missing-residue/loop coordinates are modeled and must be reviewed.",
        ],
    }

def _enumerate_ligand(input_path: Path, output_dir: Path, options: dict[str, Any]) -> dict[str, Any]:
    from rdkit import Chem
    from rdkit.Chem import rdMolDescriptors
    from rdkit.Chem.EnumerateStereoisomers import (
        EnumerateStereoisomers,
        StereoEnumerationOptions,
    )
    from molscrub import Scrub

    input_format = options.get("input_format")
    if input_format == "smiles":
        molecule = Chem.MolFromSmiles(input_path.read_text(encoding="utf-8").strip())
    elif input_format == "sdf":
        text = input_path.read_text(encoding="utf-8")
        # Do not strip the leading blank title line: RDKit requires all three
        # SD Mol-block header lines before atom/bond counts.
        records = [
            record.rstrip("\r\n")
            for record in text.split("$" * 4)
            if record.strip()
        ]
        if len(records) != 1:
            raise ValueError(f"MolScrub enumeration requires one SDF molecule; found {len(records)}.")
        molecule = Chem.MolFromMolBlock(records[0], removeHs=False, sanitize=True)
    else:
        raise ValueError("Ligand enumeration input_format must be sdf or smiles.")
    if molecule is None or molecule.GetNumAtoms() == 0:
        raise ValueError("RDKit could not parse the input ligand for MolScrub enumeration.")

    ph_low = float(options.get("ph_low", 7.4))
    ph_high = float(options.get("ph_high", ph_low))
    if not (0.0 <= ph_low <= ph_high <= 14.0):
        raise ValueError("pH range must satisfy 0 <= pH low <= pH high <= 14.")
    max_candidates = int(options.get("max_candidates", 12))
    if not 1 <= max_candidates <= 24:
        raise ValueError("max_candidates must be between 1 and 24.")

    scrub = Scrub(ph_low=ph_low, ph_high=ph_high)
    states = scrub(molecule)
    output_dir.mkdir(parents=True, exist_ok=True)
    candidates = []
    seen: set[str] = set()
    truncated = False
    for state in states:
        if state is None:
            continue
        stereo_options = StereoEnumerationOptions(
            onlyUnassigned=True,
            unique=True,
            maxIsomers=max_candidates,
        )
        for stereoisomer in EnumerateStereoisomers(state, options=stereo_options):
            if len(candidates) >= max_candidates:
                truncated = True
                break
            smiles = Chem.MolToSmiles(stereoisomer, isomericSmiles=True)
            if smiles in seen:
                continue
            seen.add(smiles)
            stereocentres = Chem.FindMolChiralCenters(
                stereoisomer, includeUnassigned=True, includeCIP=True
            )
            unspecified_stereocentres = sum(
                1 for _, label in stereocentres if label == "?"
            )
            candidate_number = len(candidates) + 1
            candidate_id = f"state_{candidate_number:02d}"
            stereoisomer.SetProp("_Name", f"ligand_{candidate_id}")
            filename = f"ligand_{candidate_id}.sdf"
            sdf_path = output_dir / filename
            writer = Chem.SDWriter(str(sdf_path))
            writer.write(stereoisomer)
            writer.close()
            candidates.append({
                "candidate_id": candidate_id,
                "filename": filename,
                "canonical_smiles": smiles,
                "molecular_formula": rdMolDescriptors.CalcMolFormula(stereoisomer),
                "formal_charge": int(sum(atom.GetFormalCharge() for atom in stereoisomer.GetAtoms())),
                "atom_count": int(stereoisomer.GetNumAtoms()),
                "stereocentre_count": len(stereocentres),
                "unspecified_stereocentre_count": unspecified_stereocentres,
                "has_3d_coordinates": bool(
                    stereoisomer.GetNumConformers() and stereoisomer.GetConformer().Is3D()
                ),
            })
        if truncated:
            break
    if not candidates:
        raise ValueError("MolScrub/RDKit did not return any valid ligand-state candidates.")

    return {
        "available": True,
        "pH_range": {"low": ph_low, "high": ph_high},
        "candidate_count": len(candidates),
        "candidates": candidates,
        "truncated": truncated,
        "notes": [
            "Candidates combine pH-dependent protomer/tautomer microstates with RDKit enumeration of unspecified stereocentres.",
            "No chemical or stereochemical candidate is selected automatically.",
        ],
    }


def _restrained_hydrogen_minimization(topology: Any, positions: Any) -> tuple[Any, dict[str, Any]]:
    """Relax added hydrogens while strongly restraining heavy-atom coordinates."""
    from openmm import Context, CustomExternalForce, LocalEnergyMinimizer, Platform, VerletIntegrator, unit
    from openmm.app import ForceField, HBonds, NoCutoff

    try:
        forcefield = ForceField("amber14-all.xml")
        system = forcefield.createSystem(topology, nonbondedMethod=NoCutoff, constraints=HBonds)
        before = positions.value_in_unit(unit.nanometer)
        restraint = CustomExternalForce("0.5*k*((x-x0)^2+(y-y0)^2+(z-z0)^2)")
        restraint.addGlobalParameter("k", 100000.0)
        for parameter in ("x0", "y0", "z0"):
            restraint.addPerParticleParameter(parameter)
        heavy_indices = []
        hydrogen_indices = []
        for atom in topology.atoms():
            if atom.element is not None and atom.element.symbol.upper() == "H":
                hydrogen_indices.append(atom.index)
            else:
                heavy_indices.append(atom.index)
                x, y, z = before[atom.index]
                restraint.addParticle(atom.index, [x, y, z])
        system.addForce(restraint)
        integrator = VerletIntegrator(0.001 * unit.picoseconds)
        platform = Platform.getPlatformByName("CPU")
        context = Context(system, integrator, platform)
        context.setPositions(positions)
        LocalEnergyMinimizer.minimize(context, 10.0 * unit.kilojoule_per_mole / unit.nanometer, 500)
        relaxed = context.getState(getPositions=True).getPositions(asNumpy=False)
        after = relaxed.value_in_unit(unit.nanometer)
        heavy_displacements = [sum((after[i][a] - before[i][a]) ** 2 for a in range(3)) ** 0.5 * 10.0 for i in heavy_indices]
        hydrogen_displacements = [sum((after[i][a] - before[i][a]) ** 2 for a in range(3)) ** 0.5 * 10.0 for i in hydrogen_indices]
        report = {
            "status": "completed",
            "method": "OpenMM amber14-all restrained minimization",
            "heavy_atom_restraint_kj_mol_nm2": 100000.0,
            "minimizer_max_iterations": 500,
            "heavy_atom_max_displacement_angstrom": round(max(heavy_displacements, default=0.0), 6),
            "hydrogen_mean_displacement_angstrom": round(sum(hydrogen_displacements) / len(hydrogen_displacements), 6) if hydrogen_displacements else 0.0,
        }
        del context, integrator
        return relaxed, report
    except Exception as exc:
        return positions, {
            "status": "not_performed",
            "method": "OpenMM amber14-all restrained minimization",
            "reason": f"{type(exc).__name__}: {exc}",
            "notes": ["PDBFixer hydrogen placement was retained; hydrogen geometry minimization did not complete."],
        }

def main() -> int:
    if len(sys.argv) != 5:
        print("Usage: structure_worker OPERATION INPUT_PATH OUTPUT_PATH OPTIONS_JSON", file=sys.stderr)
        return 2
    operation, input_name, output_name, options_name = sys.argv[1:]
    input_path = Path(input_name).resolve()
    output_path = Path(output_name).resolve()
    options = json.loads(Path(options_name).read_text(encoding="utf-8"))
    try:
        if operation == "preview-receptor":
            result = _preview_receptor(input_path)
            output_path.write_text(json.dumps(result, indent=2), encoding="utf-8")
        elif operation == "repair-receptor":
            result = _repair_receptor(input_path, output_path, options)
            report_path = Path(options["report_path"]).resolve()
            report_path.write_text(json.dumps(result, indent=2), encoding="utf-8")
        elif operation == "enumerate-ligand":
            result = _enumerate_ligand(input_path, output_path, options)
            report_path = Path(options["report_path"]).resolve()
            report_path.write_text(json.dumps(result, indent=2), encoding="utf-8")
        else:
            raise ValueError(f"Unknown structure worker operation: {operation}")
        return 0
    except Exception as exc:
        print(f"{type(exc).__name__}: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
