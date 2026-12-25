"""Opt-in real 1IEP/imatinib redocking integration test.

Run with BIOTOOLSKIT_RUN_INTEGRATION=1 after installing Meeko, RDKit and Vina.
The structure files are fetched from an immutable AutoDock-Vina repository commit.
"""

from __future__ import annotations

import os
import urllib.request
from pathlib import Path

import pytest

pytestmark = pytest.mark.integration

DATA_COMMIT = "728bdfc6303d2afa230bec14fac7a403b9627ff9"
DATA_BASE = (
    "https://raw.githubusercontent.com/forlilab/AutoDock-Vina/"
    f"{DATA_COMMIT}/example/basic_docking/data"
)
INPUTS = {
    "1iep_receptorH.pdb": 357444,
    "1iep_ligand.sdf": 6621,
}


def _download_fixture(filename: str, destination: Path) -> None:
    url = f"{DATA_BASE}/{filename}"
    request = urllib.request.Request(
        url,
        headers={"User-Agent": "BioToolsKit-Local-Runner-integration-test"},
    )
    with urllib.request.urlopen(request, timeout=60) as response:
        if not response.geturl().startswith("https://"):
            raise RuntimeError("The fixture download did not remain on HTTPS.")
        payload = response.read(INPUTS[filename] + 1)
    expected_size = INPUTS[filename]
    if len(payload) != expected_size:
        raise RuntimeError(
            f"Unexpected size for {filename}: expected {expected_size}, "
            f"received {len(payload)} bytes."
        )
    destination.write_bytes(payload)


def test_1iep_imatinib_redocking_recovers_crystal_pose(tmp_path: Path):
    if os.environ.get("BIOTOOLSKIT_RUN_INTEGRATION") != "1":
        pytest.skip("Set BIOTOOLSKIT_RUN_INTEGRATION=1 to run real docking integration.")

    rdkit = pytest.importorskip("rdkit")
    from rdkit import Chem
    from rdkit.Chem import rdMolAlign

    from meeko import PDBQTMolecule, RDKitMolCreate

    from biotoolskit_runner.errors import ConfigurationError
    from biotoolskit_runner.preparation import (
        prepare_ligand_from_sdf,
        prepare_receptor,
    )
    from biotoolskit_runner.vina import (
        DockingSettings,
        resolve_vina_binary,
        run_vina,
    )

    try:
        vina_binary = resolve_vina_binary()
    except ConfigurationError as exc:
        pytest.skip(f"AutoDock Vina is not installed or configured: {exc}")

    receptor = tmp_path / "1iep_receptorH.pdb"
    ligand = tmp_path / "1iep_ligand.sdf"
    _download_fixture(receptor.name, receptor)
    _download_fixture(ligand.name, ligand)

    receptor_result = prepare_receptor(
        receptor,
        tmp_path / "1iep_receptor.pdbqt",
        parser="auto",
        timeout_seconds=1800,
    )
    assert receptor_result.preparation_mode is not None
    assert "ProDy" in receptor_result.preparation_mode

    ligand_result = prepare_ligand_from_sdf(
        ligand,
        tmp_path / "1iep_ligand.pdbqt",
        optimize=False,
        timeout_seconds=600,
    )

    settings = DockingSettings(
        center_x=15.190,
        center_y=53.903,
        center_z=16.917,
        size_x=20.0,
        size_y=20.0,
        size_z=20.0,
        cpu=max(1, min(4, os.cpu_count() or 2)),
        exhaustiveness=32,
        num_modes=9,
        energy_range=3.0,
        seed=2026,
    )
    docking = run_vina(
        receptor_result.output_file,
        ligand_result.output_file,
        settings,
        vina_binary=vina_binary,
        workdir=tmp_path / "vina_1iep",
        timeout_seconds=3600,
    )

    assert docking.status == "completed"
    assert Path(docking.output_file).is_file()
    assert docking.affinities
    assert docking.affinities[0].affinity_kcal_mol < -10.0

    # Export poses using Meeko's Python API, avoiding platform-specific
    # mk_export executable names such as mk_export.exe / mk_export.py.exe.
    pdbqt_molecule = PDBQTMolecule.from_file(
        docking.output_file,
        name="1IEP imatinib redocking",
        skip_typing=True,
    )
    sdf_text, failures = RDKitMolCreate.write_sd_string(pdbqt_molecule)
    assert sdf_text.strip(), "Meeko did not export any docking poses."
    assert not failures, f"Meeko could not convert docking poses: {failures}"

    docked_sdf = tmp_path / "docked_poses.sdf"
    docked_sdf.write_text(sdf_text, encoding="utf-8")
    reference_molecules = list(Chem.SDMolSupplier(str(ligand), removeHs=False))
    reference_full = next((mol for mol in reference_molecules if mol is not None), None)
    assert reference_full is not None
    reference = Chem.RemoveHs(reference_full)

    poses = [
        Chem.RemoveHs(mol)
        for mol in Chem.SDMolSupplier(str(docked_sdf), removeHs=False)
        if mol is not None
    ]
    assert poses, "The exported SDF contains no valid docked poses."

    rmsd_values = []
    for pose in poses:
        assert pose.GetNumAtoms() == reference.GetNumAtoms()
        rmsd_values.append(
            rdMolAlign.CalcRMS(
                pose,
                reference,
                maxMatches=1_000_000,
                symmetrizeConjugatedTerminalGroups=True,
            )
        )

    best_rmsd = min(rmsd_values)
    assert best_rmsd < 2.0, (
        "1IEP redocking failed the conventional 2-A heavy-atom pose-recovery "
        f"criterion; best symmetry-corrected RMSD was {best_rmsd:.3f} A."
    )

    print(
        f"Vina best score: {docking.affinities[0].affinity_kcal_mol:.2f} kcal/mol; "
        f"best crystal-pose RMSD: {best_rmsd:.3f} A; "
        f"poses exported: {len(poses)}; RDKit: {rdkit.__version__}."
    )
