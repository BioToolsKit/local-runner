from __future__ import annotations

from pathlib import Path
import sys
from unittest.mock import patch

import pytest

from biotoolskit_runner.preparation import _pdbqt_quality_control
from biotoolskit_runner.guided_preparation import (
    _filter_selected_pdb,
    _renumber_pdb_records,
    _single_model_pdb_text,
    inspect_receptor_repair_preview,
    structure_tools_status,
)


def atom_line(
    record: str,
    serial: int,
    atom_name: str,
    altloc: str,
    residue_name: str,
    chain: str,
    residue_number: int,
    element: str,
    occupancy: float = 1.0,
) -> str:
    return (
        f"{record:<6}{serial:5d} {atom_name:4s}{altloc:1s}{residue_name:>3s} "
        f"{chain:1s}{residue_number:4d}    "
        f"{1.0:8.3f}{2.0:8.3f}{3.0:8.3f}"
        f"{occupancy:6.2f}{20.0:6.2f}          {element:>2s}"
    )


def test_single_model_selection_removes_model_wrappers_and_keeps_headers():
    source = "\n".join([
        "HEADER    TEST STRUCTURE",
        "MODEL        1",
        atom_line("ATOM", 1, "CA", " ", "ALA", "A", 1, "C"),
        "ENDMDL",
        "MODEL        2",
        atom_line("ATOM", 2, "CA", " ", "GLY", "B", 2, "C"),
        "ENDMDL",
        "END",
    ])
    result = _single_model_pdb_text(source.encode(), "pdb", 2)
    assert "HEADER    TEST STRUCTURE" in result
    assert "MODEL" not in result
    assert "GLY" in result
    assert "ALA" not in result
    assert result.rstrip().endswith("END")


def test_filter_respects_chain_altloc_and_heterogen_review_choices():
    source = "\n".join([
        "HEADER    TEST STRUCTURE",
        atom_line("ATOM", 1, "CA", " ", "ALA", "A", 1, "C"),
        atom_line("ATOM", 2, "CB", "A", "ALA", "A", 1, "C", 0.4),
        atom_line("ATOM", 3, "CB", "B", "ALA", "A", 1, "C", 0.6),
        atom_line("ATOM", 4, "CA", " ", "GLY", "B", 1, "C"),
        atom_line("HETATM", 5, "O", " ", "HOH", "A", 10, "O"),
        atom_line("HETATM", 6, "ZN", " ", "ZN", "A", 11, "ZN"),
        atom_line("HETATM", 7, "C1", " ", "LIG", "A", 12, "C"),
        atom_line("HETATM", 8, "C2", " ", "LIG", "A", 12, "C"),
        "END",
    ])
    filtered, audit = _filter_selected_pdb(
        source,
        chain_ids=["A"],
        altloc_policy="highest_occupancy",
        keep_waters=True,
        keep_ions=True,
        keep_compounds=True,
        remove_residues=["A:LIG:12"],
    )
    records = [line for line in filtered.splitlines() if line.startswith(("ATOM  ", "HETATM"))]
    assert any(line[17:20].strip() == "ALA" and line[16:17] == " " for line in records)
    assert not any(line[16:17] == "A" for line in records)
    assert not any(line[17:20].strip() == "GLY" for line in records)
    assert any(line[17:20].strip() == "HOH" for line in records)
    assert any(line[17:20].strip() == "ZN" for line in records)
    assert not any(line[17:20].strip() == "LIG" for line in records)
    assert audit["selected_chain_ids"] == ["A"]
    assert audit["removed_atom_records"]["explicit"] == 2
    assert audit["available_heterogens"] == {
        "waters": 1, "ions": 1, "other_heterogens": 1
    }


def test_altlocs_require_an_explicit_policy():
    source = "\n".join([
        atom_line("ATOM", 1, "CB", "A", "ALA", "A", 1, "C", 0.5),
        atom_line("ATOM", 2, "CB", "B", "ALA", "A", 1, "C", 0.5),
        "END",
    ])
    with pytest.raises(ValueError, match="Alternate locations are present"):
        _filter_selected_pdb(
            source, chain_ids=None, altloc_policy=None,
            keep_waters=True, keep_ions=True, keep_compounds=True,
            remove_residues=[],
        )


def test_structure_tools_status_avoids_subprocess_for_current_interpreter(monkeypatch):
    from biotoolskit_runner import guided_preparation

    monkeypatch.setattr(guided_preparation, "_worker_python", lambda: sys.executable)
    with patch("biotoolskit_runner.guided_preparation.subprocess.run") as run:
        status = structure_tools_status()

    run.assert_not_called()
    assert status["worker_python"] == sys.executable


def test_receptor_repair_preview_reports_missing_optional_tools_without_mutating_input():
    source = (
        "ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1.00 20.00           C\n"
        "END\n"
    ).encode()
    if structure_tools_status()["receptor_repair_enabled"]:
        pytest.skip("Optional structure tools are installed; this test covers the no-worker response.")
    report = inspect_receptor_repair_preview(
        source, filename="minimal.pdb", input_format="pdb"
    )
    assert report["status"] == "inspected"
    assert report["repair_preview"]["available"] is False
    assert report["repair_preview"]["setup_instructions"]


def test_pdbqt_quality_control_checks_finite_charges_atom_types_and_torsion_tree(tmp_path: Path):
    pdbqt = tmp_path / "ligand.pdbqt"
    pdbqt.write_text(
        "ROOT\n"
        "ATOM      1  C   LIG A   1       1.000   2.000   3.000  1.00  0.00     0.000 C\n"
        "ENDROOT\n"
        "TORSDOF 0\n"
        "END\n",
        encoding="utf-8",
    )
    report = _pdbqt_quality_control(pdbqt, "ligand", expected_formal_charge=0)
    assert report["status"] == "passed"
    assert report["ready_for_user_review"] is True
    assert report["atom_count"] == 1
    assert report["torsdof"] == 0

    pdbqt.write_text(
        "ROOT\n"
        "ATOM      1  X   LIG A   1       1.000   2.000   3.000  1.00  0.00       nan XX\n"
        "ENDROOT\n"
        "TORSDOF 0\n"
        "END\n",
        encoding="utf-8",
    )
    failed = _pdbqt_quality_control(pdbqt, "ligand")
    assert failed["status"] == "failed"
    assert failed["fatal_errors"]


def test_molscrub_generates_explicit_chemical_state_candidates_when_installed():
    pytest.importorskip("molscrub")
    from biotoolskit_runner.guided_preparation import enumerate_ligand_states

    report = enumerate_ligand_states(
        data=None,
        smiles="CC(=O)O",
        input_format="smiles",
        ph_low=2.0,
        ph_high=8.0,
        max_candidates=8,
    )
    assert report["available"] is True
    assert report["candidate_count"] >= 1
    assert all(candidate["sdf_base64"] for candidate in report["candidates"])
    assert all("candidate_id" in candidate for candidate in report["candidates"])


def test_pdbfixer_worker_repairs_and_reports_restrained_hydrogen_minimization(tmp_path: Path):
    pytest.importorskip("pdbfixer")
    pytest.importorskip("openmm")
    pytest.importorskip("molscrub")
    from biotoolskit_runner.guided_preparation import _run_worker

    protein = tmp_path / "alanine.pdb"
    protein.write_text(
        "HEADER    ALANINE TEST\n"
        "SEQRES   1 A    1  ALA\n"
        "ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00 20.00           N\n"
        "ATOM      2  CA  ALA A   1       1.458   0.000   0.000  1.00 20.00           C\n"
        "ATOM      3  C   ALA A   1       2.000   1.420   0.000  1.00 20.00           C\n"
        "ATOM      4  O   ALA A   1       1.300   2.400   0.000  1.00 20.00           O\n"
        "ATOM      5  CB  ALA A   1       1.900  -0.700  -1.200  1.00 20.00           C\n"
        "TER\nEND\n",
        encoding="utf-8",
    )
    output = tmp_path / "repaired.pdb"
    report_path = tmp_path / "repair.json"
    report = _run_worker(
        "repair-receptor", protein, output,
        {
            "repair_missing_residues": False,
            "add_missing_heavy_atoms": True,
            "replace_nonstandard_residues": False,
            "add_hydrogens": True,
            "pH": 7.4,
            "report_path": str(report_path),
        },
    )
    assert output.is_file()
    assert report["hydrogens_added"] is True
    assert report["hydrogen_minimization"]["status"] in {"completed", "not_performed"}
    assert report_path.is_file()


def test_pdbfixer_preview_worker_runs_when_optional_tools_are_installed(tmp_path: Path):
    pytest.importorskip("pdbfixer")
    pytest.importorskip("openmm")
    pytest.importorskip("molscrub")
    pytest.importorskip("gemmi")
    from biotoolskit_runner.guided_preparation import _run_worker

    protein = tmp_path / "alanine.pdb"
    protein.write_text(
        "HEADER    ALANINE TEST\n"
        "SEQRES   1 A    1  ALA\n"
        "ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00 20.00           N\n"
        "ATOM      2  CA  ALA A   1       1.458   0.000   0.000  1.00 20.00           C\n"
        "ATOM      3  C   ALA A   1       2.000   1.420   0.000  1.00 20.00           C\n"
        "ATOM      4  O   ALA A   1       1.300   2.400   0.000  1.00 20.00           O\n"
        "ATOM      5  CB  ALA A   1       1.900  -0.700  -1.200  1.00 20.00           C\n"
        "TER\nEND\n",
        encoding="utf-8",
    )
    report = _run_worker("preview-receptor", protein, tmp_path / "preview.json", {})
    assert report["available"] is True
    assert "missing_heavy_atoms" in report


def test_renumber_after_heterogen_merge_makes_atom_serials_unique():
    lines = [
        "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 20.00           C",
        "TER       2      ALA A   1",
        "HETATM    1  ZN   ZN  A 100       3.000   0.000   0.000  1.00 20.00          ZN",
        "HETATM    2  O   HOH A 101       4.000   0.000   0.000  1.00 20.00           O",
    ]
    result = _renumber_pdb_records(lines)
    serials = [int(line[6:11]) for line in result]
    assert serials == [1, 2, 3, 4]


def test_molscrub_and_rdkit_enumerate_unspecified_stereocentres():
    pytest.importorskip("molscrub")
    from biotoolskit_runner.guided_preparation import enumerate_ligand_states

    report = enumerate_ligand_states(
        data=None,
        smiles="CC(O)C(=O)O",
        input_format="smiles",
        ph_low=7.4,
        ph_high=7.4,
        max_candidates=8,
    )
    smiles = [candidate["canonical_smiles"] for candidate in report["candidates"]]
    assert len(set(smiles)) == len(smiles)
    assert report["candidate_count"] >= 2
    assert all(candidate["unspecified_stereocentre_count"] == 0 for candidate in report["candidates"])
    assert all(candidate["stereocentre_count"] >= 1 for candidate in report["candidates"])


def test_molscrub_state_enumeration_accepts_standard_sdf_header(tmp_path: Path):
    pytest.importorskip("molscrub")
    from rdkit import Chem
    from biotoolskit_runner.guided_preparation import enumerate_ligand_states

    sdf_path = tmp_path / "lactic-acid.sdf"
    writer = Chem.SDWriter(str(sdf_path))
    writer.write(Chem.MolFromSmiles("CC(O)C(=O)O"))
    writer.close()
    report = enumerate_ligand_states(
        data=sdf_path.read_bytes(),
        smiles=None,
        input_format="sdf",
        ph_low=7.4,
        ph_high=7.4,
        max_candidates=8,
    )
    assert report["candidate_count"] >= 2
