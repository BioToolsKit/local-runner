from __future__ import annotations

import base64
from pathlib import Path

import pytest

pytest.importorskip("gemmi")
pytest.importorskip("rdkit")

from biotoolskit_runner.structure_inspection import (
    inspect_ligand_structure,
    inspect_protein_structure,
    inspect_structure_request,
)


def _pdb_atom(
    record: str,
    serial: int,
    atom_name: str,
    residue_name: str,
    chain: str,
    residue_number: int,
    element: str,
    *,
    altloc: str = " ",
    occupancy: float = 1.0,
    x: float = 0.0,
) -> str:
    return (
        f"{record:<6}{serial:5d} {atom_name:>4}{altloc:1}{residue_name:>3} "
        f"{chain:1}{residue_number:4d}    "
        f"{x:8.3f}{0.0:8.3f}{0.0:8.3f}{occupancy:6.2f}{20.0:6.2f}"
        f"          {element:>2s}  \n"
    )


def _protein_fixture() -> bytes:
    lines = [
        _pdb_atom("ATOM", 1, "N", "ALA", "A", 1, "N"),
        _pdb_atom("ATOM", 2, "CA", "ALA", "A", 1, "C", altloc="A", occupancy=0.6),
        _pdb_atom("ATOM", 3, "CA", "ALA", "A", 1, "C", altloc="B", occupancy=0.4, x=0.2),
        _pdb_atom("ATOM", 4, "C", "ALA", "A", 1, "C"),
        _pdb_atom("ATOM", 5, "O", "ALA", "A", 1, "O"),
        "TER\n",
        _pdb_atom("HETATM", 6, "O", "HOH", "A", 101, "O"),
        _pdb_atom("HETATM", 7, "ZN", "ZN", "A", 102, "ZN"),
        _pdb_atom("HETATM", 8, "C1", "NAD", "A", 103, "C"),
        _pdb_atom("HETATM", 9, "N1", "NAD", "A", 103, "N"),
        "END\n",
    ]
    return "".join(lines).encode("ascii")


def test_protein_inspection_reports_chains_altloc_water_ion_and_compound():
    report = inspect_protein_structure(
        _protein_fixture(), filename="sample.pdb", input_format="pdb"
    )

    assert report["status"] == "inspected"
    assert report["structure_type"] == "receptor"
    assert report["summary"]["polymer_residue_count"] == 1
    assert report["summary"]["water_residue_count"] == 1
    assert report["summary"]["ion_residue_count"] == 1
    assert report["summary"]["nonpolymer_compound_count"] == 1
    assert report["summary"]["alternate_location_atom_count"] == 2
    assert report["chains"][0]["chain_id"] == "A"
    assert report["ions"][0]["element"] == "ZN"
    assert report["nonpolymer_compounds"][0]["residue_name"] == "NAD"
    assert report["assessment"]["structure_modified"] is False
    assert any("Alternate atom locations" in warning for warning in report["warnings"])
    assert any("Water molecules" in warning for warning in report["warnings"])
    assert any("Non-polymer compounds" in warning for warning in report["warnings"])


def test_protein_inspection_rejects_unsupported_format_and_oversize_input():
    with pytest.raises(ValueError, match="PDB and mmCIF"):
        inspect_protein_structure(_protein_fixture(), filename="sample.pdb", input_format="ent")

    with pytest.raises(ValueError, match="inspection limit"):
        inspect_protein_structure(
            b"A" * (12 * 1024 * 1024 + 1),
            filename="large.pdb",
            input_format="pdb",
        )


def test_ligand_smiles_inspection_reports_formula_charge_fragments_and_stereo():
    report = inspect_ligand_structure(
        input_format="smiles",
        filename="fluoroethanol",
        smiles="C[C@H](O)F",
    )

    assert report["status"] == "inspected"
    assert report["structure_type"] == "ligand"
    assert report["molecule_count"] == 1
    assert report["heavy_atom_count"] == 4
    assert report["formal_charge"] == 0
    assert report["fragment_count"] == 1
    assert report["stereocentre_count"] == 1
    assert report["unspecified_stereocentre_atom_indices"] == []
    assert report["has_3d_coordinates"] is False
    assert report["assessment"]["protonation_state"] == "input_state_preserved"
    assert report["assessment"]["structure_modified"] is False


def test_sdf_inspection_requires_exactly_one_valid_molecule(tmp_path: Path):
    from rdkit import Chem

    source = tmp_path / "two.sdf"
    writer = Chem.SDWriter(str(source))
    writer.write(Chem.MolFromSmiles("CCO"))
    writer.write(Chem.MolFromSmiles("CC"))
    writer.close()

    with pytest.raises(ValueError, match="exactly one valid molecule"):
        inspect_ligand_structure(
            input_format="sdf",
            filename=source.name,
            data=source.read_bytes(),
        )


def test_sdf_inspection_accepts_a_single_sd_record_with_standard_delimiter(tmp_path: Path):
    from rdkit import Chem

    source = tmp_path / "single.sdf"
    writer = Chem.SDWriter(str(source))
    writer.write(Chem.MolFromSmiles("CCO"))
    writer.close()
    data = source.read_bytes()
    assert data.rstrip().endswith(b"$" * 4)

    report = inspect_ligand_structure(
        input_format="sdf",
        filename=source.name,
        data=data,
    )
    assert report["status"] == "inspected"
    assert report["molecule_count"] == 1
    assert report["molecular_formula"] == "C2H6O"


def test_inspection_request_validates_and_decodes_protein_payload():
    payload = {
        "structure_type": "receptor",
        "input_format": "pdb",
        "filename": "sample.pdb",
        "file_base64": base64.b64encode(_protein_fixture()).decode("ascii"),
    }
    report = inspect_structure_request(payload)
    assert report["structure_type"] == "receptor"
    assert report["filename"] == "sample.pdb"


def test_inspection_request_rejects_unknown_fields_and_invalid_base64():
    with pytest.raises(ValueError, match="accepts structure_type"):
        inspect_structure_request({
            "structure_type": "ligand",
            "input_format": "smiles",
            "smiles": "CCO",
            "path": "C:/secret.sdf",
        })
    with pytest.raises(ValueError, match="not valid base64"):
        inspect_structure_request({
            "structure_type": "receptor",
            "input_format": "pdb",
            "file_base64": "not base64",
        })


def _ligand_pdb_fixture() -> bytes:
    from rdkit import Chem
    from rdkit.Chem import AllChem

    molecule = Chem.AddHs(Chem.MolFromSmiles("CCO"))
    assert AllChem.EmbedMolecule(molecule, randomSeed=23) == 0
    return Chem.MolToPDBBlock(molecule).encode("ascii")


def _ligand_mol2_fixture() -> bytes:
    return "@<TRIPOS>MOLECULE\nethanol\n 9 8 0 0 0\nSMALL\nNO_CHARGES\n@<TRIPOS>ATOM\n      1 C1          0.0000    0.0000    0.0000 C.3       1 LIG1       0.0000\n      2 C2          1.5000    0.0000    0.0000 C.3       1 LIG1       0.0000\n      3 O1          2.8000    0.0000    0.0000 O.3       1 LIG1       0.0000\n      4 H1         -0.3000    1.0000    0.0000 H         1 LIG1       0.0000\n      5 H2         -0.3000   -0.5000    0.8500 H         1 LIG1       0.0000\n      6 H3         -0.3000   -0.5000   -0.8500 H         1 LIG1       0.0000\n      7 H4          1.8000    0.5000    0.8500 H         1 LIG1       0.0000\n      8 H5          1.8000    0.5000   -0.8500 H         1 LIG1       0.0000\n      9 H6          3.3000    0.5000    0.0000 H         1 LIG1       0.0000\n@<TRIPOS>BOND\n     1     1     2 1\n     2     2     3 1\n     3     1     4 1\n     4     1     5 1\n     5     1     6 1\n     6     2     7 1\n     7     2     8 1\n     8     3     9 1\n".encode("ascii")


@pytest.mark.parametrize(
    ("input_format", "filename", "data"),
    [
        ("pdb", "ligand.pdb", _ligand_pdb_fixture),
        ("mol2", "ligand.mol2", _ligand_mol2_fixture),
    ],
)
def test_coordinate_ligand_inspection_reports_formula_and_3d(
    input_format: str, filename: str, data
):
    report = inspect_ligand_structure(
        input_format=input_format, filename=filename, data=data()
    )
    assert report["status"] == "inspected"
    assert report["input_format"] == input_format
    assert report["molecule_count"] == 1
    assert report["molecular_formula"] == "C2H6O"
    assert report["fragment_count"] == 1
    assert report["has_3d_coordinates"] is True
    assert report["assessment"]["structure_modified"] is False


@pytest.mark.parametrize(
    ("input_format", "filename", "data"),
    [
        ("pdb", "ligand.pdb", _ligand_pdb_fixture),
        ("mol2", "ligand.mol2", _ligand_mol2_fixture),
    ],
)
def test_inspection_request_accepts_coordinate_ligand_formats(
    input_format: str, filename: str, data
):
    payload = {
        "structure_type": "ligand",
        "input_format": input_format,
        "filename": filename,
        "file_base64": base64.b64encode(data()).decode("ascii"),
    }
    report = inspect_structure_request(payload)
    assert report["input_format"] == input_format
    assert report["molecular_formula"] == "C2H6O"


def test_mol2_inspection_rejects_multiple_molecule_records():
    data = _ligand_mol2_fixture() + _ligand_mol2_fixture()
    with pytest.raises(ValueError, match="exactly one"):
        inspect_ligand_structure(input_format="mol2", filename="two.mol2", data=data)
