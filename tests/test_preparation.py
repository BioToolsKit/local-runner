from __future__ import annotations

import json
import subprocess
from pathlib import Path
from unittest.mock import patch

import pytest

rdkit = pytest.importorskip("rdkit")
from rdkit import Chem
from rdkit.Chem import AllChem

from biotoolskit_runner.errors import InputValidationError
from biotoolskit_runner.preparation import (
    check_chemistry_dependencies,
    resolve_meeko_binary,
    prepare_ligand_from_file,
    prepare_ligand_from_sdf,
    prepare_ligand_from_smiles,
    prepare_receptor,
)


def fake_meeko_script(path: Path) -> Path:
    path.write_text("# placeholder; subprocess is mocked in these tests\n", encoding="utf-8")
    return path


def write_meeko_output(command: list[str]) -> None:
    if "--write_pdbqt" in command:
        pdbqt = Path(command[command.index("--write_pdbqt") + 1])
        metadata = Path(command[command.index("--write_json") + 1])
        metadata.write_text(json.dumps({"test": True}), encoding="utf-8")
    else:
        pdbqt = Path(command[command.index("-o") + 1])
    if "--write_pdbqt" in command:
        contents = "ATOM      1  C   REC A   1       1.000   2.000   3.000  1.00  0.00     0.000 C\nEND\n"
    else:
        contents = "ROOT\nATOM      1  C   LIG A   1       1.000   2.000   3.000  1.00  0.00     0.000 C\nENDROOT\nTORSDOF 0\nEND\n"
    pdbqt.write_text(contents, encoding="utf-8")


def successful_meeko(command, **kwargs):
    write_meeko_output(command)
    return subprocess.CompletedProcess(command, 0, "Meeko preparation complete\n", "")


def test_prepare_receptor_pdb_creates_pdbqt_json_and_report(tmp_path: Path):
    receptor = tmp_path / "receptor.pdb"
    receptor.write_text(
        "ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1.00 20.00           C\nEND\n",
        encoding="utf-8",
    )
    meeko = fake_meeko_script(tmp_path / "mk_prepare_receptor.py")
    output = tmp_path / "out" / "receptor.pdbqt"

    with patch("biotoolskit_runner.preparation.subprocess.run", side_effect=successful_meeko) as mocked:
        result = prepare_receptor(receptor, output, meeko_binary=meeko)

    assert Path(result.output_file).is_file()
    assert Path(result.metadata_file).is_file()
    assert Path(result.report_file).is_file()
    assert Path(result.log_file).is_file()
    report = json.loads(Path(result.report_file).read_text(encoding="utf-8"))
    assert report["status"] == "completed"
    assert report["input_format"] == "PDB"
    assert report["quality_control"]["status"] == "passed"
    command = mocked.call_args.args[0]
    assert "--read_pdb" in command
    assert "--write_pdbqt" in command
    assert mocked.call_args.kwargs["shell"] is False


def test_prepare_receptor_auto_falls_back_to_bundled_prody_parser(tmp_path: Path):
    receptor = tmp_path / "interrupted_residue.pdb"
    receptor.write_text(
        "ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1.00 20.00           C\nEND\n",
        encoding="utf-8",
    )
    meeko = fake_meeko_script(tmp_path / "mk_prepare_receptor.py")
    output = tmp_path / "out" / "receptor.pdbqt"

    def rdkit_fails_prody_succeeds(command, **kwargs):
        if "--read_pdb" in command:
            return subprocess.CompletedProcess(
                command, 1, "", "ValueError: interrupted residues in PDB"
            )
        assert "--read_with_prody" in command
        write_meeko_output(command)
        return subprocess.CompletedProcess(command, 0, "ProDy preparation complete\n", "")

    with patch(
        "biotoolskit_runner.preparation.subprocess.run",
        side_effect=rdkit_fails_prody_succeeds,
    ) as mocked:
        result = prepare_receptor(receptor, output, meeko_binary=meeko)

    assert mocked.call_count == 2
    assert "--read_pdb" in mocked.call_args_list[0].args[0]
    assert "--read_with_prody" in mocked.call_args_list[1].args[0]
    assert Path(result.output_file).is_file()
    assert Path(result.metadata_file).is_file()
    assert result.preparation_mode == "Meeko --read_with_prody (bundled ProDy PDB parser)"

    report = json.loads(Path(result.report_file).read_text(encoding="utf-8"))
    assert report["requested_parser"] == "auto"
    assert report["selected_parser"] == "prody"
    assert report["parser_attempts"] == [
        {"parser": "rdkit", "status": "FAILED"},
        {"parser": "prody", "status": "SUCCESS"},
    ]
    log = Path(result.log_file).read_text(encoding="utf-8")
    assert "interrupted residues" in log
    assert "PRODY PARSER: SUCCESS" in log


def test_prepare_receptor_can_select_prody_directly(tmp_path: Path):
    receptor = tmp_path / "receptor.pdb"
    receptor.write_text(
        "ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1.00 20.00           C\nEND\n",
        encoding="utf-8",
    )
    meeko = fake_meeko_script(tmp_path / "mk_prepare_receptor.py")
    output = tmp_path / "receptor_prody.pdbqt"

    with patch(
        "biotoolskit_runner.preparation.subprocess.run",
        side_effect=successful_meeko,
    ) as mocked:
        result = prepare_receptor(receptor, output, meeko_binary=meeko, parser="prody")

    assert mocked.call_count == 1
    command = mocked.call_args.args[0]
    assert "--read_with_prody" in command
    assert "--read_pdb" not in command
    assert result.preparation_mode == "Meeko --read_with_prody (bundled ProDy PDB parser)"


def test_prepare_smiles_generates_3d_explicit_hydrogen_sdf_then_pdbqt(tmp_path: Path):
    meeko = fake_meeko_script(tmp_path / "mk_prepare_ligand.py")
    output = tmp_path / "ethanol.pdbqt"

    with patch("biotoolskit_runner.preparation.subprocess.run", side_effect=successful_meeko) as mocked:
        result = prepare_ligand_from_smiles(
            "CCO", output, name="ethanol", meeko_binary=meeko, seed=77
        )

    assert Path(result.output_file).is_file()
    assert Path(result.report_file).is_file()
    report = json.loads(Path(result.report_file).read_text(encoding="utf-8"))
    assert report["input_format"] == "SMILES"
    assert report["original_smiles"] == "CCO"
    assert report["generated_3d_coordinates"] is True
    assert report["explicit_hydrogens"] is True
    assert report["conformer_seed"] == 77
    assert report["charge_model"] == "gasteiger"
    assert report["quality_control"]["status"] == "passed"

    normalized = output.with_name(output.stem + ".normalized.sdf")
    molecule = next(iter(Chem.SDMolSupplier(str(normalized), removeHs=False)))
    assert molecule is not None
    assert molecule.GetNumConformers() == 1
    assert molecule.GetConformer().Is3D()
    assert any(atom.GetAtomicNum() == 1 for atom in molecule.GetAtoms())
    command = mocked.call_args.args[0]
    assert Path(command[command.index("-i") + 1]).is_file()
    assert command[command.index("-o") + 1] == str(output.resolve())
    assert mocked.call_args.kwargs["shell"] is False


def test_prepare_2d_sdf_generates_3d_coordinates(tmp_path: Path):
    molecule = Chem.MolFromSmiles("CCO")
    assert molecule is not None
    AllChem.Compute2DCoords(molecule)
    source = tmp_path / "ethanol_2d.sdf"
    writer = Chem.SDWriter(str(source))
    writer.write(molecule)
    writer.close()

    meeko = fake_meeko_script(tmp_path / "mk_prepare_ligand.py")
    output = tmp_path / "prepared.pdbqt"
    with patch("biotoolskit_runner.preparation.subprocess.run", side_effect=successful_meeko):
        result = prepare_ligand_from_sdf(source, output, meeko_binary=meeko)

    report = json.loads(Path(result.report_file).read_text(encoding="utf-8"))
    assert report["input_format"] == "SDF"
    assert report["generated_3d_coordinates"] is True
    normalized = output.with_name(output.stem + ".normalized.sdf")
    prepared = next(iter(Chem.SDMolSupplier(str(normalized), removeHs=False)))
    assert prepared is not None
    assert prepared.GetConformer().Is3D()
    assert any(atom.GetAtomicNum() == 1 for atom in prepared.GetAtoms())


def test_receptor_template_overrides_are_passed_to_meeko(tmp_path: Path):
    receptor = tmp_path / "receptor.pdb"
    receptor.write_text(
        "ATOM      1  CA  HIS A  17       1.000   2.000   3.000  1.00 20.00           C\nEND\n",
        encoding="utf-8",
    )
    meeko = fake_meeko_script(tmp_path / "mk_prepare_receptor.py")
    with patch("biotoolskit_runner.preparation.subprocess.run", side_effect=successful_meeko) as mocked:
        result = prepare_receptor(
            receptor, tmp_path / "prepared.pdbqt",
            meeko_binary=meeko, template_overrides="A:17=HID",
        )
    command = mocked.call_args.args[0]
    assert command[command.index("--set_template") + 1] == "A:17=HID"
    report = json.loads(Path(result.report_file).read_text(encoding="utf-8"))
    assert report["template_overrides"] == "A:17=HID"


def test_ligand_charge_model_is_explicit_and_reported(tmp_path: Path):
    meeko = fake_meeko_script(tmp_path / "mk_prepare_ligand.py")
    with patch("biotoolskit_runner.preparation.subprocess.run", side_effect=successful_meeko) as mocked:
        result = prepare_ligand_from_smiles(
            "CCO", tmp_path / "ethanol.pdbqt",
            meeko_binary=meeko, charge_model="nagl",
        )
    command = mocked.call_args.args[0]
    assert command[command.index("--charge_model") + 1] == "nagl"
    report = json.loads(Path(result.report_file).read_text(encoding="utf-8"))
    assert report["charge_model"] == "nagl"


def test_invalid_smiles_is_rejected_before_meeko(tmp_path: Path):
    meeko = fake_meeko_script(tmp_path / "mk_prepare_ligand.py")
    with patch("biotoolskit_runner.preparation.subprocess.run") as mocked:
        with pytest.raises(InputValidationError, match="could not parse"):
            prepare_ligand_from_smiles(
                "C1(", tmp_path / "invalid.pdbqt", meeko_binary=meeko
            )
    mocked.assert_not_called()


def test_multiple_molecule_sdf_is_rejected(tmp_path: Path):
    source = tmp_path / "multiple.sdf"
    writer = Chem.SDWriter(str(source))
    writer.write(Chem.MolFromSmiles("CCO"))
    writer.write(Chem.MolFromSmiles("CC"))
    writer.close()
    meeko = fake_meeko_script(tmp_path / "mk_prepare_ligand.py")

    with pytest.raises(InputValidationError, match="exactly one molecule"):
        prepare_ligand_from_sdf(source, tmp_path / "multiple.pdbqt", meeko_binary=meeko)



def test_installed_meeko_commands_are_discoverable_and_respond_to_help():
    versions = check_chemistry_dependencies()
    assert versions["rdkit"]
    assert versions["meeko"].startswith("0.9.")
    for kind in ("receptor", "ligand"):
        executable = resolve_meeko_binary(kind)
        completed = subprocess.run(
            [executable, "--help"],
            capture_output=True,
            text=True,
            timeout=30,
            check=False,
            shell=False,
        )
        assert completed.returncode == 0, completed.stderr
        assert "usage" in (completed.stdout + completed.stderr).lower()


def _ethanol_pdb_text() -> str:
    molecule = Chem.AddHs(Chem.MolFromSmiles("CCO"))
    assert AllChem.EmbedMolecule(molecule, randomSeed=19) == 0
    return Chem.MolToPDBBlock(molecule)


def _ethanol_mol2_text() -> str:
    return "@<TRIPOS>MOLECULE\nethanol\n 9 8 0 0 0\nSMALL\nNO_CHARGES\n@<TRIPOS>ATOM\n      1 C1          0.0000    0.0000    0.0000 C.3       1 LIG1       0.0000\n      2 C2          1.5000    0.0000    0.0000 C.3       1 LIG1       0.0000\n      3 O1          2.8000    0.0000    0.0000 O.3       1 LIG1       0.0000\n      4 H1         -0.3000    1.0000    0.0000 H         1 LIG1       0.0000\n      5 H2         -0.3000   -0.5000    0.8500 H         1 LIG1       0.0000\n      6 H3         -0.3000   -0.5000   -0.8500 H         1 LIG1       0.0000\n      7 H4          1.8000    0.5000    0.8500 H         1 LIG1       0.0000\n      8 H5          1.8000    0.5000   -0.8500 H         1 LIG1       0.0000\n      9 H6          3.3000    0.5000    0.0000 H         1 LIG1       0.0000\n@<TRIPOS>BOND\n     1     1     2 1\n     2     2     3 1\n     3     1     4 1\n     4     1     5 1\n     5     1     6 1\n     6     2     7 1\n     7     2     8 1\n     8     3     9 1\n"


@pytest.mark.parametrize(
    ("extension", "input_format", "text"),
    [
        (".pdb", "pdb", _ethanol_pdb_text),
        (".mol2", "mol2", _ethanol_mol2_text),
    ],
)
def test_prepare_coordinate_ligand_formats_normalize_to_sdf_and_pdbqt(
    tmp_path: Path, extension: str, input_format: str, text
):
    source = tmp_path / ("ethanol" + extension)
    source.write_text(text(), encoding="utf-8")
    meeko = fake_meeko_script(tmp_path / "mk_prepare_ligand.py")
    output = tmp_path / "prepared.pdbqt"

    with patch("biotoolskit_runner.preparation.subprocess.run", side_effect=successful_meeko):
        result = prepare_ligand_from_file(source, output, meeko_binary=meeko)

    report = json.loads(Path(result.report_file).read_text(encoding="utf-8"))
    assert report["input_format"] == input_format.upper()
    assert report["quality_control"]["status"] == "passed"
    normalized = output.with_name(output.stem + ".normalized.sdf")
    molecule = next(iter(Chem.SDMolSupplier(str(normalized), removeHs=False)))
    assert molecule is not None
    assert molecule.GetNumConformers() == 1
    assert molecule.GetConformer().Is3D()
    assert any(atom.GetAtomicNum() == 1 for atom in molecule.GetAtoms())


def test_prepare_pdb_ligand_rejects_multi_residue_protein_complex(tmp_path: Path):
    source = tmp_path / "complex.pdb"
    source.write_text(_ethanol_pdb_text().replace("UNL     1", "UNL     2", 1), encoding="utf-8")
    meeko = fake_meeko_script(tmp_path / "mk_prepare_ligand.py")
    with pytest.raises(InputValidationError, match="exactly one non-hydrogen residue"):
        prepare_ligand_from_file(source, tmp_path / "complex.pdbqt", meeko_binary=meeko)
