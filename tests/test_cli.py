from biotoolskit_runner.cli import build_parser


def test_prepare_receptor_cli_arguments():
    args = build_parser().parse_args([
        "prepare-receptor",
        "--input", "receptor.pdb",
        "--output", "receptor.pdbqt",
    ])
    assert args.command == "prepare-receptor"
    assert str(args.input) == "receptor.pdb"
    assert str(args.output) == "receptor.pdbqt"


def test_prepare_ligand_smiles_cli_arguments():
    args = build_parser().parse_args([
        "prepare-ligand",
        "--smiles", "CCO",
        "--name", "ethanol",
        "--output", "ethanol.pdbqt",
    ])
    assert args.command == "prepare-ligand"
    assert args.smiles == "CCO"
    assert args.name == "ethanol"
    assert args.no_optimize is False


def test_prepare_ligand_sdf_cli_arguments():
    args = build_parser().parse_args([
        "prepare-ligand",
        "--input", "ligand.sdf",
        "--output", "ligand.pdbqt",
        "--no-optimize",
    ])
    assert args.command == "prepare-ligand"
    assert str(args.input) == "ligand.sdf"
    assert args.no_optimize is True


def test_existing_dock_cli_remains_available():
    args = build_parser().parse_args([
        "dock",
        "--receptor", "receptor.pdbqt",
        "--ligand", "ligand.pdbqt",
        "--center-x", "0", "--center-y", "0", "--center-z", "0",
        "--size-x", "20", "--size-y", "20", "--size-z", "20",
    ])
    assert args.command == "dock"
    assert args.exhaustiveness == 8


def test_install_vina_cli_arguments():
    args = build_parser().parse_args(["install-vina", "--force"])
    assert args.command == "install-vina"
    assert args.force is True
    assert args.directory is None


def test_prepare_receptor_parser_selection_arguments():
    args = build_parser().parse_args([
        "prepare-receptor",
        "--input", "receptor.pdb",
        "--output", "receptor.pdbqt",
    ])
    assert args.parser == "auto"

    args = build_parser().parse_args([
        "prepare-receptor",
        "--input", "receptor.pdb",
        "--output", "receptor.pdbqt",
        "--parser", "prody",
    ])
    assert args.parser == "prody"
