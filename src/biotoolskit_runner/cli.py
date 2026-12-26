"""Command-line interface for BioToolsKit Dock."""

from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

from . import __version__
from .api import DEFAULT_ALLOWED_ORIGIN, serve_local_api
from .errors import ConfigurationError, RunnerError
from .p2rank import check_p2rank, install_p2rank
from .preparation import (
    check_chemistry_dependencies,
    prepare_ligand_from_file,
    prepare_ligand_from_sdf,
    prepare_ligand_from_smiles,
    prepare_receptor,
)
from .vina import DockingSettings, get_vina_version, resolve_vina_binary, run_vina
from .vina_installer import install_vina


def _add_binary_option(parser: argparse.ArgumentParser) -> None:
    parser.add_argument(
        "--vina-bin",
        help="Path to Vina. Defaults to BIOTOOLSKIT_VINA_BIN, then PATH, then the managed Windows install.",
    )


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="biotoolskit-dock",
        description="Run supported BioToolsKit scientific jobs on this computer.",
    )
    parser.add_argument("--version", action="version", version=f"BioToolsKit Dock {__version__}")
    subparsers = parser.add_subparsers(dest="command", required=True)

    serve = subparsers.add_parser(
        "serve",
        help="Start the secure localhost API for the BioToolsKit website.",
    )
    serve.add_argument(
        "--origin",
        default=DEFAULT_ALLOWED_ORIGIN,
        help=f"One exact allowed website origin (default: {DEFAULT_ALLOWED_ORIGIN}).",
    )
    serve.add_argument(
        "--port",
        type=int,
        default=0,
        help="Loopback port; 0 selects an available random port (default).",
    )

    check = subparsers.add_parser("check", help="Check installed BioToolsKit tools.")
    _add_binary_option(check)
    check.add_argument(
        "--chemistry",
        action="store_true",
        help="Also check RDKit and both Meeko preparation commands.",
    )
    check.add_argument(
        "--pocket",
        action="store_true",
        help="Also check local P2Rank and the Java/Git Bash runtime requirements.",
    )

    install_pockets = subparsers.add_parser(
        "install-p2rank",
        help="Download and install the stable P2Rank 2.5.1 pocket-prediction tool (about 276 MiB).",
    )
    install_pockets.add_argument(
        "--directory",
        type=Path,
        help="Optional install directory. Defaults to the per-user BioToolsKit tools folder.",
    )
    install_pockets.add_argument(
        "--force",
        action="store_true",
        help="Re-download and replace the managed P2Rank installation.",
    )
    install_pockets.add_argument(
        "--timeout",
        type=int,
        default=120,
        help="Network timeout in seconds for each download read (default: 120).",
    )

    install = subparsers.add_parser(
        "install-vina",
        help="Download and install the pinned AutoDock Vina binary for this Windows user.",
    )
    install.add_argument(
        "--directory",
        type=Path,
        help="Optional install directory. Defaults to the per-user BioToolsKit tools folder.",
    )
    install.add_argument(
        "--force",
        action="store_true",
        help="Re-download and replace the managed Vina executable.",
    )

    prepare_rec = subparsers.add_parser(
        "prepare-receptor", help="Prepare a receptor PDB file into PDBQT with Meeko."
    )
    prepare_rec.add_argument("--input", required=True, type=Path, help="Receptor PDB file.")
    prepare_rec.add_argument("--output", required=True, type=Path, help="Output receptor PDBQT file.")
    prepare_rec.add_argument(
        "--parser",
        choices=("auto", "rdkit", "prody"),
        default="auto",
        help="Receptor parser: auto tries RDKit then bundled ProDy; or select one explicitly.",
    )
    prepare_rec.add_argument("--meeko-bin", help="Optional path to mk_prepare_receptor.py.")
    prepare_rec.add_argument("--timeout", type=int, default=900)

    prepare_lig = subparsers.add_parser(
        "prepare-ligand", help="Prepare one SDF/MOL2/PDB molecule or generate a ligand from SMILES."
    )
    ligand_source = prepare_lig.add_mutually_exclusive_group(required=True)
    ligand_source.add_argument("--input", type=Path, help="Input SDF, MOL2 or isolated single-residue PDB ligand file.")
    ligand_source.add_argument("--smiles", help="SMILES string for a single ligand.")
    prepare_lig.add_argument("--output", required=True, type=Path, help="Output ligand PDBQT file.")
    prepare_lig.add_argument("--name", default="ligand", help="Name assigned to a SMILES-derived ligand.")
    prepare_lig.add_argument("--meeko-bin", help="Optional path to mk_prepare_ligand.py.")
    prepare_lig.add_argument("--timeout", type=int, default=600)
    prepare_lig.add_argument("--seed", type=int, default=2026, help="Deterministic RDKit conformer seed.")
    prepare_lig.add_argument("--max-iterations", type=int, default=500)
    prepare_lig.add_argument(
        "--no-optimize",
        action="store_true",
        help="Generate/retain 3D coordinates without MMFF94s/UFF minimization.",
    )

    dock = subparsers.add_parser("dock", help="Run Vina using prepared receptor and ligand PDBQT files.")
    dock.add_argument("--receptor", required=True, type=Path, help="Prepared receptor PDBQT file.")
    dock.add_argument("--ligand", required=True, type=Path, help="Prepared ligand PDBQT file.")
    for axis in "xyz":
        dock.add_argument(f"--center-{axis}", required=True, type=float)
        dock.add_argument(f"--size-{axis}", required=True, type=float)
    dock.add_argument("--cpu", type=int, default=None)
    dock.add_argument("--exhaustiveness", type=int, default=8)
    dock.add_argument("--num-modes", type=int, default=9)
    dock.add_argument("--energy-range", type=float, default=3.0)
    dock.add_argument("--min-rmsd", type=float, default=1.0)
    dock.add_argument("--seed", type=int, default=None)
    dock.add_argument("--workdir", type=Path)
    dock.add_argument("--timeout", type=int, default=86_400)
    dock.add_argument("--json", action="store_true")
    _add_binary_option(dock)
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        if args.command == "serve":
            serve_local_api(allowed_origin=args.origin, port=args.port)
            return 0

        if args.command == "install-vina":
            try:
                result = install_vina(args.directory, force=args.force)
            except (OSError, ValueError) as exc:
                raise ConfigurationError(str(exc)) from exc
            action = "Downloaded and installed" if result.downloaded else "Already installed"
            print(f"{action}: AutoDock Vina {result.version}")
            print(f"Executable: {result.executable}")
            print(f"SHA-256: {result.sha256}")
            print(
                "Note: GitHub does not currently publish a SHA-256 release digest "
                "for this asset; HTTPS, release metadata, file size, PE signature, "
                "and the executable version were checked."
            )
            return 0

        if args.command == "install-p2rank":
            try:
                result = install_p2rank(
                    args.directory,
                    force=args.force,
                    timeout_seconds=args.timeout,
                )
            except (OSError, ValueError, RuntimeError) as exc:
                raise ConfigurationError(str(exc)) from exc
            action = "Downloaded and installed" if result.downloaded else "Already installed"
            print(f"{action}: P2Rank {result.version}")
            print(f"Directory: {result.install_directory}")
            if result.sha256:
                print(f"Local archive SHA-256: {result.sha256}")
            print("Runtime: Java 17 or later")
            if os.name == "nt":
                print("Windows execution: Git Bash")
            return 0

        if args.command == "check":
            binary = resolve_vina_binary(args.vina_bin)
            version = get_vina_version(binary)
            print("BioToolsKit Dock: ready")
            print(f"Vina executable: {binary}")
            print(f"Vina version: {version}")
            if args.chemistry:
                chemistry = check_chemistry_dependencies()
                print(f"RDKit version: {chemistry['rdkit']}")
                print(f"Meeko version: {chemistry['meeko']}")
                print("Meeko receptor and ligand commands: available")
            if args.pocket:
                pockets = check_p2rank()
                print(f"P2Rank version: {pockets['version']}")
                print(f"P2Rank directory: {pockets['directory']}")
                print(f"Java major version: {pockets['java_major']}")
                if pockets["git_bash"]:
                    print(f"Git Bash: {pockets['git_bash']}")
            return 0

        if args.command == "prepare-receptor":
            result = prepare_receptor(
                args.input,
                args.output,
                meeko_binary=args.meeko_bin,
                timeout_seconds=args.timeout,
                parser=args.parser,
            )
            print("Receptor preparation completed.")
            print(f"Parser:   {result.preparation_mode}")
            print(f"PDBQT:    {result.output_file}")
            print(f"Metadata: {result.metadata_file or 'not generated'}")
            print(f"Report:   {result.report_file}")
            print(f"Log:      {result.log_file}")
            print(f"Meeko:    {result.meeko_version}")
            return 0

        if args.command == "prepare-ligand":
            common = {
                "meeko_binary": args.meeko_bin,
                "timeout_seconds": args.timeout,
                "optimize": not args.no_optimize,
                "seed": args.seed,
                "max_iterations": args.max_iterations,
            }
            if args.input:
                result = prepare_ligand_from_file(args.input, args.output, **common)
            else:
                result = prepare_ligand_from_smiles(
                    args.smiles, args.output, name=args.name, **common
                )
            print("Ligand preparation completed.")
            print(f"PDBQT:  {result.output_file}")
            print(f"Report: {result.report_file}")
            print(f"Log:    {result.log_file}")
            print(f"Meeko:  {result.meeko_version}")
            return 0

        settings = DockingSettings(
            center_x=args.center_x, center_y=args.center_y, center_z=args.center_z,
            size_x=args.size_x, size_y=args.size_y, size_z=args.size_z,
            cpu=args.cpu if args.cpu is not None else max(1, (os.cpu_count() or 2) - 1),
            exhaustiveness=args.exhaustiveness, num_modes=args.num_modes,
            energy_range=args.energy_range, min_rmsd=args.min_rmsd, seed=args.seed,
        )
        result = run_vina(
            args.receptor, args.ligand, settings,
            vina_binary=args.vina_bin, workdir=args.workdir,
            timeout_seconds=args.timeout,
        )
        summary = {
            "job_id": result.job_id, "status": result.status,
            "vina_version": result.vina_version, "output_file": result.output_file,
            "vina_log": result.vina_log, "runner_log": result.runner_log,
            "report_file": result.report_file, "elapsed_seconds": result.elapsed_seconds,
            "affinities": [item.__dict__ for item in result.affinities],
        }
        if args.json:
            print(json.dumps(summary, indent=2))
        else:
            print("Docking completed successfully.")
            print(f"Job ID: {result.job_id}")
            print(f"Vina: {result.vina_version or result.vina_binary}")
            print(f"Elapsed: {result.elapsed_seconds:.2f} seconds")
            if result.affinities:
                print("\nPose affinities (kcal/mol):")
                for item in result.affinities:
                    print(f"  Mode {item.mode}: {item.affinity_kcal_mol:.2f}")
            else:
                print("No affinity table was parsed; inspect the logs.")
            print(f"\nDocked poses: {result.output_file}")
            print(f"Run report:   {result.report_file}")
            print(f"Logs:         {result.runner_log} and {result.vina_log}")
        return 0
    except RunnerError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2
    except (OSError, ValueError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 3


if __name__ == "__main__":
    raise SystemExit(main())
