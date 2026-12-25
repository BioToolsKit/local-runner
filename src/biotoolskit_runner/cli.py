"""Command-line interface for BioToolsKit Local Runner."""

from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

from . import __version__
from .errors import RunnerError
from .vina import DockingSettings, get_vina_version, resolve_vina_binary, run_vina


def _add_binary_option(parser: argparse.ArgumentParser) -> None:
    parser.add_argument(
        "--vina-bin",
        help="Path to the Vina executable. Defaults to BIOTOOLSKIT_VINA_BIN or 'vina' on PATH.",
    )


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="biotoolskit-runner",
        description="Run supported BioToolsKit scientific jobs on this computer.",
    )
    parser.add_argument("--version", action="version", version=f"BioToolsKit Local Runner {__version__}")
    subparsers = parser.add_subparsers(dest="command", required=True)

    check = subparsers.add_parser("check", help="Check whether AutoDock Vina is installed and accessible.")
    _add_binary_option(check)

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
        if args.command == "check":
            binary = resolve_vina_binary(args.vina_bin)
            version = get_vina_version(binary)
            print("BioToolsKit Local Runner: ready")
            print(f"Vina executable: {binary}")
            print(f"Vina version: {version}")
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
    except OSError as exc:
        print(f"ERROR: File-system operation failed: {exc}", file=sys.stderr)
        return 3


if __name__ == "__main__":
    raise SystemExit(main())
