#!/usr/bin/env bash
set -euo pipefail

# Adjust this path if Vina is not already available on PATH.
export BIOTOOLSKIT_VINA_BIN="/usr/local/bin/vina"

biotoolskit-runner check

# Inputs must already be prepared PDBQT files in this first milestone.
biotoolskit-runner dock \
  --receptor ./prepared_receptor.pdbqt \
  --ligand ./prepared_ligand.pdbqt \
  --center-x 10.0 --center-y 12.0 --center-z 8.0 \
  --size-x 20.0 --size-y 20.0 --size-z 20.0 \
  --cpu 4 --exhaustiveness 8 --num-modes 9
