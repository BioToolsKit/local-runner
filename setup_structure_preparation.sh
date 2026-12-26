#!/usr/bin/env bash
set -euo pipefail

PROJECT_DIR="$(cd -- "$(dirname -- "$0")" && pwd)"
TOOLS_ENV="$HOME/.local/share/biotoolskit-dock/structure-tools"
CONFIG_DIR="$HOME/.config/biotoolskit-dock"

PYTHON_BIN="$(command -v python3.11 || command -v python3 || true)"
if [[ -z "$PYTHON_BIN" ]]; then
  echo "ERROR: Python 3.11 or newer is required." >&2
  exit 1
fi

mkdir -p "$(dirname "$TOOLS_ENV")" "$CONFIG_DIR"
if [[ ! -x "$TOOLS_ENV/bin/python" ]]; then
  "$PYTHON_BIN" -m venv "$TOOLS_ENV"
fi

"$TOOLS_ENV/bin/python" -m pip install --upgrade pip
"$TOOLS_ENV/bin/python" -m pip install -e "$PROJECT_DIR[chemistry,structure-preparation]"
"$TOOLS_ENV/bin/python" -c 'import json,pathlib,sys; p=pathlib.Path(sys.argv[1]); p.parent.mkdir(parents=True,exist_ok=True); p.write_text(json.dumps({"python_executable":str(pathlib.Path(sys.executable).resolve())},indent=2),encoding="utf-8")' \
  "$CONFIG_DIR/structure-tools.json"

echo
echo "Structure-preparation tools installed in: $TOOLS_ENV"
echo "The main Dock environment was not modified."
echo "Restart BioToolsKit Dock so it discovers the isolated worker."
