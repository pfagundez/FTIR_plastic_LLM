#!/usr/bin/env sh
# Creates a local virtual environment (.venv) and installs the dependencies.
# Usage (from this folder):  sh setup_env.sh
set -e

PY=python3
command -v "$PY" >/dev/null 2>&1 || PY=python
command -v "$PY" >/dev/null 2>&1 || { echo "[ERROR] Python 3.8+ not found." >&2; exit 1; }

echo "Creating virtual environment in .venv ..."
"$PY" -m venv .venv

echo "Installing dependencies ..."
.venv/bin/python -m pip install --upgrade pip
.venv/bin/python -m pip install -r requirements.txt

echo
echo "Done. Activate the environment with:"
echo "    source .venv/bin/activate"
