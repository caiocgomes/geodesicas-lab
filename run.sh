#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
.venv/bin/python -m unittest -v
.venv/bin/python geodesicas.py | tee resultados_run.txt
.venv/bin/python animar.py
