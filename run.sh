#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
.venv/bin/python -m unittest -v
.venv/bin/python geodesicas.py | tee resultados_run.txt
.venv/bin/python kerr.py | tee resultados_kerr_run.txt
.venv/bin/python kerr_geodesics.py | tee resultados_kerr_geodesica_run.txt
.venv/bin/python mapa_fases.py
.venv/bin/python mapa_fases_q.py
.venv/bin/python separatriz.py
.venv/bin/python animar.py
.venv/bin/python animar_kerr.py
