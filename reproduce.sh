#!/usr/bin/env bash
# Build a repo-local virtual environment and run every certificate plus the
# self-containment gate. Safe to run from a fresh clone; nothing outside this
# repository is read or written.
#
#   ./reproduce.sh            # build .venv if absent, then verify
#   ./reproduce.sh --fresh    # rebuild .venv from scratch, then verify
set -euo pipefail
cd "$(dirname "$0")"

PYTHON="${PYTHON:-python3}"

if [[ "${1:-}" == "--fresh" ]]; then
  rm -rf .venv
fi

if [[ ! -x .venv/bin/python ]]; then
  echo ">> creating repo-local virtual environment (.venv)"
  "$PYTHON" -m venv .venv
  ./.venv/bin/python -m pip install --quiet --upgrade pip
  ./.venv/bin/pip install --quiet -r requirements.txt
fi

echo ">> running the certificate suite"
./.venv/bin/python certs/run_all.py

echo ">> running the self-containment gate"
./.venv/bin/python certs/verify_self_containment.py

echo
echo ">> done. See certs/run_all_report.txt for the per-certificate table."
