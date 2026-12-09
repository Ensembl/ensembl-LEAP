#!/usr/bin/env bash
# Run with bash on a Slurm submission host; this script submits the jobs itself.
set -euo pipefail
umask 077

# EDIT these paths and settings. Everything must be accessible on compute nodes.
LEAP_DIR="/path/to/ensembl-LEAP"
DB_SECRETS="/private/path/db_secrets.json"
OUTPUT_DIR="/path/to/exports/annotation_$(date +%Y%m%d_%H%M%S)"
PYTHON_BIN="python3"
CHROMOSOMES=({1..22} X Y)   # Human primary chromosomes; edit for other species.
MAX_CONCURRENT=4
CPUS=1
MEMORY="16G"
TIME_LIMIT="24:00:00"
PARTITION=""               # Optional Slurm partition.
ACCOUNT=""                 # Optional Slurm account.

# Activate the Python environment before running this launcher. Slurm inherits it.
# Requires Python 3.10+, SQLAlchemy>=2,<3 and PyMySQL>=1.1,<2.
command=("$PYTHON_BIN" "$LEAP_DIR/tools/database/export_annotation_slurm.py" submit
    --db-secrets "$DB_SECRETS" --output-dir "$OUTPUT_DIR"
    --chromosomes "${CHROMOSOMES[@]}" --python "$PYTHON_BIN"
    --max-concurrent "$MAX_CONCURRENT" --cpus "$CPUS" --mem "$MEMORY" --time "$TIME_LIMIT")
if [[ -n "$PARTITION" ]]; then command+=(--partition "$PARTITION"); fi
if [[ -n "$ACCOUNT" ]]; then command+=(--account "$ACCOUNT"); fi
"${command[@]}"
