#!/usr/bin/env bash
#SBATCH --job-name=LEAP_upload_test
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=168:00:00
#SBATCH --output=slurm-%x-%j.out
#SBATCH --error=slurm-%x-%j.err
# Add your site's account/partition settings if required.
set -euo pipefail
umask 077

# EDIT: use the updated LEAP checkout and the configured Otter TEST dataset.
LEAP_DIR="/path/to/ensembl-LEAP"
OTTER_DATASET="YOUR_OTTER_DATASET"
LEAP_VERSION="YOUR_LEAP_RUN"  # The run that produced INPUT_GFF, not today's upload date.
INPUT_GFF="/path/to/leap_output/manual_review/annotations/external/unsplit.gff3"
OUTPUT_DIR="/path/to/reviews/upload_$(date +%Y%m%d_%H%M%S)"

# Optional site-specific Otter setup script. Otherwise activate Otter before sbatch.
# Use the Perl/Ensembl/Vega/Otter versions compatible with the test database.
OTTER_SETUP=""
PERL_BIN="perl"
# Use Python 3.10+ with SQLAlchemy>=2,<3 and PyMySQL>=1.1,<2, as for LEAP export.
PYTHON_BIN="python3"
# Annotation and separate DNA connections both come from the Otter dataset.

# both = dry-run, upload and verify each chromosome before starting the next.
# dry-run = generate baseline exports/plans without uploading.
# write = skip the uploader dry run; still export baselines, upload and verify.
MODE="dry-run"
CHROMOSOMES=()    # Empty = all chromosomes in the input; use (21) for a smaller trial.

if [[ -n "$OTTER_SETUP" ]]; then
    source "$OTTER_SETUP"
fi
[[ -f "$LEAP_DIR/tools/database/run_leap_database_upload.py" ]] || {
    echo 'Set LEAP_DIR to the updated checkout.' >&2; exit 2;
}
[[ -n "$OTTER_DATASET" && -f "$INPUT_GFF" ]] || {
    echo 'Check OTTER_DATASET and INPUT_GFF settings.' >&2; exit 2;
}
cd -- "$LEAP_DIR"
command=("$PYTHON_BIN" tools/database/run_leap_database_upload.py
    --dataset "$OTTER_DATASET" --input "$INPUT_GFF" --output "$OUTPUT_DIR"
    --perl "$PERL_BIN" --mode "$MODE" --leap-version "$LEAP_VERSION")
if (( ${#CHROMOSOMES[@]} )); then
    command+=(--chromosomes "${CHROMOSOMES[@]}")
fi
"${command[@]}"
