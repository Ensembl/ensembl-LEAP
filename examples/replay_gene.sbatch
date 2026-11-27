#!/usr/bin/env bash
#SBATCH --job-name=LEAP_gene_replay
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=48:00:00
#SBATCH --output=slurm-%x-%j.out
#SBATCH --error=slurm-%x-%j.err
set -euo pipefail
umask 077

# EDIT: all values describe the selected target/reference backups and original run.
LEAP_DIR="/path/to/ensembl-LEAP"
TARGET_SECRETS="/private/target_backup.json"
REFERENCE_SECRETS="/private/pre_update_backup.json"
DNA_SECRETS=""  # Optional separate DNA connection.
GENE_STABLE_ID="YOUR_GENE_STABLE_ID"
BASELINE_GENE_ID=1000   # Replace with the historical target gene row ID.
REFERENCE_GENE_ID=1000  # Replace with that gene's current row ID in the reference.
INPUT_GFF="/path/to/original/external/unsplit.gff3"
LEAP_VERSION="YOUR_LEAP_RUN"
MODE="dry-run"  # dry-run, apply, or verify-only.
SAVED_APPLY_DIR=""  # Required only for verify-only; reports from a generic replay.
ALLOW_PROVENANCE_BACKFILL=false
OUTPUT_DIR="/path/to/reviews/gene_${MODE}_$(date +%Y%m%d_%H%M%S)"
OTTER_SETUP=""  # Optional setup script; otherwise activate Otter before submission.
PYTHON_BIN="python3"
PERL_BIN="perl"
MYSQLDUMP_BIN="mysqldump"

if [[ -n "$OTTER_SETUP" ]]; then source "$OTTER_SETUP"; fi
[[ -f "$LEAP_DIR/tools/database/replay_gene.py" && -f "$TARGET_SECRETS" && -f "$REFERENCE_SECRETS" ]] || {
    echo 'Check LEAP_DIR and the target/reference connection paths.' >&2; exit 2;
}
command=("$PYTHON_BIN" "$LEAP_DIR/tools/database/replay_gene.py"
    --db-secrets "$TARGET_SECRETS" --reference-db-secrets "$REFERENCE_SECRETS"
    --output "$OUTPUT_DIR" --perl "$PERL_BIN" --mysqldump "$MYSQLDUMP_BIN")
case "$MODE" in
    dry-run|apply)
        command+=("--$MODE" --gene "$GENE_STABLE_ID"
            --baseline-gene-id "$BASELINE_GENE_ID" --reference-gene-id "$REFERENCE_GENE_ID"
            --input "$INPUT_GFF" --leap-version "$LEAP_VERSION") ;;
    verify-only)
        [[ -d "$SAVED_APPLY_DIR" ]] || { echo 'Set SAVED_APPLY_DIR.' >&2; exit 2; }
        command+=(--verify-only "$SAVED_APPLY_DIR") ;;
    *) echo 'MODE must be dry-run, apply or verify-only.' >&2; exit 2 ;;
esac
if [[ -n "$DNA_SECRETS" ]]; then command+=(--dna-db-secrets "$DNA_SECRETS"); fi
if [[ "$ALLOW_PROVENANCE_BACKFILL" == true ]]; then command+=(--allow-provenance-backfill); fi
"${command[@]}"
