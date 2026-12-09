# Database tools

These commands are explicit administrative operations, separate from the LEAP
Nextflow workflow. Run them from a complete checkout with their Python/exporter
dependencies and, for upload/replay, the configured Otter Perl environment.

- `run_leap_database_upload.py`: per-chromosome upload and verification.
- `register_leap_version.py`: inspect or register the provenance attribute.
- `backfill_leap_provenance.py`: inspect or apply a supplied legacy run label.
- `replay_gene.py`: inspect, restore and replay a selected gene against a backup,
  or recheck a saved apply without uploading again.
- `check_uploaded_leap_annotation.py`: standalone saved-export comparison.
- `export_annotation_slurm.py`: chromosome export array and dependent GFF3 merge;
  see the editable [Slurm export launcher](../../examples/export_database_slurm.sh)
  and [export instructions](../../docs/db2gxf_upgrade.md#standalone-slurm-export-and-merge).

All default to read-only behaviour. Writes need explicit modes. Keep populated
connection files, dumps and run reports outside the public repository.

See [maintenance instructions](../../docs/database_maintenance.md),
[upload instructions](../../docs/uploading_leap_annotations.md) and the editable
[upload](../../examples/run_leap_database_upload.sbatch) and
[gene replay](../../examples/replay_gene.sbatch) launchers.
