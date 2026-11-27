# Database maintenance

Reusable administrative tools live under `tools/database`, separately from
pipeline assets and Nextflow modules. They do not run automatically during LEAP.
All commands default to read-only inspection/simulation. Database changes require
an explicit `--apply`, or `--mode write|both` for the upload runner.

## Tools

| Command | Purpose |
| --- | --- |
| `run_leap_database_upload.py` | Export, optionally simulate, upload and independently validate each chromosome. |
| `register_leap_version.py` | Check or register the dedicated `LEAP_version` attribute type. |
| `backfill_leap_provenance.py` | Report or apply a supplied run label to unlabelled legacy LEAP transcript records. |
| `replay_gene.py` | Validate a historical gene against a reference backup, restore it through Otter, replay LEAP and verify. |
| `check_uploaded_leap_annotation.py` | Compare baseline/input/final GFFs with saved upload plans. |

`database_support.py`, `audit_leap_run_attributes.py`, `resolve_otter_dataset.pl`
and `replay_gene_worker.pl` are internal helpers. The resolver's stdout contains
credentials and must only be captured by the Python commands, never printed.

Python tools require Python 3.10+, SQLAlchemy 2 and PyMySQL 1. Upload and replay
also require the compatible Ensembl/Vega/Otter Perl environment. Keep the entire
checkout layout when deploying. The normal uploader remains at
`assets/update_LEAPed_annotation.pl` and always loads the shared guard from
`assets/upload_support/LeapExonLocationGuard.pm`. It does not edit installed Otter
files or override version/history policy.

## Connections and output

Use private JSON files with `host`, `port`, `user`, `password`, `database` and
optional `dialect=mysql`; keep them outside Git with mode 0600. The registration,
backfill and upload commands also accept `--dataset YOUR_OTTER_DATASET` instead
of a JSON. Dataset mode uses both annotation and DNA connections from Otter.
JSON upload/replay supports a separate `--dna-db-secrets` if required.

Examples contain placeholders only. Select the target explicitly and use an
appropriate backup/test copy for validation. Every report-producing invocation
requires a fresh output directory; inputs and earlier reports are never replaced.
Child commands receive credential-file paths, not passwords as command-line
values. Temporary connection files are owner-only and removed on normal exit,
errors and handled interruptions. SIGKILL/machine failure can prevent cleanup.

## Register and backfill provenance

```bash
python3 tools/database/register_leap_version.py \
  --db-secrets /private/target.json
```

This returns `EXISTS` or `MISSING`. Add `--apply` to register the type if missing;
it chooses the database-generated attribute ID. The SQL equivalent is
`tools/database/register_leap_version.sql` and creates only the definition.

Report a legacy backfill without changing records:

```bash
python3 tools/database/backfill_leap_provenance.py \
  --db-secrets /private/target.json \
  --leap-version YOUR_LEGACY_RUN \
  --output /path/to/new_backfill_review
```

Inspect `plan.json` and `result.json`. Repeat with `--apply` and a fresh output
directory to register the type if necessary and insert the missing values.
The label is an explicit argument, with no release-specific default.

Only existing transcript records with exact `remark` values `LEAP_5` or `LEAP_3`
qualify. Current and historical versions are included; both tags produce one row.
Any existing `LEAP_version`, including a blank value, is preserved. Unrelated
remarks, canonical-only models, blacklisted-only models and orphan attributes do
not qualify. Coordinates, versions, IDs and source remarks are unchanged.

Stop competing backfill writers during apply. Sequential reruns are idempotent;
the tool does not claim cross-process concurrency protection. MyISAM inserts
cannot be rolled back transactionally. A failure may leave a registered type or
some inserted attributes; retain reports and inspect before retrying. Backfill
before taking an upload baseline so subsequent history comparisons include it.

## Upload and validate

```bash
python3 tools/database/run_leap_database_upload.py \
  --dataset YOUR_OTTER_DATASET \
  --input /path/to/external/unsplit.gff3 \
  --leap-version YOUR_LEAP_RUN \
  --chromosomes 21 --mode dry-run \
  --output /path/to/new_upload_review
```

`dry-run` exports and simulates. `write` skips simulation but still performs
baseline/input checks, upload and post-upload comparisons. `both` simulates,
uploads and verifies each chromosome before moving to the next. A failure stops
later chromosomes; earlier completed uploads remain. This is not a transaction
across chromosomes. See [full upload documentation](uploading_leap_annotations.md)
and [editable Slurm example](../examples/run_leap_database_upload.sbatch).

## Restore and replay one gene

This command generalises a gene-level repair. There are no built-in gene names,
chromosomes, database names, record IDs, model counts or expected action counts.
Select the historical target gene record and a matching current reference gene
from a distinct pre-update backup. Inspect the choices using read-only SQL:

```sql
SELECT gene_id, stable_id, version, is_current
FROM gene WHERE stable_id = 'YOUR_GENE_STABLE_ID'
ORDER BY gene_id;
```

Use each database's own gene record ID. The following IDs are illustrative and
must be replaced; they are database row IDs, not stable-ID version numbers:

```bash
python3 tools/database/replay_gene.py \
  --db-secrets /private/target_backup.json \
  --reference-db-secrets /private/pre_update_backup.json \
  --gene YOUR_GENE_STABLE_ID \
  --baseline-gene-id 1000 --reference-gene-id 1000 \
  --input /path/to/original/external/unsplit.gff3 \
  --leap-version YOUR_LEAP_RUN \
  --output /path/to/new_gene_replay_review
```

The default dry run reads both databases, validates complete baseline metadata,
features, authorship, dependencies and history, extracts just the selected gene
from plain/gzipped input, and inspects/plans using installed Otter. It never calls
the writer or stable-ID allocator. Input transcript versions must match that
baseline. No shortening or protected exon/CDS changes are permitted. All source
input models must belong to the selected baseline gene; the input may contain
only the eligible subset, while the gene's other models are retained.

Review `current_only_transcripts` and `baseline_only_transcripts` in the dry-run
result. Rollback removes the entire selected current gene, including any models
added since the baseline; it reconstructs only changes derived from the supplied
LEAP input. New canonical copies may receive newly allocated stable IDs. This is
not a merge of unrelated manual edits made after the baseline.

The reference must represent the selected gene as current, with matching original
model metadata, timestamps, chromosome/strand and sequence-region mapping. It is
intended for matching backup copies, not arbitrary annotations from another
release. Relational gene/transcript/exon IDs are normalized for comparison.
If the target historical records have a documented provenance backfill absent
from the reference, explicitly add `--allow-provenance-backfill`. This permits
only additional valid target run labels where reference provenance is absent;
conflicting values still fail. Other differences are never ignored.

Unknown nonempty dependency tables and archived/mapped current-only transcript
versions cause refusal for separate review. The command never guesses how to
delete those records. It preserves existing release-history tables.

An [editable Slurm launcher](../examples/replay_gene.sbatch) exposes these settings
at the top and defaults to dry run. After reviewing the dry run, repeat with
`--apply` and a fresh output directory.
Use a write-enabled target account and stop other writers/editors on that target
for the whole operation. Reference access remains read only. Apply:

1. Repeats preflight, checks permissions and saves a full target recovery dump
   with `mysqldump --max-allowed-packet=1G`. Dump failure stops before rollback.
2. Saves the before chromosome export, freezes the surrounding gene/transcript
   state and rechecks both selected gene snapshots.
3. Verifies installed runtime and state under Otter slice locks, removes only
   the selected current gene and resurrects the selected historical gene using
   Otter's normal APIs. The original historical records are not reparented.
4. Exports the restored state, invokes the regular guarded uploader on the
   gene-only input, and exports again.
5. Checks planned endpoints, protected structures, provenance, retained metadata,
   protein IDs/versions, allowed numeric version behaviour, historical membership,
   removed-record dependencies, reference/history preservation and other models
   on the chromosome. Newly created canonical models are checked through plans.

Otter remains responsible for sharing, storage, versioning and history. Reusing
existing exons can leave numeric transcript/gene versions unchanged. A newly
saved database row is distinct from a numeric version increment; the tool does
not force increments. Retained original MANE and already-covered targets must
keep their numeric versions and provenance.

Success is `REPLAY_APPLIED_AND_VERIFIED` in `result.json`. Review `context.json`,
`runtime.json`, the saved gene/history snapshots, full dump, before/restored/after
GFFs, `comparison.csv`, plans and logs. Apply is not atomic across mixed MyISAM
and InnoDB tables. Locks are released between rollback and replay. After a failed
mutation, keep writers stopped and have a DBA choose controlled recovery from
the saved full dump; do not blindly rerun or automatically restore the whole DB.

Recheck an existing generic apply without another upload:

```bash
python3 tools/database/replay_gene.py \
  --db-secrets /private/target_backup.json \
  --reference-db-secrets /private/pre_update_backup.json \
  --verify-only /path/to/existing_generic_apply \
  --output /path/to/new_verification
```

This mode needs Python/exporter dependencies and read access, not Otter or write
credentials. It verifies database identities, exports the current chromosome and
finishes comparisons using saved plans/snapshots. It never invokes rollback,
the uploader or `mysqldump`. Old one-off report formats are not migrated: retain
their archived tool bundle for verification; do not replay again to convert them.

Replay/backfill exit 0 on success, 2 on input/execution/verification failure and
130 on a handled interrupt. Replay errors retain `last_phase`. Run-specific
connections, database reports and recovery dumps belong outside the public repo.
The generalized replay is covered by synthetic tests; no live replay of this
generalized command has been performed.
