# Uploading LEAP annotations

`assets/update_LEAPed_annotation.pl` is a patched standalone copy of the supplied
Otter uploader. It supports the original configured dataset and a connection JSON;
it is not invoked by Nextflow or by the automatic datachecks.

The script requires the same Ensembl, Vega and Otter Perl environment as the
original uploader. A configured dataset remains supported:

```bash
perl assets/update_LEAPed_annotation.pl \
  -in /path/to/extended_annotation.gff3 \
  -dataset YOUR_OTTER_DATASET -chr 12 \
  -leap_version LEAP_20261023 \
  -out /path/to/review/mane_upload -dry_run
```

Alternatively, target the exact database in a LEAP connection JSON without
registering a dataset in Otter's `species.dat`:

```bash
perl assets/update_LEAPed_annotation.pl \
  -in /server/external_only.gff3 \
  -db_secrets /private/path/leap_test_db.json \
  -leap_version LEAP_20261023 \
  -out /server/upload_trial/chr21 -chr 21 -dry_run
```

`--db-secrets` is an alias for `-db_secrets`. Choose either the JSON or `-dataset`;
supplying both is an error. JSON fields/aliases match LEAP: `host`, `port`, `user`,
`database`/`dbname`, `password`/`pass`, and optional `dialect=mysql`. Empty passwords
are accepted; conflicting aliases, malformed JSON and invalid ports are rejected
without printing file fragments or credentials. The JSON constructs Otter's
usual `Bio::Vega::DBSQL::DBAdaptor`; region reads/writes, locking, authorship,
versioning and stable-ID assignment continue through Otter. It never
falls back to an annotation database from a configured dataset.

DNA is read from that database by default. If the annotation copy depends on a
separate DNA database, supply its connection as `-dna_db_secrets FILE` (alias
`--dna-db-secrets`). The annotation and optional DNA credentials stay in JSON
files, not command-line values. Keep these files private and outside Git.

Plain and gzipped GFF3 input are supported as before. Database persistence is enabled
only with `-write`; the default is dry run, and `-dry_run` overrides `-write`.
The existing `_input_check.txt`, `_edits.log` and write-mode `_postedit_check.txt`
outputs remain. `<OUTFILE>_plans.jsonl` additionally records each planned target,
source IDs, action, MANE sources and original/final endpoints. Review `PLAN:`
entries in the edits log for the same information. Write/post-upload failures now
return a nonzero exit status. Gzip/plain inputs are opened directly, without shell
pipelines; paths containing spaces work. Attribute order does not affect LEAP-tag
recognition. Missing IDs, duplicate transcript/exon ranks and malformed
coordinates are rejected. As before, OTT models and projected Y-PAR rows are
excluded from uploading.

## Automatic exon comparison guard

The regular uploader automatically loads
`assets/upload_support/LeapExonLocationGuard.pm`, shared with gene rollback/replay maintenance.
No extra command-line switch is needed, whether using `-dataset`, `-db_secrets`
or the Python upload-trial runner. Keep this module alongside the uploader in
that relative directory when deploying scripts to a server. Its path is resolved
from the uploader's real location, not the working directory.

The installed Otter annotation broker still performs its normal stable-ID
allocation and predecessor lookup. Before exon comparison, the guard checks that
each stored exon predecessor matches the incoming exon's reference sequence
name, coordinate system, assembly version and genomic strand. A mismatching
predecessor is replaced by the latest stored exon with the same stable ID on
the correct reference sequence and strand, using Otter's usual ordering by
current status, modification date and database ID. It is fetched through Otter's
exon adaptor. Missing or ambiguous reference context, or no matching stored
exon, causes an error instead of comparison against the wrong chromosome.

Matching predecessors and genuinely new exons are left alone. The guard only
changes the in-memory predecessor used for comparison; it makes no database
writes and does not manually assign transcript, exon or gene versions. Otter
continues to handle exon sharing, locks, authorship, storage and history normally.
Its existing versioning behaviour when extended transcripts reuse existing
exons is preserved. The wrapper applies only within this uploader process;
installed Otter files and other Otter applications are unchanged. Preloading the
same guard, as a maintenance workflow may do, does not install it twice.

An optional `LEAP_EXON_GUARD_LOG` environment variable names a JSON-lines audit
file for corrected predecessor selections. If supplied, it must be writable.
The normal upload commands above work without it. Existing database records are
not retroactively repaired by installing the guard.

## Attribute registration and per-version run provenance

`LEAP_version` is a dedicated transcript attribute, not a `remark`, a numeric
Ensembl transcript version or a new table column. Its value is the identifier of
the LEAP run that produced the uploaded extension, for example `LEAP_20261023`.
Both the Perl uploader (`-leap_version`, alias `--leap-version`) and trial runner
(`--leap-version`) require it. The Slurm example sets `LEAP_VERSION` at the top;
use the run that produced the GFF, not the date on which it is uploaded.

The supplied database has an auto-incrementing `attrib_type_id`, a unique
20-character `code`, and a text `transcript_attrib.value` linked to each numeric
`transcript_id`. Its tables use MyISAM. `tools/database/register_leap_version.sql` registers
the new code/name/description without choosing an ID or changing any transcript
attribute rows. Sequential reruns do not replace an existing definition. The
helper checks exact capitalization and a nonempty name required by Otter.

Apply the definition once to the configured test database, **before** dry-running
the uploader. Activate the Otter and Python environments as for the trial:

```bash
python3 tools/database/register_leap_version.py \
  --dataset YOUR_OTTER_DATASET --apply
```

Omit `--apply` to check only (`MISSING` exits 1, `EXISTS` exits 0). The helper also
accepts `--db-secrets FILE` instead of `--dataset`, and optional `--perl` to select
the interpreter. Applying the row needs INSERT permission on `attrib_type`;
otherwise give the SQL patch to the database administrator. Registration is a
separate explicit write, not part of an uploader dry run; MyISAM does not provide
a rollback for that insert. The uploader and runner check registration before
processing, and never silently create the type during a dry run.

Every newly stored extended transcript record gets exactly one value for this
run. Extending the same stable transcript in a later run creates a new Otter
database record with the later identifier; earlier stored records retain
their original attribute rows. The setter replaces inherited provenance only on
the edited transcript object before Otter stores the new version. It does not
issue SQL updates/deletes against existing `transcript_attrib` rows. New MANE
extension copies and further-extended canonical models get the value; original
MANE transcripts and already-covered canonical targets keep their existing
provenance, including absence of an attribute. Unknown earlier runs are not
backfilled. Attribute changes are simulated in memory during dry runs.

For existing LEAP records, the reusable maintenance command accepts the run label explicitly. It reports candidates by default and only writes with `--apply`:

```bash
python3 tools/database/backfill_leap_provenance.py \
  --dataset YOUR_OTTER_DATASET --leap-version YOUR_LEGACY_RUN \
  --output /path/to/new_backfill_review
```

It selects existing transcript records carrying exact `remark` values `LEAP_5` or `LEAP_3`, including current and historical records. Both-end tags produce one provenance value. Existing values, including blanks, are never overwritten. Canonical-extended or blacklist labels alone do not qualify. Run it before taking an upload baseline. See [database maintenance](database_maintenance.md) for apply and MyISAM limitations.

The exporter exposes the dedicated value as `LEAP_version` on transcript GFF
rows. The upload plans and post-upload checks verify the expected value. The
trial also snapshots all stored versions of affected stable IDs before/after
upload, checking that historical rows/attributes were preserved and that a real
extension produced a newly created current database record with the planned
endpoints and exactly the new run value. A new record must not reuse any
pre-existing `transcript_id`. Otter may leave the numeric transcript version
unchanged or increase it by one: its annotation broker increments the version
using an exon/translation sequence-change flag, and shared exon reuse can leave
that flag at zero. Decreased, skipped or invalid version numbers still fail.
See [Otter's transcript versioning and exon reuse implementation](https://github.com/Ensembl/ensembl-otter/blob/39dd731630a24f8d68dafa85f6def16196cea859/modules/Bio/Vega/AnnotationBroker.pm).
Original MANE models and already-covered targets must still retain their numeric
versions, endpoints and provenance; their containing gene may be stored again.
These checks supplement the current-model GFF comparison, which intentionally
ignores Ensembl version-number changes.

## Server upload trial and independent export comparison

Use an environment with compatible Ensembl/Vega/Otter Perl modules, plus Python
3.10+, SQLAlchemy 2 and PyMySQL 1. In particular, choose a Perl API compatible
with the test database's schema; an exporter working with JSON does not establish
that a different Perl API release can write that schema.

The editable Slurm example is
[`examples/run_leap_database_upload.sbatch`](../examples/run_leap_database_upload.sbatch).
Set `LEAP_DIR`, `OTTER_DATASET`, `LEAP_VERSION`, `INPUT_GFF`, `OUTPUT_DIR` and your Otter setup there,
then submit it. The dataset is an editable placeholder. The launcher defaults to `MODE=dry-run`
and all input chromosomes. Set
`CHROMOSOMES=(21)` for a smaller trial, or `MODE=dry-run` to stop before writing.
An equivalent direct command is:

```bash
python3 tools/database/run_leap_database_upload.py \
  --dataset YOUR_OTTER_DATASET \
  --leap-version LEAP_20261023 \
  --input /server/manual_review/annotations/external/unsplit.gff3 \
  --output /server/new_upload_trial \
  --mode both --chromosomes 21
```

Omit `--chromosomes` to process every chromosome present in the GFF. Optional
`--perl` selects the Otter interpreter. Run the Python command using the
environment with the exporter dependencies. Choose one of three modes:

| Mode | Behaviour for each selected chromosome |
| --- | --- |
| `dry-run` | Export the baseline, simulate and validate the upload, save the history snapshot; no writes. This is the CLI and Slurm example default. |
| `write` | Export a fresh baseline, check input compatibility, snapshot history, upload, export again and verify. No uploader dry run. |
| `both` | Export the baseline, dry-run and validate, snapshot history, upload, export again and verify.  |

In `both` mode chromosome 1 completes **baseline → dry run → upload → verification**
before chromosome 2 starts. The runner stops at the first failed chromosome;
earlier successful chromosomes remain uploaded. In `dry-run` mode it simulates
each chromosome without uploading any of them. In `write` mode the independent
baseline/input checks and post-upload checks still run, even though the uploader
simulation is skipped. History is captured for all baseline models in the input
genes, including possible canonical targets, because selected target IDs are not
available until the real upload produces its plans.

**Mode migration:** previously `write` included dry runs of all chromosomes before
any upload. Use `both` for simulation plus upload with the new per-chromosome
ordering; `write` now explicitly skips simulation. Use a fresh output directory
for every invocation. Write-only mode does not resume or reuse an earlier dry-run
directory. Updating this local runner does not change the existing server job;
deploy the new tools separately for future runs.

Dataset mode reads the annotation and optional DNA connection from Otter's
configuration. It resolves the configured target once and freezes that connection
for all operations, including exports, so no separately maintained secrets JSON
is needed. Both `write` and `both` reject a dataset marked read-only; `dry-run`
can still use it. Missing datasets or invalid configuration stop before any upload.

The internal `resolve_otter_dataset.pl` bridge captures the connection privately;
its credential-bearing output must not be run directly into a terminal or log.
The runner automatically creates owner-only temporary connection files outside
the reports directory (directory mode 0700, files 0600), for the existing uploader
and exporter interfaces. Those files are removed on completion, error, Ctrl-C or
handled termination. As with any process, SIGKILL or a machine crash cannot run
cleanup handlers. Credentials are not written into reports, command-line values
or the downloadable bundle. The summary records `connection_source=otter_dataset`
and the dataset name. The resolver is covered by tests with mocked Otter config;
the real server environment and configured target must still be tested there.

For systems without an Otter dataset, the runner still accepts
`--db-secrets FILE` instead of `--dataset`, with optional `--dna-db-secrets FILE`.
The modes are mutually exclusive. Dataset mode always uses its configured DNA
connection and rejects a separate DNA override. The main LEAP pipeline's database
JSON interface is unchanged.

The runner creates a **new** directory and splits a review copy of the GFF by
chromosome. It exports the current database annotation before editing each
chromosome, including artifact and non-VEGA models so unrelated stored models can
be checked. It then
independently checks the requested protected structures against that baseline.
In `dry-run` and `both` it also validates the simulated MANE/canonical target plans
and uploader input report. Missing/skipped sources, unexpected input warnings,
shortening or incompatible models stop that chromosome before its upload. Later
chromosomes are not started; prior successful uploads are retained.

In `write` and `both`, each chromosome is uploaded and exported again. The runner
still attempts the after export if the uploader returns an error, preserving evidence
of any completed writes. It stops further chromosome uploads on the first write,
export or comparison failure. Otter commits gene writes individually; this is
not a whole-run rollback mechanism. `summary.json` is refreshed as chromosomes
progress, preserving completed partition statuses if a later chromosome fails.
Use the dedicated test database supplied for the trial. Existing output
directories are never reused, and source GFF/secrets
files are never overwritten. Logs redact connection values. No credentials are
copied into the trial directory.

Outputs include:

```text
summary.json                          # Overall status, scope, input hash, per-chromosome findings
inputs/<chromosome>.gff3               # Scoped upload input copies
<chromosome>/before.gff3               # Baseline current database export
<chromosome>/dry_run_input_check.txt
<chromosome>/dry_run_plans.jsonl
<chromosome>/dry_run_edits.log
<chromosome>/upload_input_check.txt
<chromosome>/upload_plans.jsonl
<chromosome>/upload_edits.log
<chromosome>/upload_postedit_check.txt
<chromosome>/after.gff3                # Actual database re-export
<chromosome>/comparison.csv
<chromosome>/comparison_summary.json
<chromosome>/attribute_history_before.json
<chromosome>/attribute_history_after.json
<chromosome>/attribute_history_comparison.csv
<chromosome>/upload_check_errors.txt   # Only when actual upload plans/input checks fail
updated_database.gff3.gz               # Combined export; produced only after all selected partitions pass
```

The `dry_run_*` files exist only in `dry-run` and `both`. The `upload_*`,
`after.gff3` and comparison reports are produced by `write` and `both`.

The separate `tools/database/check_uploaded_leap_annotation.py` comparison checks exact
gene/chromosome/strand membership, feature multiplicity, protected exon and UTR
boundaries, all CDS/codon/other feature coordinates and phases, source, score and
transcript biotype. Final endpoints must equal the plan's farther-end union.
Original MANE structures/tags must remain unchanged; canonical copies must be
reused or uniquely created as appropriate. Lost models and unexpected new models
fail. Numeric transcript versions and database-assigned exon/protein IDs are
intentionally ignored because Otter manages those identities/versions. This is
a structural upload comparison, not a comparison of every annotation attribute.
The Perl post-upload report additionally checks LEAP remarks at changed ends;
its editor compares peptide sequences before/after. LEAP remarks are not all
exported as GFF tags, so their absence from the dump alone does not mean they
were absent from the database. Projected `_PAR_Y` records are reported separately;
they are not independently stored/uploaded Y models.

The runner exits `0` for a passing dry run or write trial, `1` for write/comparison
violations, and `2` for input, preflight or execution errors. Reports are retained
after failures. Full runs require space for scoped input copies, both raw exports
and the final compressed export, and can take substantially longer than a
single-chromosome trial.

## Existing canonical extended transcripts

MANE status is read from database `remark` values `MANE_select` and
`MANE_plus_clinical`. Canonical extended models are recognized through the
`Ensembl_canonical_extended` database remark, also accepting its lowercase spelling.
These attributes do not have to occur in the LEAP GFF.

For a MANE extension, the uploader searches the same gene for an existing canonical
extended transcript with the same chromosome, strand, exon count, every protected
exon boundary, genomic CDS boundaries, and exon phases/end phases. Only the
lowest-coordinate exon start and highest-coordinate exon end may differ. This
preserves the full internal exon structure and splice-facing terminal boundaries,
and distinguishes different coding models even when they share an intron chain.
Coordinates are normalized to the genome so differing slice origins do not affect
matching. Single-exon models can match, with both outer ends permitted to differ.

| Situation | Action |
| --- | --- |
| Matching existing model already covers both requested ends | `already_covered`: keep it; create no transcript |
| Matching existing model needs further extension | `update_canonical_extended`: reuse its transcript/protein IDs and metadata |
| Existing model is farther at one end and this run is farther at the other | Keep the smaller start and larger end; update the existing model |
| No matching tagged model | `create_canonical_extended`: copy the MANE model, extend it, clear copy IDs and add the canonical extended remark |
| Multiple matching tagged models | Stop before editing that gene, reporting their IDs for review |

Different protected exon or CDS structures are not candidates for reuse. The
original MANE transcript retains its identity, structure and MANE remarks. Changed
terminal exons of canonical extended models are detached before editing so shared
exon objects do not change other models. Existing LEAP remarks are retained without
adding repeated instances of the same remark.

The whole gene is planned before edits. If both a canonical transcript and its MANE
source occur in the input, their selected extensions are combined into one update
using the farther endpoint at each end. Equivalent MANE sources requiring a new
canonical model are combined into one new copy. Processing order cannot undo a
longer selected endpoint. Repeating the same MANE upload reuses the existing result.
The script does not delete or consolidate pre-existing duplicate canonical models.

As in the supplied uploader, source models must pass the initial database/GFF
coordinate, terminal-exon and LEAP-tag checks to be scheduled for extension. Those
eligibility checks and the non-MANE extension behavior remain. The new planner also
rejects invalid coordinates and source shortening. Already completed gene writes
are not rolled back if a later gene has an error.

Post-upload checks compare the saved model with the planned endpoint union and
protected structure, verify canonical/MANE status, and verify that each original
MANE model stayed unchanged. They identify reused models by stable ID and newly
created copies by structure and final coordinates. Mismatch messages are diagnostic
log findings, as in the original uploader; they do not roll back database writes.

## Validation

```bash
python3 -m unittest discover -s tests -p test_update_leaped_annotation.py -v
```

The tests run the actual planner and editing routine with mock transcript, exon,
translation and Otter objects. They cover both strands, either/both ends, unchanged
or farther existing models, endpoint unions, repeated uploads, multiple MANE
sources, canonical input rows, CDS/exon incompatibilities, phase differences,
ambiguous matches, single-exon CDS, shared exon objects, slice offsets and
post-upload diagnostics. A separate compile-only test stubs the unavailable Otter
imports. Neither test connects to or writes a database. Real Otter persistence,
stable-ID assignment and server validation still require an environment-matched
dry run and subsequent database validation.
