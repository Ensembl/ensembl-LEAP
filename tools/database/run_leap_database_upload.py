#!/usr/bin/env python3
"""Dry-run, write and verify, or do both per chromosome using Otter or JSON configuration."""

import argparse
from collections import Counter
from contextlib import contextmanager
import csv
import gzip
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import re
import signal
import subprocess
import sys
import tempfile

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/'bin'))
from annotation_db import load_connection, redact_connection_text
import check_uploaded_leap_annotation as check
import register_leap_version as version_patch
import audit_leap_run_attributes as version_audit


def run_command(command, log, connections):
    # Child processes receive file paths, never credential values in argv/env.
    # Stream and redact output so diagnostics are retained even after a failure.
    with Path(log).open('w') as output:
        with subprocess.Popen([str(x) for x in command], stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                              text=True, encoding='utf-8', errors='replace') as process:
            try:
                for line in process.stdout:
                    for connection in connections:
                        line = redact_connection_text(line, connection)
                    output.write(line); output.flush()
                return process.wait()
            except BaseException:
                process.terminate()
                try:
                    process.wait(timeout=10)
                except subprocess.TimeoutExpired:
                    process.kill(); process.wait()
                raise


@contextmanager
def configured_connection(args):
    dataset = getattr(args, 'dataset', None)
    if bool(dataset) == bool(args.db_secrets):
        raise ValueError('Choose exactly one of --dataset and --db-secrets')
    if dataset and args.dna_db_secrets:
        raise ValueError('--dataset uses its configured DNA connection; do not add --dna-db-secrets')
    if not dataset:
        connections = [load_connection(args.db_secrets)]
        if args.dna_db_secrets:
            connections.append(load_connection(args.dna_db_secrets))
        yield args.db_secrets, args.dna_db_secrets, connections, dict(
            connection_source='json', secrets_file=str(args.db_secrets.resolve()))
        return
    # The resolver's stdout contains credentials. Capture privately in memory;
    # never use run_command (which logs output) or relay arbitrary stderr.
    result = subprocess.run([str(args.perl), str(ROOT/'tools/database/resolve_otter_dataset.pl'),
                             '--dataset', dataset], capture_output=True, text=True)
    if result.returncode:
        raise ValueError('Cannot resolve Otter dataset; check its name and the server Perl environment')
    try:
        snapshot = json.loads(result.stdout)
        if (not isinstance(snapshot, dict) or type(snapshot.get('read_only')) is not bool or
                not isinstance(snapshot.get('connection'), dict) or
                (snapshot.get('dna_connection') is not None and not isinstance(snapshot['dna_connection'], dict))):
            raise ValueError()
    except (ValueError, TypeError):
        raise ValueError('Otter returned an invalid dataset connection; no upload was started') from None
    if args.mode != 'dry-run' and snapshot['read_only']:
        raise ValueError('Configured Otter dataset is read-only; write trial was not started')
    # Freeze the resolved target for every child process. Files are outside the
    # report directory, private, and removed on exit/error/handled interruption.
    with tempfile.TemporaryDirectory(prefix='leap_otter_connection_') as temporary:
        os.chmod(temporary, 0o700)
        paths, connections = [], []
        for key in ('connection', 'dna_connection'):
            connection = snapshot.get(key)
            if connection is None:
                paths.append(None); continue
            path = Path(temporary)/(key+'.json')
            with open(path, 'x', opener=lambda p, flags: os.open(p, flags, 0o600)) as handle:
                json.dump(connection, handle)
            try:
                connections.append(load_connection(path))
            except ValueError:
                raise ValueError('Otter dataset has an incomplete or invalid database connection') from None
            paths.append(path)
        yield paths[0], paths[1], connections, dict(connection_source='otter_dataset', dataset=dataset)


def split_input(source, output, chromosomes):
    handles, counts, digest = {}, Counter(), hashlib.sha256()
    selected = set(chromosomes)
    try:
        with (gzip.open if source.name.endswith('.gz') else open)(source, 'rb') as handle:
            for number, line in enumerate(handle, 1):
                digest.update(line)
                if not line.strip() or line.startswith(b'#'):
                    continue
                f = line.rstrip(b'\r\n').split(b'\t')
                if len(f) != 9:
                    raise ValueError(f'Input line {number}: expected nine GFF3 columns')
                chrom = f[0].decode('utf-8').removeprefix('chr')
                if selected and chrom not in selected:
                    continue
                if not re.fullmatch(r'[A-Za-z0-9_.-]+', chrom) or chrom in ('.', '..'):
                    raise ValueError('Unsafe chromosome name in input')
                if chrom not in handles:
                    handles[chrom] = (output/(chrom+'.gff3')).open('wb')
                    handles[chrom].write(b'##gff-version 3\n')
                f[0] = chrom.encode()
                handles[chrom].write(b'\t'.join(f)+b'\n')
                counts[chrom] += f[2] == b'transcript'
    finally:
        for handle in handles.values():
            handle.close()
    if not handles or (selected and selected != set(handles)):
        raise ValueError('Selected chromosome is absent from the input GFF3')
    return dict(counts), digest.hexdigest()


def check_requested_models(baseline, proposed, covered=None):
    """Check input compatibility even when the optional uploader dry run is skipped."""
    problems = []
    for key, model in proposed.items():
        if model.identifier.startswith('OTT'):
            continue
        original = baseline.get(key)
        if not original:
            problems.append('Requested transcript absent from baseline: '+model.identifier)
        elif original.signature() != model.signature():
            problems.append('Protected input structure differs: '+model.identifier)
        elif model.start > original.start or model.end < original.end:
            problems.append('Input would shorten a database model: '+model.identifier)
        elif covered is not None and (model.start, model.end) != (original.start, original.end) and key not in covered:
            problems.append('Requested endpoint change was not planned: '+model.identifier)
    return problems


def input_check_problems(path):
    problems = []
    with Path(path).open() as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        if not {'skipped_transcript', 'warnings', 'transcript_id'} <= set(reader.fieldnames or []):
            raise ValueError('Uploader input-check report is malformed')
        for row in reader:
            if row['skipped_transcript'] == 'yes' or row['warnings'] not in ('', 'na'):
                problems.append(row['transcript_id']+': '+row['warnings'])
    return problems


def plan_run_problems(plans, leap_version):
    return ['Plan LEAP_version disagrees with the requested run: '+plan['target_id']
            for plan in plans if 'leap_version' not in plan or plan['leap_version'] !=
            (None if plan['action'] == 'already_covered' else leap_version)]


def preflight_partition(before, requested, plans, input_check, leap_version):
    baseline, _ = check.read_models(before)
    proposed, _ = check.read_models(requested)
    scheduled = check.load_plans(plans)
    problems = validate_plans(baseline, proposed, scheduled, leap_version)
    problems.extend(input_check_problems(input_check))
    return problems, len(scheduled)


def validate_plans(baseline, proposed, scheduled, leap_version):
    """Independently validate pure plans without invoking the Otter writer."""
    covered = {(p['chromosome'], check.stable(tid)) for p in scheduled for tid in p['source_ids']}
    problems = check_requested_models(baseline, proposed, covered)
    canonical = {}
    for model in baseline.values():
        if model.canonical:
            canonical.setdefault(model.signature(), []).append(model)
    for plan in scheduled:
        key = (plan['chromosome'], plan['target_id'])
        sources = [baseline.get((plan['chromosome'], check.stable(t))) for t in plan['source_ids']]
        candidates = [proposed.get((plan['chromosome'], check.stable(t))) for t in plan['source_ids']]
        if not all(sources) or not all(candidates):
            problems.append('Plan references missing source models: '+plan['target_id']);continue
        creating = plan['action'] == 'create_canonical_extended'
        base = sources[0] if creating else baseline.get(key)
        if not base:
            problems.append('Plan target absent from baseline: '+plan['target_id']);continue
        expected = (min([base.start]+[m.start for m in candidates]), max([base.end]+[m.end for m in candidates]))
        expected_action = ('create_canonical_extended' if creating else 'already_covered' if expected == (base.start,base.end)
                           else 'update_canonical_extended' if base.canonical else 'update_transcript')
        if expected != (plan['start'],plan['end']) or plan['action'] != expected_action or (not creating and base.mane):
            problems.append('Unsafe target, action or endpoints: '+plan['target_id'])
        if bool(plan.get('canonical')) != (creating or base.canonical) or check.stable(plan['gene_id']) != base.gene:
            problems.append('Plan canonical/gene classification disagrees with baseline: '+plan['target_id'])
        if set(plan['mane_source_ids']) != {m.identifier for m in sources if m.mane}:
            problems.append('Plan MANE classification disagrees with baseline: '+plan['target_id'])
        for source in sources:
            if source.signature() != base.signature():
                problems.append('Incompatible source/target structures: '+source.identifier)
            if source.mane:
                matches = canonical.get(source.signature(), [])
                if ((creating and matches) or (not creating and (len(matches) != 1 or matches[0].identifier != base.identifier))):
                    problems.append('MANE canonical reuse policy violated: '+source.identifier)
            elif creating or source.identifier != base.identifier:
                problems.append('Non-MANE source redirected to another model: '+source.identifier)
    problems.extend(plan_run_problems(scheduled, leap_version))
    return problems


def combine_exports(sources, destination):
    with gzip.open(destination, 'wb', compresslevel=1) as output:
        output.write(b'##gff-version 3\n')
        for source in sources:
            with Path(source).open('rb') as handle:
                for line in handle:
                    if not line.startswith(b'##gff-version'):
                        output.write(line)


def trial(args):
    if args.mode not in ('dry-run', 'write', 'both'):
        raise ValueError('Choose --mode dry-run, write or both')
    if not isinstance(getattr(args, 'leap_version', None), str) or not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.:-]{0,254}', args.leap_version):
        raise ValueError('Provide --leap-version with the LEAP run identifier, e.g. LEAP_20261023')
    if not args.input.is_file():
        raise ValueError('Input GFF3 is missing')
    if args.output.exists() or args.output.is_symlink():
        raise ValueError('Choose a new output directory; existing trials are never overwritten or resumed')
    with configured_connection(args) as (db_secrets, dna_db_secrets, connections, provenance):
        return execute_trial(args, db_secrets, dna_db_secrets, connections, provenance)


def execute_trial(args, db_secrets, dna_db_secrets, connections, provenance):
    # Check the server's Otter imports before producing any database changes.
    args.output.mkdir(parents=True, mode=0o700)
    manifest = {'mode': args.mode, 'status': 'preflight', 'input': str(args.input.resolve()),
                **provenance, 'leap_version': args.leap_version, 'partitions': []}
    summary_path = args.output/'summary.json'
    try:
        if run_command([args.perl, '-c', ROOT/'assets/update_LEAPed_annotation.pl'], args.output/'perl_environment.log', connections):
            raise ValueError('Otter/Ensembl/Vega Perl environment check failed; see perl_environment.log')
        if importlib.util.find_spec('sqlalchemy') is None or importlib.util.find_spec('pymysql') is None:
            raise ValueError('The Python used by this runner needs SQLAlchemy 2 and PyMySQL 1')
        definition = version_patch.require_definition(connections[0])
        manifest['leap_version_attribute_id'] = definition['attrib_type_id']
        inputs = args.output/'inputs'; inputs.mkdir()
        counts, digest = split_input(args.input, inputs, args.chromosomes or [])
        manifest.update(input_sha256_uncompressed=digest, input_transcripts=counts)
        chromosomes = sorted(counts, key=lambda c: (not c.isdigit(), int(c) if c.isdigit() else c))
        manifest['selected_chromosomes'] = chromosomes
        manifest['processing_order'] = 'per-chromosome'
        manifest['status'] = 'running'
        print('Processing '+str(len(chromosomes))+' chromosome(s); mode='+args.mode, flush=True)
        failures = False
        # Finish each chromosome, including verification, before starting the next.
        for chrom in chromosomes:
            print('Preparing chromosome '+chrom, flush=True)
            folder = args.output/chrom;folder.mkdir()
            item = {'chromosome': chrom, 'status': 'preflight'};manifest['partitions'].append(item)
            summary_path.write_text(json.dumps(manifest, indent=2)+'\n')
            before, proposed = folder/'before.gff3', inputs/(chrom+'.gff3')
            export = [sys.executable, ROOT/'bin/gxf_dump.py', '--db-secrets', db_secrets,
                      '--chromosome', chrom, '--artifacts', '--format', 'gff3']
            if run_command(export+['--output', before], folder/'export_before.log', connections):
                raise ValueError('Baseline export failed on chromosome '+chrom)
            upload = [args.perl, ROOT/'assets/update_LEAPed_annotation.pl', '-in', proposed,
                      '-db_secrets', db_secrets, '-chr', chrom, '-leap_version', args.leap_version]
            if dna_db_secrets:
                upload += ['-dna_db_secrets', dna_db_secrets]
            audit_plans = None
            if args.mode in ('dry-run', 'both'):
                prefix = folder/'dry_run'
                print('Dry-running chromosome '+chrom, flush=True)
                if run_command(upload+['-out', prefix, '-dry_run'], folder/'dry_run.log', connections):
                    raise ValueError('Uploader dry run failed on chromosome '+chrom)
                problems, planned = preflight_partition(before, proposed, str(prefix)+'_plans.jsonl', str(prefix)+'_input_check.txt', args.leap_version)
                item['plans'] = planned
                if problems:
                    item['status'] = 'preflight_error'
                    (folder/'preflight_errors.txt').write_text('\n'.join(problems)+'\n')
                    raise ValueError('Input/plan preflight failed on chromosome '+chrom+'; see preflight_errors.txt')
                item['status'] = 'dry_run_pass'
                print('Chromosome '+chrom+' passed dry-run checks.', flush=True)
                audit_plans = check.load_plans(str(prefix)+'_plans.jsonl')
                history_ids = version_audit.planned_ids(audit_plans)
            else:
                print('Skipping uploader dry run for chromosome '+chrom+' (--mode write).', flush=True)
                baseline, _ = check.read_models(before)
                requested, _ = check.read_models(proposed)
                problems = check_requested_models(baseline, requested)
                if problems:
                    item['status'] = 'preflight_error'
                    (folder/'preflight_errors.txt').write_text('\n'.join(problems)+'\n')
                    raise ValueError('Input compatibility preflight failed on chromosome '+chrom+'; see preflight_errors.txt')
                # Without dry-run plans the target IDs are not known yet. Capture
                # all models in source genes, including possible canonical targets.
                source_genes = {model.gene for model in requested.values()}
                history_ids = sorted({model.identifier for model in baseline.values() if model.gene in source_genes})
                del baseline, requested
                item['dry_run_skipped'] = True
            history_before = version_audit.snapshot(connections[0], history_ids, definition['attrib_type_id'],
                                                    folder/'attribute_history_before.json')
            if args.mode == 'dry-run':
                summary_path.write_text(json.dumps(manifest, indent=2)+'\n')
                continue
            else:
                print('Uploading and validating chromosome '+chrom, flush=True)
                prefix, proposed = folder/'upload', inputs/(chrom+'.gff3')
                item['status'] = 'uploading'
                summary_path.write_text(json.dumps(manifest, indent=2)+'\n')
                code = run_command(upload+['-out', prefix, '-write'], folder/'upload.log', connections)
                item['uploader_exit_code'] = code
                # Capture actual database state even when a write or post-check failed.
                export = [sys.executable, ROOT/'bin/gxf_dump.py', '--db-secrets', db_secrets,
                          '--chromosome', chrom, '--artifacts', '--format', 'gff3', '--output', folder/'after.gff3']
                export_code = run_command(export, folder/'export_after.log', connections)
                if export_code:
                    item['status'] = 'after_export_error';failures = True;break
                if not Path(str(prefix)+'_plans.jsonl').is_file():
                    item['status'] = 'upload_error_without_plans';failures = True;break
                item['status'] = 'validating_export'
                summary = check.compare(folder/'before.gff3', proposed, folder/'after.gff3', str(prefix)+'_plans.jsonl', folder/'comparison.csv')
                item['comparison'] = summary
                actual_plans = check.load_plans(str(prefix)+'_plans.jsonl')
                item['plans'] = len(actual_plans)
                upload_problems = plan_run_problems(actual_plans, args.leap_version)
                upload_problems.extend(input_check_problems(str(prefix)+'_input_check.txt'))
                item['upload_check_errors'] = upload_problems
                if upload_problems:
                    (folder/'upload_check_errors.txt').write_text('\n'.join(upload_problems)+'\n')
                if audit_plans is None:
                    audit_plans = actual_plans
                history_after = version_audit.snapshot(connections[0], history_ids, definition['attrib_type_id'],
                                                       folder/'attribute_history_after.json')
                history = version_audit.compare(history_before, history_after, audit_plans, folder/'attribute_history_comparison.csv')
                item['attribute_history'] = history
                failed = bool(code or upload_problems or summary['counts'].get('FAIL') or history['counts'].get('FAIL'))
                item['status'] = 'FAIL' if failed else 'PASS'
                print('Chromosome '+chrom+' verification '+item['status'], flush=True)
                (folder/'comparison_summary.json').write_text(json.dumps(summary, indent=2)+'\n')
                summary_path.write_text(json.dumps(manifest, indent=2)+'\n')
                if failed:
                    failures = True
                    break # Keep evidence, and stop further writes after the first bad partition.
        if args.mode == 'dry-run':
            manifest['status'] = 'dry_run_pass'
        else:
            manifest['status'] = 'FAIL' if failures else 'PASS'
            if not failures:
                combined = args.output/'updated_database.gff3.gz'
                combine_exports([args.output/c/'after.gff3' for c in chromosomes], combined)
                manifest['updated_database_gff'] = str(combined)
    except KeyboardInterrupt:
        manifest['status'] = 'INTERRUPTED'
        manifest['diagnostic'] = 'Trial interrupted; inspect retained reports for any completed gene writes'
        raise
    except (OSError, ValueError, KeyError, TypeError, subprocess.SubprocessError) as error:
        manifest['status'] = 'ERROR'
        message = str(error)
        for value in connections:
            message = redact_connection_text(message, value)
        manifest['diagnostic'] = message
        raise ValueError(message) from None
    finally:
        summary_path.write_text(json.dumps(manifest, indent=2)+'\n')
    print('Trial '+manifest['status']+': '+str(summary_path))
    return 1 if manifest['status'] == 'FAIL' else 0


def main():
    os.umask(0o077)
    parser = argparse.ArgumentParser(description=__doc__)
    connection_group = parser.add_mutually_exclusive_group(required=True)
    connection_group.add_argument('--dataset', help='Configured Otter test dataset; resolves its annotation and DNA connections')
    connection_group.add_argument('--db-secrets', type=Path)
    parser.add_argument('--dna-db-secrets', type=Path)
    parser.add_argument('--input', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--chromosomes', nargs='+')
    parser.add_argument('--mode', choices=('dry-run', 'write', 'both'), default='dry-run',
                        help='dry-run: simulate only (default); write: upload and verify without simulation; '
                             'both: simulate, upload and verify each chromosome in turn')
    parser.add_argument('--leap-version', required=True, help='Run identifier stored as the transcript LEAP_version attribute')
    parser.add_argument('--perl', default='perl')
    args = parser.parse_args()
    def interrupted(signum, frame):
        raise KeyboardInterrupt()
    previous_term = signal.signal(signal.SIGTERM, interrupted)
    try:
        return trial(args)
    except KeyboardInterrupt:
        print('ERROR: Upload trial interrupted; retained reports describe completed work', file=sys.stderr)
        return 130
    except (OSError, ValueError, KeyError, TypeError, subprocess.SubprocessError) as error:
        print('ERROR: '+str(error), file=sys.stderr)
        return 2
    finally:
        signal.signal(signal.SIGTERM, previous_term)


if __name__ == '__main__':
    sys.exit(main())
