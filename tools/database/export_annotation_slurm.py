#!/usr/bin/env python3
"""Submit chromosome database exports as a Slurm array, then merge after success."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shlex
import subprocess
import sys
import tempfile

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'bin'))
from annotation_db import load_connection


def save(path, value):
    temporary = path.with_suffix(path.suffix + '.tmp')
    temporary.write_text(json.dumps(value, indent=2) + '\n', encoding='utf-8')
    temporary.replace(path)


def load_manifest(path):
    path = Path(path).resolve()
    data = json.loads(path.read_text(encoding='utf-8'))
    chromosomes = data['chromosomes']
    if not isinstance(chromosomes, list) or not chromosomes or any(not isinstance(c, str) for c in chromosomes):
        raise ValueError('Manifest needs a nonempty chromosome list')
    if len(set(chromosomes)) != len(chromosomes):
        raise ValueError('Manifest needs a nonempty, unique chromosome list')
    if any(not isinstance(c, str) or not re.fullmatch(r'[A-Za-z0-9_.-]+', c) for c in chromosomes):
        raise ValueError('Invalid chromosome name in manifest')
    return path.parent, data


def partition(directory, index):
    return directory / 'chromosomes' / f'{index + 1:04d}.gff3'


def inspect_gff(path, chromosome, destination=None):
    """Validate scope and basic syntax; optionally stream records without headers."""
    digest = hashlib.sha256()
    features = transcripts = versions = 0
    region = None
    with path.open('rb') as source:
        for number, raw in enumerate(source, 1):
            digest.update(raw)
            line = raw.decode('utf-8').rstrip('\r\n')
            if not line.strip():
                continue
            if line.startswith('##gff-version'):
                if line != '##gff-version 3' or features or versions:
                    raise ValueError(f'{path}:{number}: invalid/repeated GFF3 version header')
                versions += 1
                continue
            if not versions:
                raise ValueError(f'{path}:{number}: missing GFF3 version header')
            if line.startswith('##sequence-region'):
                fields = line.split()
                if len(fields) != 4 or fields[1] != chromosome or region or features:
                    raise ValueError(f'{path}:{number}: invalid sequence-region header or chromosome')
                start, end = int(fields[2]), int(fields[3])
                if not 1 <= start <= end:
                    raise ValueError(f'{path}:{number}: invalid sequence-region interval')
                region = [chromosome, start, end]
                continue
            if line.startswith('##FASTA') or line.startswith('>'):
                raise ValueError(f'{path}:{number}: embedded FASTA is not supported')
            if not line.startswith('#'):
                fields = line.split('\t')
                if len(fields) != 9 or fields[0] != chromosome:
                    raise ValueError(f'{path}:{number}: expected nine columns on chromosome {chromosome}')
                start, end = int(fields[3]), int(fields[4])
                if not 1 <= start <= end or (region and not region[1] <= start <= end <= region[2]):
                    raise ValueError(f'{path}:{number}: invalid feature interval')
                features += 1
                transcripts += fields[2] == 'transcript'
            if destination is not None:
                destination.write(line + '\n')
    if versions != 1:
        raise ValueError(f'{path}: missing GFF3 version header')
    return dict(chromosome=chromosome, features=features, transcripts=transcripts,
                sequence_region=region, sha256=digest.hexdigest())


def export_task(manifest, index):
    directory, data = load_manifest(manifest)
    if not 0 <= index < len(data['chromosomes']):
        raise ValueError('Array task index is outside the selected chromosome list')
    chromosome = data['chromosomes'][index]
    final = partition(directory, index)
    marker = final.with_suffix('.done.json')
    if final.exists() or marker.exists():
        raise ValueError(f'Chromosome output already exists: {final}; use a fresh export directory')
    fd, name = tempfile.mkstemp(prefix=f'.{final.name}.', suffix='.partial', dir=final.parent)
    os.close(fd)
    temporary = Path(name)
    try:
        command = [data['python'], str(ROOT / 'bin/gxf_dump.py'), '--db-secrets', data['db_secrets'],
                   '--chromosome', chromosome, '--format', 'gff3', '--output', str(temporary)]
        if data['vega']:
            command.append('--vega')
        subprocess.run(command, check=True)
        stats = inspect_gff(temporary, chromosome)
        temporary.replace(final)
        save(marker, dict(status='COMPLETE', **stats))
        print(f"Chromosome {chromosome}: {stats['features']} features, {stats['transcripts']} transcripts; {final}")
    finally:
        temporary.unlink(missing_ok=True)


def merge(manifest):
    directory, data = load_manifest(manifest)
    final = directory / 'annotation.gff3'
    if final.exists():
        raise ValueError(f'Merged output already exists: {final}')
    expected = []
    for index, chromosome in enumerate(data['chromosomes']):
        path = partition(directory, index)
        marker = path.with_suffix('.done.json')
        if not path.is_file() or not marker.is_file():
            raise ValueError(f'Missing completed export for chromosome {chromosome}: {path}')
        saved = json.loads(marker.read_text(encoding='utf-8'))
        actual = inspect_gff(path, chromosome)
        if saved.get('status') != 'COMPLETE' or any(saved.get(k) != v for k, v in actual.items()):
            raise ValueError(f'Export changed or completion record is invalid: {path}')
        expected.append(actual)
    fd, name = tempfile.mkstemp(prefix='.annotation.', suffix='.partial', dir=directory)
    try:
        with os.fdopen(fd, 'w', encoding='utf-8') as out:
            out.write('##gff-version 3\n')
            for row in expected:
                if row['sequence_region']:
                    out.write('##sequence-region ' + ' '.join(map(str, row['sequence_region'])) + '\n')
            for index, row in enumerate(expected):
                actual = inspect_gff(partition(directory, index), row['chromosome'], out)
                if actual != row:
                    raise ValueError('Chromosome output changed during merging')
        Path(name).replace(final)
    finally:
        Path(name).unlink(missing_ok=True)
    summary = dict(status='COMPLETE', output=str(final), chromosomes=expected,
                   features=sum(r['features'] for r in expected),
                   transcripts=sum(r['transcripts'] for r in expected))
    save(directory / 'merge_summary.json', summary)
    print(f"Merged {len(expected)} chromosomes: {summary['features']} features; {final}")


def sbatch(arguments):
    result = subprocess.run(['sbatch', '--parsable', *arguments], capture_output=True, text=True)
    if result.returncode:
        raise ValueError('Slurm submission failed: ' + result.stderr.strip())
    identifier = result.stdout.strip().split(';')[0]
    if not identifier.isdigit():
        raise ValueError('Slurm did not return a parsable job ID')
    return identifier


def submit(args):
    chromosomes = args.chromosomes
    if len(set(chromosomes)) != len(chromosomes) or any(not re.fullmatch(r'[A-Za-z0-9_.-]+', c) for c in chromosomes):
        raise ValueError('Provide unique exact chromosome names using letters, digits, _, . or -')
    if args.max_concurrent < 1 or args.cpus < 1:
        raise ValueError('CPU and maximum concurrent task counts must be positive')
    secrets = Path(args.db_secrets).resolve()
    load_connection(secrets)  # Validate without connecting or exposing credential values.
    directory = Path(args.output_dir).resolve()
    directory.mkdir(mode=0o700, parents=True, exist_ok=False)
    (directory / 'chromosomes').mkdir()
    (directory / 'logs').mkdir()
    manifest = directory / 'manifest.json'
    save(manifest, dict(chromosomes=chromosomes, db_secrets=str(secrets), python=args.python, vega=not args.no_vega))
    common = ['--cpus-per-task', str(args.cpus), '--mem', args.mem, '--time', args.time,
              '--chdir', str(directory)]
    for option in ('partition', 'account'):
        if getattr(args, option):
            common += ['--' + option, getattr(args, option)]
    script = str(Path(__file__).resolve())
    command = [args.python, script, 'export', '--manifest', str(manifest)]
    array_id = sbatch([*common, '--job-name', 'gff_export', '--array', f'0-{len(chromosomes)-1}%{args.max_concurrent}',
                       '--output', str(directory/'logs/export_%A_%a.out'), '--error', str(directory/'logs/export_%A_%a.err'),
                       '--wrap', 'exec ' + shlex.join(command)])
    jobs = dict(status='ARRAY_SUBMITTED', export_array_job_id=array_id, output_directory=str(directory))
    save(directory / 'jobs.json', jobs)
    print(f'Export array: {array_id}', flush=True)
    merge_command = [args.python, script, 'merge', '--manifest', str(manifest)]
    merge_id = sbatch([*common, '--job-name', 'gff_merge', '--dependency', 'afterok:' + array_id,
                       '--kill-on-invalid-dep=yes', '--output', str(directory/'logs/merge_%j.out'),
                       '--error', str(directory/'logs/merge_%j.err'), '--wrap', 'exec ' + shlex.join(merge_command)])
    jobs.update(status='SUBMITTED', merge_job_id=merge_id)
    save(directory / 'jobs.json', jobs)
    print(f'Merge job: {merge_id}\nFinal GFF3: {directory / "annotation.gff3"}')


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest='command', required=True)
    p = commands.add_parser('submit', help='Submit an export array and dependent merge job')
    p.add_argument('--db-secrets', required=True)
    p.add_argument('--output-dir', required=True, help='New directory on the shared filesystem')
    p.add_argument('--chromosomes', nargs='+', required=True, help='Exact names; merged in this order')
    p.add_argument('--python', default=sys.executable, help='Python executable available on compute nodes')
    p.add_argument('--max-concurrent', type=int, default=4)
    p.add_argument('--cpus', type=int, default=1)
    p.add_argument('--mem', default='16G')
    p.add_argument('--time', default='24:00:00')
    p.add_argument('--partition')
    p.add_argument('--account')
    p.add_argument('--no-vega', action='store_true', help='Omit the exporter --vega filter')
    for name in ('export', 'merge'):
        worker = commands.add_parser(name)
        worker.add_argument('--manifest', required=True)
        if name == 'export':
            worker.add_argument('--index', type=int, help='Default: SLURM_ARRAY_TASK_ID (zero-based)')
    args = parser.parse_args(argv)
    os.umask(0o077)
    try:
        if args.command == 'submit':
            submit(args)
        elif args.command == 'merge':
            merge(args.manifest)
        else:
            index = args.index if args.index is not None else int(os.environ['SLURM_ARRAY_TASK_ID'])
            export_task(args.manifest, index)
        return 0
    except (OSError, ValueError, KeyError, TypeError, subprocess.CalledProcessError) as error:
        print('ERROR: ' + str(error), file=sys.stderr)
        return 2


if __name__ == '__main__':
    sys.exit(main())
