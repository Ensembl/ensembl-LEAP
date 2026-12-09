"""Test Slurm submission and chromosome merging without Slurm or a live database."""
import argparse
import contextlib
import importlib.util
import io
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location('slurm_export', ROOT/'tools/database/export_annotation_slurm.py')
export = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(export)


class SlurmExportTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.secrets = self.root/'connection.json'
        self.secrets.write_text(json.dumps(dict(host='test-host', port=3306, user='test-user',
                                               password='PRIVATE_PASSWORD', database='test-db')))

    def manifest(self, chromosomes=('2', '1', 'Y')):
        root = self.root/'exports with spaces'
        root.mkdir()
        (root/'chromosomes').mkdir()
        manifest = root/'manifest.json'
        export.save(manifest, dict(chromosomes=list(chromosomes), db_secrets=str(self.secrets),
                                   python=sys.executable, vega=True))
        return root, manifest

    @staticmethod
    def gff(chromosome, records=True):
        header = f'##gff-version 3\n##sequence-region {chromosome} 1 1000\n'
        if not records:
            return header
        # Deliberately use transcript-rank order rather than genomic sort order.
        return header + (f'{chromosome}\ttest\tgene\t100\t400\t.\t-\t.\tID=g{chromosome}\n'
                         f'{chromosome}\ttest\ttranscript\t100\t400\t.\t-\t.\tID=t{chromosome};Parent=g{chromosome}\n'
                         f'{chromosome}\ttest\texon\t300\t400\t.\t-\t.\tParent=t{chromosome}\n'
                         f'{chromosome}\ttest\texon\t100\t200\t.\t-\t.\tParent=t{chromosome}\n')

    def complete(self, root, index, chromosome, content=None):
        path = export.partition(root, index)
        path.write_text(self.gff(chromosome) if content is None else content)
        export.save(path.with_suffix('.done.json'), dict(status='COMPLETE', **export.inspect_gff(path, chromosome)))
        return path

    def test_submit_array_and_afterok_merge_with_paths_and_no_credentials(self):
        output = self.root/'new output'
        calls = []
        def fake_run(command, **kwargs):
            calls.append(command)
            return subprocess.CompletedProcess(command, 0, f'{123+len(calls)-1};cluster\n', '')
        with patch.object(export.subprocess, 'run', side_effect=fake_run), contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(export.main(['submit', '--db-secrets', str(self.secrets), '--output-dir', str(output),
                                          '--chromosomes', '2', '1', 'Y', '--max-concurrent', '2',
                                          '--partition', 'datamove', '--account', 'test-account']), 0)
        self.assertEqual(len(calls), 2)
        self.assertEqual(calls[0][calls[0].index('--array')+1], '0-2%2')
        self.assertIn('afterok:123', calls[1])
        self.assertIn('--kill-on-invalid-dep=yes', calls[1])
        self.assertIn('datamove', calls[0]);self.assertIn('test-account', calls[1])
        self.assertIn("'"+str(output.resolve()/'manifest.json')+"'", calls[0][-1])
        jobs = json.loads((output/'jobs.json').read_text())
        self.assertEqual(jobs['export_array_job_id'], '123')
        self.assertEqual(jobs['merge_job_id'], '124')
        self.assertNotIn('PRIVATE_PASSWORD', json.dumps(calls)+(output/'manifest.json').read_text())
        self.assertEqual(json.loads((output/'manifest.json').read_text())['chromosomes'], ['2', '1', 'Y'])

    def test_export_and_merge_preserve_order_and_empty_partition(self):
        root, manifest = self.manifest()
        def fake_export(command, **kwargs):
            chrom = command[command.index('--chromosome')+1]
            self.assertIn('--vega', command)
            Path(command[command.index('--output')+1]).write_text(self.gff(chrom, chrom != 'Y'))
            return subprocess.CompletedProcess(command, 0)
        with patch.object(export.subprocess, 'run', side_effect=fake_export), contextlib.redirect_stdout(io.StringIO()):
            for index in range(3):
                with patch.dict(export.os.environ, {'SLURM_ARRAY_TASK_ID':str(index)}):
                    self.assertEqual(export.main(['export', '--manifest', str(manifest)]), 0)
            self.assertEqual(export.main(['merge', '--manifest', str(manifest)]), 0)
        text = (root/'annotation.gff3').read_text()
        expected = '##gff-version 3\n' + ''.join(f'##sequence-region {c} 1 1000\n' for c in ('2', '1', 'Y'))
        expected += '\n'.join(self.gff('2').splitlines()[2:])+'\n'
        expected += '\n'.join(self.gff('1').splitlines()[2:])+'\n'
        self.assertEqual(text, expected)
        self.assertEqual(text.count('##gff-version'), 1)
        summary = json.loads((root/'merge_summary.json').read_text())
        self.assertEqual(summary['features'], 8)
        self.assertEqual(summary['transcripts'], 2)

    def test_missing_or_changed_partition_cannot_publish_merge(self):
        root, manifest = self.manifest(('1', '2'))
        self.complete(root, 0, '1')
        with self.assertRaisesRegex(ValueError, 'Missing completed export'):
            export.merge(manifest)
        self.assertFalse((root/'annotation.gff3').exists())
        second = self.complete(root, 1, '2')
        second.write_text(second.read_text().replace('ID=t2', 'ID=changed'))
        with self.assertRaisesRegex(ValueError, 'changed'):
            export.merge(manifest)
        self.assertFalse((root/'annotation.gff3').exists())

    def test_real_exporter_fixture_round_trip_preserves_phases_and_multiplicity(self):
        root, manifest = self.manifest(('1', 'Y'))
        fixture = self.root/'fixture.gff3'
        body = '\n'.join(self.gff('1').splitlines()[2:])+'\n'
        body += '1\ttest\tCDS\t301\t360\t.\t-\t2\tParent=t1;protein_id=p1.1\n'
        body += '1\ttest\texon\t100\t200\t.\t-\t.\tParent=t1\n'
        body = body.replace('ID=t1;Parent=g1', 'ID=t1;Parent=g1;gene_id=g1;transcript_id=t1')
        body = body.replace('Parent=t1', 'Parent=t1;gene_id=g1;transcript_id=t1')
        # Y exists in the fixture but its only feature is filtered by source.
        fixture.write_text('##gff-version 3\n'+body+'Y\texcluded\tgene\t1\t20\t.\t+\t.\tID=empty\n')
        real_run = subprocess.run
        def fixture_export(command, **kwargs):
            chromosome = command[command.index('--chromosome')+1]
            output = command[command.index('--output')+1]
            return real_run([sys.executable, '-B', str(ROOT/'bin/gxf_dump.py'),
                             '--fixture-gff', str(fixture), '--chromosome', chromosome,
                             '--source', 'test', '--format', 'gff3', '--output', output],
                            check=True, capture_output=True, text=True)
        with patch.object(export.subprocess, 'run', side_effect=fixture_export), contextlib.redirect_stdout(io.StringIO()):
            export.export_task(manifest, 0)
            export.export_task(manifest, 1)
            export.merge(manifest)
        exported_body = '\n'.join(export.partition(root, 0).read_text().splitlines()[1:])+'\n'
        merged = (root/'annotation.gff3').read_text()
        self.assertEqual(merged, '##gff-version 3\n'+exported_body)
        self.assertIn('\tCDS\t301\t360\t.\t-\t2\t', merged)
        self.assertEqual(merged.count('\texon\t100\t200\t'), 2)
        self.assertEqual(json.loads((root/'merge_summary.json').read_text())['features'], 6)

    def test_bad_export_does_not_complete_or_replace_inputs(self):
        root, manifest = self.manifest(('1',))
        original = self.secrets.read_bytes()
        for mode in ('failure', 'wrong_chromosome', 'no_header', 'fasta', 'bad_interval'):
            def bad_export(command, **kwargs):
                if mode == 'failure':
                    raise subprocess.CalledProcessError(1, command)
                text = self.gff('2' if mode == 'wrong_chromosome' else '1')
                if mode == 'no_header':text = text.split('\n', 1)[1]
                if mode == 'fasta':text += '##FASTA\n>1\nA\n'
                if mode == 'bad_interval':text = text.replace('\t300\t400\t', '\t0\t400\t')
                Path(command[command.index('--output')+1]).write_text(text)
            with self.subTest(mode=mode), patch.object(export.subprocess, 'run', side_effect=bad_export):
                with self.assertRaises((ValueError, subprocess.CalledProcessError)):
                    export.export_task(manifest, 0)
            self.assertFalse(export.partition(root, 0).exists())
            self.assertEqual(list((root/'chromosomes').iterdir()), [])
        self.assertEqual(self.secrets.read_bytes(), original)

    def test_refuse_overwrites_and_invalid_array_indices(self):
        root, manifest = self.manifest(('1',))
        self.complete(root, 0, '1')
        with self.assertRaisesRegex(ValueError, 'already exists'):export.export_task(manifest, 0)
        with self.assertRaisesRegex(ValueError, 'outside'):export.export_task(manifest, 1)
        with contextlib.redirect_stdout(io.StringIO()):export.merge(manifest)
        original = (root/'annotation.gff3').read_bytes()
        with self.assertRaisesRegex(ValueError, 'already exists'):export.merge(manifest)
        self.assertEqual((root/'annotation.gff3').read_bytes(), original)

    def test_submission_errors_and_partial_submission_are_recorded(self):
        output = self.root/'submitted'
        responses = [subprocess.CompletedProcess([], 0, '321\n', ''), subprocess.CompletedProcess([], 1, '', 'invalid account')]
        with patch.object(export.subprocess, 'run', side_effect=responses), contextlib.redirect_stderr(io.StringIO()), contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(export.main(['submit', '--db-secrets', str(self.secrets), '--output-dir', str(output), '--chromosomes', '21']), 2)
        jobs = json.loads((output/'jobs.json').read_text())
        self.assertEqual(jobs['status'], 'ARRAY_SUBMITTED')
        self.assertEqual(jobs['export_array_job_id'], '321')
        for chromosomes in (['1', '1'], ['../1'], ['1,2']):
            with self.subTest(chromosomes=chromosomes), contextlib.redirect_stderr(io.StringIO()):
                self.assertEqual(export.main(['submit', '--db-secrets', str(self.secrets), '--output-dir', str(self.root/'bad'), '--chromosomes', *chromosomes]), 2)
        self.assertFalse((self.root/'bad').exists())


if __name__ == '__main__':
    unittest.main()
