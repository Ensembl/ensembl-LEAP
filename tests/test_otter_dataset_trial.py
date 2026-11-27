import argparse
import json
import os
from pathlib import Path
import shutil
import signal
import stat
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import test_database_upload_trial as fixtures

runner = fixtures.runner
ROOT = Path(__file__).resolve().parents[1]


class OtterDatasetTrialTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(); self.addCleanup(self.temp.cleanup)
        previous_umask = os.umask(0o077); os.umask(previous_umask)
        self.addCleanup(os.umask, previous_umask)
        self.root = Path(self.temp.name)
        self.source = self.root/'input.gff3'; self.source.write_text(fixtures.model('ENST1', 80, 390))
        self.args = argparse.Namespace(dataset='YOUR_OTTER_DATASET', db_secrets=None, dna_db_secrets=None,
            input=self.source, output=self.root/'trial', chromosomes=None, mode='both', perl='perl', leap_version='LEAP_test_run')
        attribute_patch=patch.object(runner.version_patch,'require_definition',return_value={'attrib_type_id':543,'code':'LEAP_version'})
        attribute_patch.start();self.addCleanup(attribute_patch.stop)
        history_patch=patch.object(runner.version_audit,'snapshot',side_effect=fixtures.history_snapshot)
        history_patch.start();self.addCleanup(history_patch.stop)
        self.annotation = dict(host='new-private-test-host', port=3306, user='test-private-user',
                               password='annotation-private-password', database='new-private-test-database', dialect='mysql')
        self.dna = dict(self.annotation, host='private-dna-host', database='private-dna-database', password='dna-private-password')
        self.snapshot = dict(connection=self.annotation, dna_connection=self.dna, read_only=False)
        self.commands, self.private_paths, self.observed_permissions = [], set(), []

    def resolve(self, command, **kwargs):
        self.assertIn('resolve_otter_dataset.pl', str(command[1]))
        self.assertEqual(command[-2:], ['--dataset', 'YOUR_OTTER_DATASET'])
        return subprocess.CompletedProcess(command, 0, json.dumps(self.snapshot), '')

    def execute(self, command, log, connections):
        command = [str(c) for c in command]; self.commands.append(command)
        Path(log).write_text('fixture\n')
        if '-c' in command:
            return 0
        flag = '--db-secrets' if '--db-secrets' in command else '-db_secrets'
        path = Path(command[command.index(flag)+1]); self.private_paths.add(path)
        self.assertEqual(json.loads(path.read_text()), self.annotation)
        self.observed_permissions.append((stat.S_IMODE(path.stat().st_mode), stat.S_IMODE(path.parent.stat().st_mode)))
        if '-dna_db_secrets' in command:
            dna_path = Path(command[command.index('-dna_db_secrets')+1]); self.private_paths.add(dna_path)
            self.assertEqual(json.loads(dna_path.read_text()), self.dna)
        for secret in (self.annotation['host'], self.annotation['password'], self.dna['password']):
            self.assertNotIn(secret, ' '.join(command))
        chromosome = command[command.index('--chromosome')+1] if '--chromosome' in command else command[command.index('-chr')+1]
        if '--output' in command:
            output = Path(command[command.index('--output')+1])
            data = fixtures.model('ENST1') if output.name == 'before.gff3' else fixtures.model('ENST1', 80, 390, version=2, leap_version='LEAP_test_run')
            output.write_text(data.replace('1\thavana', chromosome+'\thavana'))
        else:
            prefix = command[command.index('-out')+1]
            plan = fixtures.plan(); plan['chromosome'] = chromosome
            Path(prefix+'_plans.jsonl').write_text(json.dumps(plan)+'\n')
            Path(prefix+'_input_check.txt').write_text('transcript_id\tskipped_transcript\twarnings\nENST1\tno\tna\n')
        return 0

    def patches(self, execute=None):
        from contextlib import ExitStack
        stack = ExitStack()
        resolver = stack.enter_context(patch.object(runner.subprocess, 'run', side_effect=self.resolve))
        stack.enter_context(patch.object(runner, 'run_command', side_effect=execute or self.execute))
        stack.enter_context(patch.object(runner.importlib.util, 'find_spec', return_value=True))
        return stack, resolver

    def assert_clean(self):
        self.assertTrue(self.private_paths)
        for path in self.private_paths:
            self.assertFalse(path.exists())
            self.assertFalse(path.parent.exists())
        for path in self.args.output.rglob('*'):
            if path.is_file() and path.suffix != '.gz':
                text = path.read_text()
                self.assertNotIn(self.annotation['password'], text)
                self.assertNotIn(self.dna['password'], text)
                for private in self.private_paths:
                    self.assertNotIn(str(private), text)

    def test_dataset_snapshot_used_for_all_uploads_and_exports_then_removed(self):
        stack, resolver = self.patches()
        with stack:
            self.assertEqual(runner.trial(self.args), 0)
        self.assertEqual(resolver.call_count, 1)
        annotation_paths = {c[c.index('--db-secrets')+1] if '--db-secrets' in c else c[c.index('-db_secrets')+1]
                            for c in self.commands if '-c' not in c}
        self.assertEqual(len(annotation_paths), 1)
        self.assertTrue(all(p == (0o600, 0o700) for p in self.observed_permissions))
        manifest = json.loads((self.args.output/'summary.json').read_text())
        self.assertEqual(manifest['dataset'], 'YOUR_OTTER_DATASET')
        self.assertEqual(manifest['connection_source'], 'otter_dataset')
        self.assertNotIn('secrets_file', manifest)
        self.assertTrue((self.args.output/'updated_database.gff3.gz').is_file())
        self.assert_clean()

    def test_each_chromosome_completes_dry_run_upload_and_checks_in_order(self):
        self.source.write_text(self.source.read_text()+self.source.read_text().replace('1\thavana', '2\thavana'))
        def execute(command,log,connections):
            if '--output' in command and command[command.index('--chromosome')+1]=='2':
                self.assertTrue((self.args.output/'1/comparison.csv').exists())
                self.assertTrue((self.args.output/'1/attribute_history_comparison.csv').exists())
                summary=json.loads((self.args.output/'summary.json').read_text())
                self.assertEqual(summary['partitions'][0]['status'],'PASS')
            return self.execute(command,log,connections)
        stack, _ = self.patches(execute)
        with stack:
            self.assertEqual(runner.trial(self.args), 0)
        dry_runs = [i for i, c in enumerate(self.commands) if '-dry_run' in c]
        writes = [i for i, c in enumerate(self.commands) if '-write' in c]
        self.assertEqual(len(dry_runs), 2); self.assertEqual(len(writes), 2)
        self.assertLess(dry_runs[0],writes[0])
        self.assertLess(writes[0],dry_runs[1])
        self.assertLess(dry_runs[1],writes[1])
        self.assert_clean()

    def test_later_chromosome_bad_dry_run_keeps_previous_success_and_stops(self):
        source=self.source.read_text()
        self.source.write_text(source+source.replace('1\thavana','2\thavana')+source.replace('1\thavana','3\thavana'))
        def bad(command, log, connections):
            code = self.execute(command, log, connections)
            if '-dry_run' in command and command[command.index('-chr')+1] == '2':
                prefix = str(command[command.index('-out')+1])
                Path(prefix+'_input_check.txt').write_text('transcript_id\tskipped_transcript\twarnings\nENST1\tyes\tunsafe\n')
            return code
        stack, _ = self.patches(bad)
        with stack, self.assertRaisesRegex(ValueError, 'preflight failed'):
            runner.trial(self.args)
        writes=[c[c.index('-chr')+1] for c in self.commands if '-write' in c]
        self.assertEqual(writes,['1'])
        self.assertFalse((self.args.output/'3').exists())
        summary=json.loads((self.args.output/'summary.json').read_text())
        self.assertEqual(summary['status'],'ERROR')
        self.assertEqual([p['status'] for p in summary['partitions']],['PASS','preflight_error'])
        self.assertFalse((self.args.output/'updated_database.gff3.gz').exists())
        self.assert_clean()

    def test_write_only_runs_each_chromosome_without_any_dry_run(self):
        self.args.mode='write'
        self.source.write_text(self.source.read_text()+self.source.read_text().replace('1\thavana','2\thavana'))
        stack, _=self.patches()
        with stack:
            self.assertEqual(runner.trial(self.args),0)
        self.assertFalse(any('-dry_run' in c for c in self.commands))
        self.assertEqual([c[c.index('-chr')+1] for c in self.commands if '-write' in c],['1','2'])
        self.assert_clean()

    def test_dry_run_only_never_uploads_any_chromosome(self):
        self.args.mode='dry-run'
        self.source.write_text(self.source.read_text()+self.source.read_text().replace('1\thavana','2\thavana'))
        stack, _=self.patches()
        with stack:
            self.assertEqual(runner.trial(self.args),0)
        self.assertFalse(any('-write' in c for c in self.commands))
        self.assertEqual(sum('-dry_run' in c for c in self.commands),2)
        self.assertFalse((self.args.output/'updated_database.gff3.gz').exists())
        self.assertEqual(json.loads((self.args.output/'summary.json').read_text())['status'],'dry_run_pass')
        self.assert_clean()

    def test_upload_export_annotation_or_history_failure_stops_before_next_chromosome(self):
        self.source.write_text(self.source.read_text()+self.source.read_text().replace('1\thavana','2\thavana'))
        for failure in ('upload','export','annotation','history'):
            self.args.output=self.root/failure;self.commands=[]
            def execute(command,log,connections):
                code=self.execute(command,log,connections)
                if failure=='upload' and '-write' in command:return 1
                if '--output' in command:
                    path=Path(command[command.index('--output')+1])
                    if path.name=='after.gff3':
                        if failure=='export':return 1
                        if failure=='annotation':path.write_text(fixtures.model('ENST1'))
                return code
            def snapshot(connection,identifiers,attribute_id,output):
                records=fixtures.history_snapshot(connection,identifiers,attribute_id,output)
                if failure=='history' and Path(output).name=='attribute_history_after.json':
                    records['2']['leap_versions']=[]
                    Path(output).write_text(json.dumps(records)+'\n')
                return records
            stack, _=self.patches(execute)
            with self.subTest(failure=failure),stack,patch.object(runner.version_audit,'snapshot',side_effect=snapshot):
                self.assertEqual(runner.trial(self.args),1)
            self.assertFalse((self.args.output/'2').exists())
            self.assertTrue((self.args.output/'1/after.gff3').exists())
            self.assertEqual(json.loads((self.args.output/'summary.json').read_text())['status'],'FAIL')
            self.assert_clean()

    def test_readonly_write_rejected_but_readonly_dry_run_allowed(self):
        self.snapshot['read_only'] = True
        for mode in ('write','both'):
            self.args.mode=mode
            stack, _ = self.patches()
            with stack, self.assertRaisesRegex(ValueError, 'read-only'):
                runner.trial(self.args)
        self.assertEqual(self.commands, [])
        self.assertFalse(self.args.output.exists())
        self.args.mode = 'dry-run'
        stack, _ = self.patches()
        with stack:
            self.assertEqual(runner.trial(self.args), 0)
        self.assertFalse(any('-write' in c for c in self.commands))
        self.assert_clean()

    def test_no_separate_dna_and_ambiguous_connection_options(self):
        self.snapshot['dna_connection'] = None
        stack, _ = self.patches()
        with stack:
            self.assertEqual(runner.trial(self.args), 0)
        self.assertFalse(any('-dna_db_secrets' in c for c in self.commands))
        self.assert_clean()
        self.args.output = self.root/'another'
        self.args.db_secrets = self.root/'old-server.json'
        with self.assertRaisesRegex(ValueError, 'exactly one'):
            runner.trial(self.args)
        self.args.db_secrets = None; self.args.dna_db_secrets = self.root/'other-dna.json'
        with self.assertRaisesRegex(ValueError, 'configured DNA'):
            runner.trial(self.args)

    def test_resolution_and_invalid_payload_fail_without_exposing_credentials(self):
        for result in (subprocess.CompletedProcess([], 2, 'annotation-private-password', 'annotation-private-password'),
                       subprocess.CompletedProcess([], 0, '{"annotation-private-password":', ''),
                       subprocess.CompletedProcess([], 0, json.dumps(dict(self.snapshot, connection=None)), '')):
            with patch.object(runner.subprocess, 'run', return_value=result):
                with self.assertRaises(ValueError) as error:
                    runner.trial(self.args)
            self.assertNotIn('annotation-private-password', str(error.exception))
        self.assertFalse(self.args.output.exists())

    def test_failure_and_interruption_remove_private_files(self):
        for exception in (ValueError('annotation-private-password'), KeyboardInterrupt()):
            self.args.output = self.root/('interrupt' if isinstance(exception, KeyboardInterrupt) else 'failure')
            def failed(command, log, connections):
                code = self.execute(command, log, connections)
                if '-dry_run' in command:
                    raise exception
                return code
            stack, _ = self.patches(failed)
            with stack, self.assertRaises(type(exception)):
                runner.trial(self.args)
            self.assert_clean()
            if isinstance(exception, KeyboardInterrupt):
                self.assertEqual(json.loads((self.args.output/'summary.json').read_text())['status'], 'INTERRUPTED')

    def test_sigterm_cleanup_and_exit_code(self):
        def terminated(command, log, connections):
            code = self.execute(command, log, connections)
            if '-dry_run' in command:
                signal.raise_signal(signal.SIGTERM)
            return code
        argv = ['run_leap_database_upload.py', '--dataset', 'YOUR_OTTER_DATASET', '--input', str(self.source),
                '--output', str(self.args.output), '--mode', 'both', '--leap-version', 'LEAP_test_run']
        original = signal.getsignal(signal.SIGTERM)
        stack, _ = self.patches(terminated)
        with stack, patch.object(sys, 'argv', argv):
            self.assertEqual(runner.main(), 130)
        self.assertEqual(signal.getsignal(signal.SIGTERM), original)
        self.assert_clean()


@unittest.skipUnless(shutil.which('perl'), 'requires Perl')
class DatasetResolverTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(); self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        defaults = self.root/'Bio/Otter/Lace/Defaults.pm'; defaults.parent.mkdir(parents=True)
        defaults.write_text('package Bio::Otter::Lace::Defaults; 1;\n')
        config = self.root/'Bio/Otter/Server/Config.pm';config.parent.mkdir(parents=True)
        config.write_text('''package Bio::Otter::Server::Config;
sub SpeciesDat {bless {}, 'MockSpecies'}
package MockSpecies;
sub dataset {
 my ($self,$name)=@_;
 die "private-password failed" if $name eq 'missing';
 warn "private-password diagnostic"; print "private-password noise";
 bless {name=>$name}, 'MockDataset';
}
package MockDataset;
sub HOST {'new-host'} sub PORT {3306} sub USER {'private-user'} sub PASS {'private-password'} sub DBNAME {'new-database'}
sub DNA_DBNAME {$_[0]{name} eq 'no_dna' ? undef : 'dna-database'}
sub DNA_HOST {'dna-host'} sub DNA_PORT {3307} sub DNA_USER {'dna-user'} sub DNA_PASS {'dna-password'}
sub READONLY {$_[0]{name} eq 'readonly'}
1;
''')

    def resolve(self, name):
        return subprocess.run(['perl','-I',str(self.root),str(ROOT/'tools/database/resolve_otter_dataset.pl'),
                               '--dataset',name], capture_output=True, text=True)

    def test_real_perl_resolver_uses_configured_fields_and_suppresses_diagnostics(self):
        result = self.resolve('YOUR_OTTER_DATASET')
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(result.stderr, '')
        data = json.loads(result.stdout)
        self.assertEqual(data['connection']['database'], 'new-database')
        self.assertEqual(data['connection']['password'], 'private-password')
        self.assertEqual(data['dna_connection']['port'], 3307)
        self.assertIs(data['read_only'], False)
        self.assertIsNone(json.loads(self.resolve('no_dna').stdout)['dna_connection'])
        self.assertIs(json.loads(self.resolve('readonly').stdout)['read_only'], True)

    def test_missing_dataset_error_does_not_relay_configuration_values(self):
        result = self.resolve('missing')
        self.assertEqual(result.returncode, 2)
        self.assertEqual(result.stdout, '')
        self.assertNotIn('private-password', result.stderr)


if __name__ == '__main__': unittest.main()
