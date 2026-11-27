import argparse
import importlib.util
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'tools/database'))
import check_uploaded_leap_annotation as check
import run_leap_database_upload as runner


def model(identifier, start=100, end=350, strand='+', tags='', version=1, leap_version=None):
    tid, gid = identifier+'.'+str(version), 'ENSG1.1'
    attrs = 'gene_id='+gid+';transcript_id='+tid+';transcript_type=protein_coding'
    def record(kind, a, b, phase='.', extra=''):
        return '\t'.join(['1','havana',kind,str(a),str(b),'.',strand,phase,attrs+extra])+'\n'
    result = record('transcript',start,end,extra=';tag='+tags+(';LEAP_version='+leap_version if leap_version else ''))
    for rank,(a,b) in enumerate([(start,150),(300,end)],1):
        result += record('exon',a,b,extra=';exon_number='+str(rank))
    result += record('CDS',120,150,'0')+record('CDS',300,320,'2')
    low,high = ('five_prime_UTR','three_prime_UTR') if strand=='+' else ('three_prime_UTR','five_prime_UTR')
    return result+record(low,start,119)+record(high,321,end)


def plan(target='ENST1', sources=None, start=80, end=390, action='update_transcript', canonical=False):
    return dict(chromosome='1',gene_id='ENSG1',target_id=target,source_ids=sources or ['ENST1'],
        start=start,end=end,original_start=100,original_end=350,action=action,
        mane_source_ids=sources or ['ENST1'] if canonical else [],canonical=canonical,
        leap_version=None if action=='already_covered' else 'LEAP_test_run', previous_leap_versions=[])


def history_snapshot(connection, identifiers, attribute_id, output):
    old = dict(transcript_id=1,stable_id='ENST1',version=1,is_current=1,current_gene=1,
               start=100,end=350,leap_versions=[])
    records = {'1':old}
    if Path(output).name == 'attribute_history_after.json':
        old['is_current']=0;old['current_gene']=0
        records['2']=dict(old,transcript_id=2,version=2,is_current=1,current_gene=1,
                          start=80,end=390,leap_versions=['LEAP_test_run'])
    Path(output).write_text(json.dumps(records)+'\n')
    return records


class UploadedAnnotationTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory();self.addCleanup(self.temp.cleanup)
        self.root=Path(self.temp.name)

    def compare(self,before,requested,after,plans):
        paths=[]
        for filename,content in [('before.gff3',before),('requested.gff3',requested),('after.gff3',after),
                                 ('plans.jsonl',''.join(json.dumps(p)+'\n' for p in plans))]:
            path=self.root/filename;path.write_text(content);paths.append(path)
        return check.compare(*paths,self.root/'report.csv')

    def test_normal_extensions_both_strands_and_version_increments(self):
        for strand in ('+','-'):
            with self.subTest(strand=strand):
                result=self.compare(model('ENST1',strand=strand),model('ENST1',80,390,strand),
                                    model('ENST1',80,390,strand,version=2,leap_version='LEAP_test_run'),[plan()])
                self.assertEqual(result['counts'],{'PASS':1})

    def test_string_coordinates_from_perl_plans_pass_preflight_and_comparison(self):
        for strand in ('+', '-'):
            with self.subTest(strand=strand):
                p=plan()
                for field in ('start','end','original_start','original_end'):
                    p[field]=str(p[field])
                result=self.compare(model('ENST1',strand=strand),model('ENST1',80,390,strand),
                                    model('ENST1',80,390,strand,version=2,leap_version='LEAP_test_run'),[p])
                self.assertEqual(result['counts'],{'PASS':1})
                input_check=self.root/'input_check.txt'
                input_check.write_text('transcript_id\tskipped_transcript\twarnings\nENST1\tno\tna\n')
                self.assertEqual(runner.preflight_partition(self.root/'before.gff3',self.root/'requested.gff3',
                    self.root/'plans.jsonl',input_check,'LEAP_test_run'),([],1))

    def test_malformed_plan_coordinates_are_rejected(self):
        invalid=[dict(start=x) for x in (True,80.0,80.5,None,[],{},'80.0','1e2',' 80',0,-1)]
        invalid += [dict(start=400,end=390),dict(original_start=400,original_end=350)]
        for fields in invalid:
            with self.subTest(fields=fields):
                p=plan();p.update(fields)
                path=self.root/'plans.jsonl';path.write_text(json.dumps(p)+'\n')
                with self.assertRaisesRegex(ValueError,'malformed'):
                    check.load_plans(path)

    def test_numeric_strings_do_not_hide_unsafe_plans(self):
        self.compare(model('ENST1'),model('ENST1',80,390),model('ENST1'),[])
        input_check=self.root/'input_check.txt'
        input_check.write_text('transcript_id\tskipped_transcript\twarnings\nENST1\tno\tna\n')
        for fields in (dict(start='79',end='390'),dict(start='80',end='390',action='already_covered')):
            with self.subTest(fields=fields):
                p=plan();p.update(fields)
                path=self.root/'plans.jsonl';path.write_text(json.dumps(p)+'\n')
                problems,_=runner.preflight_partition(self.root/'before.gff3',self.root/'requested.gff3',
                    path,input_check,'LEAP_test_run')
                self.assertTrue(any('Unsafe target' in message for message in problems))

    def test_mane_existing_canonical_union_and_original_preservation(self):
        mane=model('ENST1',tags='MANE_Select')
        before=mane+model('ENST2',90,370,tags='Ensembl_canonical_extended')
        requested=model('ENST1',80,350,tags='MANE_Select')+model('ENST2',90,390,tags='Ensembl_canonical_extended')
        after=mane+model('ENST2',80,390,tags='Ensembl_canonical_extended',version=2,leap_version='LEAP_test_run')
        p=plan('ENST2',['ENST1','ENST2'],action='update_canonical_extended',canonical=True)
        p['mane_source_ids']=['ENST1']
        result=self.compare(before,requested,after,[p])
        self.assertEqual(result['counts'],{'PASS':1,'UNCHANGED':1})
        result=self.compare(before,requested,after.replace('MANE_Select','MANE_Plus_Clinical'),[p])
        self.assertGreater(result['counts'].get('FAIL',0),0)

    def test_new_canonical_copy_assigned_id_and_no_duplicate_creation(self):
        before=model('ENST1',tags='MANE_Select')
        requested=model('ENST1',80,390,tags='MANE_Select')
        after=before+model('ENST999',80,390,tags='Ensembl_canonical_extended',leap_version='LEAP_test_run')
        p=plan('new_copy_of_ENST1',['ENST1'],action='create_canonical_extended',canonical=True)
        self.assertEqual(self.compare(before,requested,after,[p])['counts'],{'PASS':1,'UNCHANGED':1})
        result=self.compare(before,requested,after+model('ENST998',80,390,tags='Ensembl_canonical_extended'),[p])
        self.assertGreater(result['counts'].get('FAIL',0),0)

    def test_already_covered_does_not_shorten_existing_model(self):
        before=model('ENST1',tags='MANE_Select')+model('ENST2',70,400,tags='Ensembl_canonical_extended')
        requested=model('ENST1',80,390,tags='MANE_Select')
        p=plan('ENST2',['ENST1'],70,400,action='already_covered',canonical=True)
        self.assertEqual(self.compare(before,requested,before,[p])['counts'],{'PASS':1,'UNCHANGED':1})

    def test_missing_added_unplanned_models_phase_and_utr_damage_fail(self):
        base,desired=model('ENST1'),model('ENST1',80,390,leap_version='LEAP_test_run')
        for after in ('',desired+model('ENST9'),desired.replace('\tCDS\t300\t320\t.\t+\t2\t','\tCDS\t300\t320\t.\t+\t1\t'),
                      desired.replace('\tfive_prime_UTR\t80\t119','\tfive_prime_UTR\t81\t119')):
            result=self.compare(base,desired,after,[plan()])
            self.assertGreater(result['counts'].get('FAIL',0),0)
        self.assertGreater(self.compare(base,desired,base,[])['counts'].get('FAIL',0),0)

    def test_input_errors_and_overwrite_protection(self):
        self.compare(model('ENST1'),model('ENST1'),model('ENST1'),[])
        with self.assertRaisesRegex(ValueError,'overwrite'):
            check.compare(self.root/'before.gff3',self.root/'requested.gff3',self.root/'after.gff3',self.root/'plans.jsonl',self.root/'before.gff3')
        (self.root/'bad.gff3').write_text(model('ENST1')+model('ENST1'))
        with self.assertRaisesRegex(ValueError,'duplicate'):
            check.read_models(self.root/'bad.gff3')

    def test_gzip_and_projected_y_par_are_reported_separately(self):
        import gzip
        source=self.root/'input.gff3.gz'
        projected=model('ENST1').replace('1\thavana','Y\thavana').replace('transcript_id=ENST1.1','ID=ENST1.1_PAR_Y;transcript_id=ENST1.1')
        with gzip.open(source,'wt') as f:f.write(projected)
        models,excluded=check.read_models(source)
        self.assertEqual(models,{})
        self.assertGreater(excluded['projected_PAR_Y_records'],0)


class UploadRunnerTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory();self.addCleanup(self.temp.cleanup)
        self.root=Path(self.temp.name)
        self.secrets=self.root/'private.json'
        self.secrets.write_text(json.dumps(dict(host='private-host',port=3306,user='private-user',password='private-password',database='private-database')))
        self.input=self.root/'input.gff3';self.input.write_text(model('ENST1',80,390))
        self.args=argparse.Namespace(db_secrets=self.secrets,dna_db_secrets=None,input=self.input,output=self.root/'trial',mode='both',chromosomes=None,perl='perl')
        self.args.leap_version='LEAP_test_run'
        self.attribute_patch=patch.object(runner.version_patch,'require_definition',return_value={'attrib_type_id':543,'code':'LEAP_version'})
        self.attribute_patch.start();self.addCleanup(self.attribute_patch.stop)
        self.history_patch=patch.object(runner.version_audit,'snapshot',side_effect=history_snapshot)
        self.history_patch.start();self.addCleanup(self.history_patch.stop)
        self.commands=[]

    def fake(self,command,log,connections):
        self.commands.append(list(map(str,command)));Path(log).write_text('fixture\n')
        if '-c' in command:return 0
        if '--output' in command:
            output=Path(command[command.index('--output')+1])
            output.write_text(model('ENST1') if output.name=='before.gff3' else model('ENST1',80,390,version=2,leap_version='LEAP_test_run'))
        elif '-out' in command:
            prefix=str(command[command.index('-out')+1])
            Path(prefix+'_plans.jsonl').write_text(json.dumps(plan())+'\n')
            Path(prefix+'_input_check.txt').write_text('transcript_id\tskipped_transcript\twarnings\nENST1\tno\tna\n')
        return 0

    def test_complete_trial_and_dry_run_perform_expected_actions(self):
        original=self.input.read_bytes()
        with patch.object(runner,'run_command',side_effect=self.fake),patch.object(runner.importlib.util,'find_spec',return_value=True):
            self.assertEqual(runner.trial(self.args),0)
        summary=json.loads((self.args.output/'summary.json').read_text())
        self.assertEqual(summary['status'],'PASS')
        self.assertEqual(self.input.read_bytes(),original)
        self.assertTrue((self.args.output/'1/comparison.csv').is_file())
        self.assertLess(next(i for i,c in enumerate(self.commands) if '-dry_run' in c),next(i for i,c in enumerate(self.commands) if '-write' in c))
        self.commands=[];self.args.output=self.root/'dry';self.args.mode='dry-run'
        with patch.object(runner,'run_command',side_effect=self.fake),patch.object(runner.importlib.util,'find_spec',return_value=True):
            self.assertEqual(runner.trial(self.args),0)
        self.assertFalse(any('-write' in c for c in self.commands))

    def test_bad_preflight_stops_before_any_write(self):
        def bad(command,log,connections):
            code=self.fake(command,log,connections)
            if '-dry_run' in command:
                prefix=str(command[command.index('-out')+1])
                Path(prefix+'_input_check.txt').write_text('transcript_id\tskipped_transcript\twarnings\nENST1\tyes\tmissing_LEAP_tag\n')
            return code
        with patch.object(runner,'run_command',side_effect=bad),patch.object(runner.importlib.util,'find_spec',return_value=True):
            with self.assertRaisesRegex(ValueError,'preflight failed'):
                runner.trial(self.args)
        self.assertFalse(any('-write' in c for c in self.commands))
        self.assertEqual(json.loads((self.args.output/'summary.json').read_text())['status'],'ERROR')

    def test_write_trial_accepts_otter_retaining_the_numeric_version(self):
        def same_version_command(command,log,connections):
            code=self.fake(command,log,connections)
            if '--output' in command:
                destination=Path(command[command.index('--output')+1])
                if destination.name=='after.gff3':
                    destination.write_text(model('ENST1',80,390,version=1,leap_version='LEAP_test_run'))
            return code
        def same_version_snapshot(connection,identifiers,attribute_id,output):
            records=history_snapshot(connection,identifiers,attribute_id,output)
            if Path(output).name=='attribute_history_after.json':
                records['2']['version']=1
                Path(output).write_text(json.dumps(records)+'\n')
            return records
        with patch.object(runner,'run_command',side_effect=same_version_command), \
             patch.object(runner.importlib.util,'find_spec',return_value=True), \
             patch.object(runner.version_audit,'snapshot',side_effect=same_version_snapshot):
            self.assertEqual(runner.trial(self.args),0)
        summary=json.loads((self.args.output/'summary.json').read_text())
        self.assertEqual(summary['status'],'PASS')
        self.assertNotIn('FAIL',summary['partitions'][0]['attribute_history']['counts'])

    def test_write_only_skips_simulation_but_exports_snapshots_and_compares(self):
        self.args.mode='write'
        with patch.object(runner,'run_command',side_effect=self.fake),patch.object(runner.importlib.util,'find_spec',return_value=True):
            self.assertEqual(runner.trial(self.args),0)
        self.assertFalse(any('-dry_run' in c for c in self.commands))
        self.assertEqual(sum('-write' in c for c in self.commands),1)
        folder=self.args.output/'1'
        for name in ('before.gff3','after.gff3','attribute_history_before.json',
                     'attribute_history_after.json','attribute_history_comparison.csv','comparison.csv'):
            self.assertTrue((folder/name).is_file(),name)
        self.assertFalse((folder/'dry_run_plans.jsonl').exists())
        summary=json.loads((self.args.output/'summary.json').read_text())
        self.assertEqual(summary['status'],'PASS')
        self.assertTrue(summary['partitions'][0]['dry_run_skipped'])

    def test_write_only_checks_input_compatibility_before_upload(self):
        self.args.mode='write'
        self.input.write_text(model('ENST1',101,390))
        with patch.object(runner,'run_command',side_effect=self.fake),patch.object(runner.importlib.util,'find_spec',return_value=True):
            with self.assertRaisesRegex(ValueError,'compatibility preflight'):
                runner.trial(self.args)
        self.assertFalse(any('-write' in c or '-dry_run' in c for c in self.commands))

    def test_write_only_still_fails_wrong_run_labels_and_uploader_warnings(self):
        self.args.mode='write'
        for problem in ('run','warning'):
            self.args.output=self.root/problem
            self.commands=[]
            def bad(command,log,connections):
                code=self.fake(command,log,connections)
                if '-write' in command:
                    prefix=str(command[command.index('-out')+1])
                    if problem=='run':
                        p=plan();p['leap_version']='WRONG_run'
                        Path(prefix+'_plans.jsonl').write_text(json.dumps(p)+'\n')
                    else:
                        Path(prefix+'_input_check.txt').write_text('transcript_id\tskipped_transcript\twarnings\nENST1\tyes\tunsafe\n')
                return code
            with self.subTest(problem=problem),patch.object(runner,'run_command',side_effect=bad), \
                 patch.object(runner.importlib.util,'find_spec',return_value=True):
                self.assertEqual(runner.trial(self.args),1)
            summary=json.loads((self.args.output/'summary.json').read_text())
            self.assertTrue(summary['partitions'][0]['upload_check_errors'])
            self.assertTrue((self.args.output/'1/after.gff3').exists())

    def test_write_only_captures_unlisted_canonical_targets_before_upload(self):
        self.args.mode='write'
        self.input.write_text(model('ENST1',80,390,tags='MANE_Select'))
        mane=model('ENST1',tags='MANE_Select')
        canonical=model('ENST2',90,370,tags='Ensembl_canonical_extended',leap_version='LEAP_old')
        unrelated=model('ENST3').replace('ENSG1.1','ENSG2.1')
        baseline=mane+canonical+unrelated
        after=mane+model('ENST2',80,390,tags='Ensembl_canonical_extended',leap_version='LEAP_test_run')+unrelated
        p=plan('ENST2',['ENST1'],action='update_canonical_extended',canonical=True)
        p.update(original_start=90,original_end=370)
        def execute(command,log,connections):
            code=self.fake(command,log,connections)
            if '--output' in command:
                path=Path(command[command.index('--output')+1])
                path.write_text(baseline if path.name=='before.gff3' else after)
            elif '-write' in command:
                prefix=str(command[command.index('-out')+1])
                Path(prefix+'_plans.jsonl').write_text(json.dumps(p)+'\n')
            return code
        def snapshot(connection,identifiers,attribute_id,output):
            self.assertEqual(set(identifiers),{'ENST1','ENST2'})
            records={
                '1':dict(transcript_id=1,stable_id='ENST1',version=1,is_current=1,current_gene=1,
                         start=100,end=350,leap_versions=[]),
                '2':dict(transcript_id=2,stable_id='ENST2',version=1,is_current=1,current_gene=1,
                         start=90,end=370,leap_versions=['LEAP_old'])}
            if Path(output).name=='attribute_history_after.json':
                records['2']['is_current']=0
                records['3']=dict(records['2'],transcript_id=3,is_current=1,start=80,end=390,leap_versions=['LEAP_test_run'])
            Path(output).write_text(json.dumps(records)+'\n')
            return records
        with patch.object(runner,'run_command',side_effect=execute), \
             patch.object(runner.importlib.util,'find_spec',return_value=True), \
             patch.object(runner.version_audit,'snapshot',side_effect=snapshot):
            self.assertEqual(runner.trial(self.args),0)
        self.assertFalse(any('-dry_run' in c for c in self.commands))

    def test_mane_classification_mismatch_stops_before_write(self):
        self.input.write_text(model('ENST1',80,390,tags='MANE_Select'))
        def wrong_mane(command,log,connections):
            code=self.fake(command,log,connections)
            if '--output' in command:
                destination=Path(command[command.index('--output')+1])
                destination.write_text(model('ENST1',tags='MANE_Select'))
            return code
        with patch.object(runner,'run_command',side_effect=wrong_mane),patch.object(runner.importlib.util,'find_spec',return_value=True):
            with self.assertRaisesRegex(ValueError,'preflight failed'):
                runner.trial(self.args)
        self.assertFalse(any('-write' in c for c in self.commands))
        self.assertIn('MANE classification',(self.args.output/'1/preflight_errors.txt').read_text())

    def test_failed_upload_still_exports_actual_database_state(self):
        def failed_write(command,log,connections):
            code=self.fake(command,log,connections)
            return 1 if '-write' in command else code
        with patch.object(runner,'run_command',side_effect=failed_write),patch.object(runner.importlib.util,'find_spec',return_value=True):
            self.assertEqual(runner.trial(self.args),1)
        self.assertTrue((self.args.output/'1/after.gff3').is_file())
        self.assertFalse((self.args.output/'updated_database.gff3.gz').exists())
        self.assertEqual(json.loads((self.args.output/'summary.json').read_text())['status'],'FAIL')

    def test_output_protection_and_credential_redaction(self):
        self.args.output.mkdir()
        with self.assertRaisesRegex(ValueError,'new output'):
            runner.trial(self.args)
        log=self.root/'redacted.log'
        code=runner.run_command([sys.executable,'-c','print("private-password private-host private-database")'],log,[runner.load_connection(self.secrets)])
        self.assertEqual(code,0)
        self.assertNotIn('private-',log.read_text())

    def test_missing_attribute_definition_blocks_before_dry_run_or_upload(self):
        with patch.object(runner,'run_command',side_effect=self.fake),patch.object(runner.importlib.util,'find_spec',return_value=True), \
             patch.object(runner.version_patch,'require_definition',side_effect=ValueError('Missing attrib_type code LEAP_version')):
            with self.assertRaisesRegex(ValueError,'Missing attrib_type'):
                runner.trial(self.args)
        self.assertFalse(any('-write' in c or '-dry_run' in c for c in self.commands))

    def test_run_identifier_is_required_and_passed_to_both_modes(self):
        self.args.leap_version=''
        with self.assertRaisesRegex(ValueError,'leap-version'):
            runner.trial(self.args)
        self.args.leap_version='LEAP_test_run'
        with patch.object(runner,'run_command',side_effect=self.fake),patch.object(runner.importlib.util,'find_spec',return_value=True):
            self.assertEqual(runner.trial(self.args),0)
        for c in self.commands:
            if '-dry_run' in c or '-write' in c:
                self.assertEqual(str(c[c.index('-leap_version')+1]),'LEAP_test_run')

    def test_cli_modes_and_default_do_not_confuse_write_with_simulation(self):
        for mode in (None,'dry-run','write','both'):
            output=self.root/('cli_'+str(mode))
            self.commands=[]
            argv=['run_leap_database_upload.py','--db-secrets',str(self.secrets),
                  '--input',str(self.input),'--output',str(output),'--leap-version','LEAP_test_run']
            if mode is not None:argv+=['--mode',mode]
            with self.subTest(mode=mode),patch.object(sys,'argv',argv), \
                 patch.object(runner,'run_command',side_effect=self.fake), \
                 patch.object(runner.importlib.util,'find_spec',return_value=True):
                self.assertEqual(runner.main(),0)
            self.assertEqual(any('-dry_run' in c for c in self.commands),mode in (None,'dry-run','both'))
            self.assertEqual(any('-write' in c for c in self.commands),mode in ('write','both'))

    def test_no_extension_write_only_preserves_existing_provenance(self):
        self.args.mode='write'
        unchanged=model('ENST1',leap_version='LEAP_old')
        self.input.write_text(unchanged)
        def execute(command,log,connections):
            code=self.fake(command,log,connections)
            if '--output' in command:
                Path(command[command.index('--output')+1]).write_text(unchanged)
            elif '-write' in command:
                Path(str(command[command.index('-out')+1])+'_plans.jsonl').write_text('')
            return code
        def snapshot(connection,identifiers,attribute_id,output):
            records={'1':dict(transcript_id=1,stable_id='ENST1',version=1,is_current=1,current_gene=1,
                              start=100,end=350,leap_versions=['LEAP_old'])}
            Path(output).write_text(json.dumps(records)+'\n')
            return records
        with patch.object(runner,'run_command',side_effect=execute), \
             patch.object(runner.importlib.util,'find_spec',return_value=True), \
             patch.object(runner.version_audit,'snapshot',side_effect=snapshot):
            self.assertEqual(runner.trial(self.args),0)
        summary=json.loads((self.args.output/'summary.json').read_text())
        self.assertEqual(summary['partitions'][0]['plans'],0)
        self.assertEqual(summary['partitions'][0]['attribute_history']['counts'],{'UNCHANGED':1})


if __name__=='__main__':unittest.main()
