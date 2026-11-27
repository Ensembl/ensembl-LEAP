"""Synthetic replay regression cases; no live database calls or uploads."""
import copy
import gzip
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import MagicMock, patch

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'tools/database'))
import replay_gene as replay
import database_support as support
import database_fixtures as data
from test_database_upload_trial import model


class ReplayTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory();self.addCleanup(self.temp.cleanup);self.root=Path(self.temp.name)

    def test_extracts_selected_gene_on_either_strand_and_gzip(self):
        for strand in ('+','-'):
            source=self.root/('input'+strand+'.gz')
            text=model('ENST1',80,390,strand=strand)
            with gzip.open(source,'wt') as out:out.write(text)
            selected=self.root/('selected'+strand+'.gff3')
            result=replay.extract_gene(source,selected,'ENSG1','1',1 if strand=='+' else -1)
            self.assertEqual(len(result['requests']),1)
            self.assertEqual(result['requests'][0]['version'],1)
            with self.assertRaisesRegex(ValueError,'chromosome'):
                replay.extract_gene(source,self.root/'bad.gff3','ENSG1','2',1)

    @unittest.skipUnless(shutil.which('perl'),'requires Perl')
    def test_guard_and_locked_rollback_call_order(self):
        result=subprocess.run(['perl',str(ROOT/'tests/perl/test_replay_exon_guard.t'),
            str(ROOT/'assets/upload_support/LeapExonLocationGuard.pm'),str(ROOT/'tools/database/replay_gene_worker.pl')],capture_output=True,text=True)
        self.assertEqual(result.returncode,0,result.stdout+result.stderr)

    @unittest.skipUnless(shutil.which('perl'),'requires Perl')
    def test_worker_compiles_with_installed_api_stubs(self):
        for module,code in {'Bio::Vega::AnnotationBroker':'sub fetch_new_stable_ids_or_prefetch_latest_db_components {}',
            'Bio::Otter::Lace::Defaults':'','Bio::Vega::SliceLockBroker':''}.items():
            p=self.root.joinpath(*module.split('::')).with_suffix('.pm');p.parent.mkdir(parents=True,exist_ok=True)
            p.write_text('package '+module+'; sub import {} '+code+' 1;')
        r=subprocess.run(['perl','-I',str(self.root),'-c',str(ROOT/'tools/database/replay_gene_worker.pl')],capture_output=True,text=True)
        self.assertEqual(r.returncode,0,r.stderr)

    def workflow(self,mode='dry',fail=None,bad_after=False,verify=False,unsafe_plan=False,same_database=False,bad_reference=False):
        output=self.root/'apply';source=self.root/'input.gff3';source.write_text(model('ENST1',80,390))
        target=self.root/'target.json';reference=self.root/'reference.json'
        for p,name in ((target,'target_copy'),(reference,'reference_copy')):
            p.write_text(json.dumps(dict(host='example.invalid',port=3306,user='example',password='dummy-secret',database=name)))
        baseline=data.gene();prior=data.gene(gene_id=20,current=1,version=4,transcript_id=200,transcript_version=2,start=80,end=390)
        final=data.gene(gene_id=30,current=1,version=3,transcript_id=300,start=80,end=390)
        final['attrib_type']=[dict(attrib_type_id=5,code='remark'),dict(attrib_type_id=9,code='LEAP_version')]
        final['transcript_attrib']=[dict(transcript_id=300,attrib_type_id=5,value=v) for v in ('LEAP_5','LEAP_3')]+[dict(transcript_id=300,attrib_type_id=9,value='RUN_demo')]
        state={'phase':'before'};calls=[]
        plan=dict(action='update_transcript',target_id='ENST1',start=80,end=390,original_start=100,original_end=350,
            source_ids=['ENST1'],canonical=0,gene_id='ENSG1',chromosome='1',mane_source_ids=[],leap_version='RUN_demo')
        class Store:
            def __init__(self,connection,database,folder,label='target'):self.label=label;self.database=database
            def identity(self):return dict(server_host='instance',server_port=3306,server_id=1,database_name='same' if same_database else self.database)
            def schema(self):return {}
            def select(self,table,where,params=()):
                if table=='attrib_type':return [dict(attrib_type_id=9,code='LEAP_version',name='LEAP run')]
                if table=='seq_region':return [{'name':'1','length':1000,'coord_system_id':1}]
                if table=='coord_system':return [{'name':'chromosome','version':'ExampleAssembly','rank':1}]
                if table=='gene':
                    if 'stable_id' in where:
                        if self.label=='reference':return copy.deepcopy(data.reference()['gene'])
                        return copy.deepcopy((prior if state['phase']=='before' else baseline if state['phase']=='rolled' else final)['gene'])
                    if params==(20,):return [] if state['phase']=='done' else copy.deepcopy(prior['gene'])
                return []
        def whole(store,identifier):
            if store.label=='reference':
                d=data.reference()
                if bad_reference:d['exon'][0]['seq_region_start']=90
                return d
            if identifier==10:
                d=copy.deepcopy(baseline);d['gene'][0]['is_current']=int(state['phase']=='rolled');d['transcript'][0]['is_current']=int(state['phase']=='rolled');return d
            return copy.deepcopy(prior if identifier==20 else final)
        def command(argv,log,connections,binary_output=None):
            name=Path(log).name;calls.append(name)
            if fail==name:raise ValueError('Injected failure')
            Path(log).write_text('Mock command')
            if binary_output:
                self.assertIn('--max-allowed-packet=1G',argv)
                Path(binary_output).write_text('target_copy\n'+'x'*2000+'\n-- Dump completed on test\n');return
            if name=='runtime.log':
                destination=Path(argv[argv.index('--output')+1])
                scheduled=copy.deepcopy(plan)
                if unsafe_plan:scheduled['start']=120
                destination.write_text(json.dumps(dict(status='INSPECT_PASS_NO_WRITES',target_identity=Store(None,'target_copy',None).identity(),plans=[scheduled],
                    uploader_sha256=replay.hashlib.sha256((ROOT/'assets/update_LEAPed_annotation.pl').read_bytes()).hexdigest())))
            elif name=='rollback.log':state['phase']='rolled'
            elif name=='replay.log':
                state['phase']='done';(output/'replay_plans.jsonl').write_text(json.dumps(plan)+'\n')
            elif name in ('reference.log','before.log','rolled_back.log','after.log'):
                destination=Path(argv[argv.index('--output')+1])
                if name in ('reference.log','rolled_back.log'):text=model('ENST1')
                elif name=='before.log':text=model('ENST1',80,390,version=2,leap_version='RUN_demo')
                else:text=model('ENST1',80,390,leap_version='RUN_demo')
                if bad_after and name=='after.log':text=text.replace('\tCDS\t120\t150','\tCDS\t121\t150')
                destination.write_text(text)
        argv=['replay_gene.py','--db-secrets',str(target),'--reference-db-secrets',str(reference),'--gene','ENSG1',
            '--baseline-gene-id','10','--reference-gene-id','10','--input',str(source),'--leap-version','RUN_demo','--output',str(output)]
        if mode=='apply':argv+=['--apply']
        with patch.object(support,'connect',return_value=MagicMock()),patch.object(support,'Store',Store), \
             patch.object(support,'whole_gene',side_effect=whole),patch.object(support,'history',side_effect=lambda *args:data.history()), \
             patch.object(support,'outside_rows',return_value={'outside':'unchanged'}), \
             patch.object(replay,'require_permissions'),patch.object(replay,'run_command',side_effect=command):
            with patch.object(sys,'argv',argv):code=replay.main()
            if verify and code==0:
                previous=list(calls);calls.clear();output2=self.root/'verified'
                argv=['replay_gene.py','--db-secrets',str(target),'--reference-db-secrets',str(reference),
                    '--verify-only',str(output),'--output',str(output2)]
                with patch.object(sys,'argv',argv):code=replay.main()
                output=output2
        return code,calls,json.loads((output/'result.json').read_text())

    def test_dry_run_never_dumps_rolls_back_or_uploads(self):
        code,calls,result=self.workflow()
        self.assertEqual(code,0)
        self.assertEqual(calls,['reference.log','runtime.log'])
        self.assertEqual(result['status'],'DRY_RUN_PASS_NO_WRITES')

    def test_apply_dynamic_counts_normal_otter_versions_and_history(self):
        code,calls,result=self.workflow('apply')
        self.assertEqual(code,0)
        self.assertEqual(calls,['reference.log','runtime.log','recovery_dump.log','before.log','rollback.log','rolled_back.log','replay.log','after.log'])
        self.assertEqual(result['current_models'],1)
        self.assertEqual(result['gene_version'],3)

    def test_dump_failure_stops_before_mutation(self):
        code,calls,result=self.workflow('apply',fail='recovery_dump.log')
        self.assertEqual(code,2);self.assertNotIn('rollback.log',calls)
        self.assertEqual(result['last_phase'],'RECOVERY_DUMP_STARTING')

    def test_post_replay_failure_retains_dump_and_saved_state(self):
        code,calls,result=self.workflow('apply',bad_after=True)
        self.assertEqual(code,2)
        self.assertEqual(result['last_phase'],'REPLAY_STARTING')
        self.assertTrue((self.root/'apply/recovery_full_database.sql').is_file())

    def test_verify_only_has_no_inspection_dump_rollback_or_upload(self):
        code,calls,result=self.workflow('apply',verify=True)
        self.assertEqual(code,0);self.assertEqual(calls,['after.log'])
        self.assertFalse(result['database_writes_in_this_invocation'])

    def test_same_database_rejected_before_inspection_or_writes(self):
        code,calls,result=self.workflow('apply',same_database=True)
        self.assertEqual(code,2);self.assertFalse(calls)

    def test_reference_mismatch_stops_before_any_child_command(self):
        code,calls,result=self.workflow('apply',bad_reference=True)
        self.assertEqual(code,2);self.assertFalse(calls)

    def test_unsafe_inspected_plan_is_independently_rejected(self):
        code,calls,result=self.workflow('apply',unsafe_plan=True)
        self.assertEqual(code,2);self.assertEqual(calls,['reference.log','runtime.log'])


if __name__=='__main__':unittest.main()
