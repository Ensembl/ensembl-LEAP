import copy
import csv
import importlib.util
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch
from contextlib import contextmanager

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'tools/database'))
import register_leap_version as migration
import audit_leap_run_attributes as audit
import test_database_upload_trial as fixtures


@unittest.skipUnless(importlib.util.find_spec('sqlalchemy'),'requires SQLAlchemy')
class AttributePatchTests(unittest.TestCase):
    def setUp(self):
        from sqlalchemy import create_engine
        self.db=create_engine('sqlite://').connect();self.addCleanup(self.db.close)
        self.db.exec_driver_sql('CREATE TABLE attrib_type (attrib_type_id INTEGER PRIMARY KEY AUTOINCREMENT, code TEXT UNIQUE COLLATE NOCASE, name TEXT, description TEXT)')
        self.db.exec_driver_sql('CREATE TABLE transcript_attrib (transcript_id INTEGER, attrib_type_id INTEGER, value TEXT)')

    def test_patch_checks_without_writes_and_is_idempotent(self):
        self.assertEqual(migration.patch_database(self.db)['status'],'MISSING')
        self.assertEqual(self.db.exec_driver_sql('SELECT COUNT(*) FROM attrib_type').scalar_one(),0)
        result=migration.patch_database(self.db,True)
        self.assertEqual(result['status'],'CREATED')
        self.assertGreater(result['definition']['attrib_type_id'],0)
        self.assertEqual(migration.patch_database(self.db,True)['status'],'EXISTS')
        self.assertEqual(self.db.exec_driver_sql('SELECT COUNT(*) FROM attrib_type').scalar_one(),1)
        self.assertEqual(self.db.exec_driver_sql('SELECT COUNT(*) FROM transcript_attrib').scalar_one(),0)

    def test_existing_definition_is_not_overwritten_and_wrong_case_rejected(self):
        self.db.exec_driver_sql("INSERT INTO attrib_type(code,name,description) VALUES ('LEAP_version','existing','kept')")
        self.assertEqual(migration.patch_database(self.db,True)['definition']['description'],'kept')
        self.db.exec_driver_sql("UPDATE attrib_type SET code='leap_version'")
        with self.assertRaisesRegex(ValueError,'capitalized'):
            migration.patch_database(self.db,True)

    def test_real_history_query_keeps_separate_rows_per_version(self):
        from sqlalchemy import text
        self.db.exec_driver_sql('CREATE TABLE gene (gene_id INTEGER, is_current INTEGER)')
        self.db.exec_driver_sql('CREATE TABLE transcript (transcript_id INTEGER,stable_id TEXT,version INTEGER,is_current INTEGER,gene_id INTEGER,seq_region_start INTEGER,seq_region_end INTEGER)')
        self.db.exec_driver_sql('INSERT INTO gene VALUES (1,1)')
        self.db.exec_driver_sql("INSERT INTO transcript VALUES (10,'ENST1',1,0,1,100,350),(20,'ENST1',2,1,1,80,390)")
        self.db.exec_driver_sql("INSERT INTO transcript_attrib VALUES (10,99,'LEAP_old'),(20,99,'LEAP_new')")
        @contextmanager
        def connection(_):yield self.db
        with tempfile.TemporaryDirectory() as temp, patch('gxf_dump.exporter.sql_connection',connection):
            rows=audit.snapshot({},['ENST1'],99,Path(temp)/'snapshot.json')
        self.assertEqual(rows['10']['leap_versions'],['LEAP_old'])
        self.assertEqual(rows['20']['leap_versions'],['LEAP_new'])


class VersionHistoryTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory();self.addCleanup(self.temp.cleanup)
        self.output=Path(self.temp.name)/'audit.csv'
        self.old=dict(transcript_id=10,stable_id='ENST1',version=2,is_current=1,current_gene=1,
                      start=100,end=350,leap_versions=['LEAP_old'])
        self.new=dict(self.old,transcript_id=20,version=3,start=80,end=390,leap_versions=['LEAP_test_run'])
        self.plan=fixtures.plan()

    def test_old_versions_preserved_and_new_version_has_new_run(self):
        result=audit.compare({'10':self.old},{'10':dict(self.old,is_current=0),'20':self.new},[self.plan],self.output)
        self.assertEqual(result['counts'],{'UNCHANGED':1,'PASS':1})

    def test_otter_reused_exons_allow_same_numeric_version_in_a_new_record(self):
        after={'10':dict(self.old,is_current=0),'20':dict(self.new,version=self.old['version'])}
        result=audit.compare({'10':self.old},after,[self.plan],self.output)
        self.assertEqual(result['counts'],{'UNCHANGED':1,'PASS':1})
        with self.output.open() as handle:
            rows=list(csv.DictReader(handle))
        self.assertIn('numeric version unchanged under Otter',rows[-1]['details'])
        self.assertEqual(rows[-1]['before_version'],rows[-1]['after_version'])

    def test_numeric_version_cannot_decrease_jump_or_be_invalid(self):
        for version in (1,4,0,None,True,2.0,'2'):
            with self.subTest(version=version):
                after={'10':dict(self.old,is_current=0),'20':dict(self.new,version=version)}
                result=audit.compare({'10':self.old},after,[self.plan],self.output)
                self.assertEqual(result['counts'].get('FAIL'),1)

    def test_same_version_still_requires_new_row_and_accurate_provenance_and_endpoints(self):
        for changes in (dict(leap_versions=[]),dict(leap_versions=['LEAP_old']),
                        dict(leap_versions=['LEAP_test_run','LEAP_test_run']),
                        dict(start=81),dict(end=391)):
            with self.subTest(changes=changes):
                after={'10':dict(self.old,is_current=0),
                       '20':dict(self.new,version=self.old['version'],**changes)}
                self.assertEqual(audit.compare({'10':self.old},after,[self.plan],self.output)['counts'].get('FAIL'),1)
        # A historical record becoming current is not a newly stored update.
        historical=dict(self.new,version=self.old['version'],is_current=0)
        before={'10':self.old,'20':historical}
        after={'10':dict(self.old,is_current=0),'20':dict(historical,is_current=1)}
        self.assertEqual(audit.compare(before,after,[self.plan],self.output)['counts'].get('FAIL'),1)

    def test_same_version_preserves_all_old_records_and_requires_one_current_model(self):
        good={'10':dict(self.old,is_current=0),'20':dict(self.new,version=self.old['version'])}
        for changes in (dict(leap_versions=['rewritten']),dict(start=99),dict(end=351),dict(version=1)):
            with self.subTest(changes=changes):
                after=dict(good,**{'10':dict(self.old,is_current=0,**changes)})
                self.assertGreater(audit.compare({'10':self.old},after,[self.plan],self.output)['counts'].get('FAIL',0),0)
        for after in ({'20':good['20']},
                      {'10':self.old,'20':good['20']},
                      {'10':dict(self.old,is_current=0),'20':dict(good['20'],is_current=0)}):
            self.assertGreater(audit.compare({'10':self.old},after,[self.plan],self.output)['counts'].get('FAIL',0),0)

    def test_rewriting_old_attribute_or_updating_in_place_fails(self):
        for after in ({'10':dict(self.old,leap_versions=['LEAP_test_run']),'20':self.new},
                      {'10':dict(self.new,transcript_id=10)},
                      {'10':dict(self.old,is_current=0),'20':dict(self.new,leap_versions=['LEAP_old','LEAP_test_run'])}):
            self.assertGreater(audit.compare({'10':self.old},after,[self.plan],self.output)['counts'].get('FAIL',0),0)

    def test_unchanged_canonical_keeps_earlier_provenance(self):
        p=fixtures.plan(action='already_covered',start=100,end=350,canonical=True)
        p['mane_source_ids']=[]
        self.assertNotIn('FAIL',audit.compare({'10':self.old},{'10':copy.deepcopy(self.old)},[p],self.output)['counts'])
        after={'10':dict(self.old,is_current=0),'20':dict(self.new,start=100,end=350)}
        self.assertGreater(audit.compare({'10':self.old},after,[p],self.output)['counts'].get('FAIL',0),0)

    def test_export_comparison_requires_run_on_written_models(self):
        test=fixtures.UploadedAnnotationTests();test.setUp();self.addCleanup(test.doCleanups)
        before=fixtures.model('ENST1',leap_version='LEAP_old')
        desired=fixtures.model('ENST1',80,390)
        good=fixtures.model('ENST1',80,390,version=3,leap_version='LEAP_test_run')
        self.assertNotIn('FAIL',test.compare(before,desired,good,[self.plan])['counts'])
        bad=fixtures.model('ENST1',80,390,version=3,leap_version='LEAP_old')
        self.assertGreater(test.compare(before,desired,bad,[self.plan])['counts'].get('FAIL',0),0)


if __name__=='__main__':unittest.main()
