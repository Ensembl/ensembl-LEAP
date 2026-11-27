import importlib.util
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'tools/database'))
import backfill_leap_provenance as backfill


@unittest.skipUnless(importlib.util.find_spec('sqlalchemy'),'requires SQLAlchemy')
class BackfillTests(unittest.TestCase):
    def setUp(self):
        from sqlalchemy import create_engine
        self.db=create_engine('sqlite://').connect();self.addCleanup(self.db.close)
        self.db.exec_driver_sql('CREATE TABLE attrib_type(attrib_type_id INTEGER PRIMARY KEY AUTOINCREMENT,code TEXT UNIQUE COLLATE NOCASE,name TEXT,description TEXT)')
        self.db.exec_driver_sql('CREATE TABLE transcript(transcript_id INTEGER PRIMARY KEY,stable_id TEXT,version INTEGER,is_current INTEGER)')
        self.db.exec_driver_sql('CREATE TABLE transcript_attrib(transcript_id INTEGER,attrib_type_id INTEGER,value TEXT)')
        self.db.exec_driver_sql("INSERT INTO attrib_type VALUES(5,'remark','Remark','')")

    def model(self,tid,remarks,current=1):
        self.db.exec_driver_sql('INSERT INTO transcript VALUES(?,?,?,?)',(tid,'ENST_demo',tid,current))
        for remark in remarks:self.db.exec_driver_sql('INSERT INTO transcript_attrib VALUES(?,?,?)',(tid,5,remark))

    def values(self):
        return [tuple(r) for r in self.db.exec_driver_sql("SELECT a.transcript_id,a.value FROM transcript_attrib a JOIN attrib_type t ON t.attrib_type_id=a.attrib_type_id WHERE t.code='LEAP_version' ORDER BY a.transcript_id,a.value")]

    def test_read_only_default_reports_without_registering_or_updating(self):
        self.model(1,['LEAP_5'])
        result=backfill.backfill(self.db,'PROJECT_releaseA')
        self.assertEqual(result['proposed_records'],1)
        self.assertTrue(result['attribute_registration_required'])
        self.assertEqual(self.values(),[])
        self.assertEqual(self.db.exec_driver_sql('SELECT COUNT(*) FROM attrib_type').scalar(),1)

    def test_arbitrary_label_current_and_historical_one_row_per_record(self):
        self.model(1,['LEAP_5'],0);self.model(2,['LEAP_3']);self.model(3,['LEAP_5','LEAP_3'])
        result=backfill.backfill(self.db,'PROJECT_releaseA',True)
        self.assertEqual(result['applied_records'],3)
        self.assertEqual(self.values(),[(1,'PROJECT_releaseA'),(2,'PROJECT_releaseA'),(3,'PROJECT_releaseA')])
        self.assertEqual(backfill.backfill(self.db,'PROJECT_releaseB',True)['applied_records'],0)

    def test_blank_and_other_existing_provenance_preserved(self):
        self.db.exec_driver_sql("INSERT INTO attrib_type VALUES(9,'LEAP_version','Run','')")
        for tid,value in [(1,''),(2,'OLD_RUN')]:
            self.model(tid,['LEAP_5']);self.db.exec_driver_sql('INSERT INTO transcript_attrib VALUES(?,?,?)',(tid,9,value))
        self.assertEqual(backfill.backfill(self.db,'NEW_RUN',True)['applied_records'],0)
        self.assertEqual(self.values(),[(1,''),(2,'OLD_RUN')])

    def test_canonical_blacklist_orphan_and_inexact_marks_excluded(self):
        for tid,mark in [(1,'Ensembl_canonical_extended'),(2,'LEAP_blacklisted'),(3,'LEAP_5 extra')]:self.model(tid,[mark])
        self.db.exec_driver_sql("INSERT INTO transcript_attrib VALUES(999,5,'LEAP_5')")
        self.assertEqual(backfill.backfill(self.db,'RUN_A',True)['applied_records'],0)

    def test_invalid_label_rejected_before_writes(self):
        with self.assertRaisesRegex(ValueError,'run label'):backfill.backfill(self.db,'not a label',True)
        self.assertEqual(self.db.exec_driver_sql('SELECT COUNT(*) FROM attrib_type').scalar(),1)


if __name__=='__main__':unittest.main()
