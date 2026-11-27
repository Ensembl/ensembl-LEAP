import copy
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import MagicMock

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'tools/database'))
import database_support as db
import database_fixtures as fixtures


class SupportTests(unittest.TestCase):
    def test_reference_normalizes_relational_ids_but_preserves_features(self):
        old=fixtures.gene();reference=fixtures.reference()
        reference['gene'][0]['gene_id']=99
        reference['transcript'][0]['gene_id']=99
        reference['gene_author'][0]['gene_id']=99
        db.validate_reference(old,reference)
        reference['exon'][0]['seq_region_start']=99
        with self.assertRaisesRegex(ValueError,'differs'):db.validate_reference(old,reference)

    def test_provenance_difference_requires_explicit_nonconflicting_backfill(self):
        old=fixtures.gene();reference=fixtures.reference()
        old['attrib_type']=[dict(attrib_type_id=9,code='LEAP_version')]
        old['transcript_attrib']=[dict(transcript_id=100,attrib_type_id=9,value='RUN_previous')]
        with self.assertRaisesRegex(ValueError,'provenance'):db.validate_reference(old,reference)
        db.validate_reference(old,reference,True)
        reference['attrib_type']=copy.deepcopy(old['attrib_type'])
        reference['transcript_attrib']=[dict(transcript_id=100,attrib_type_id=9,value='RUN_other')]
        with self.assertRaisesRegex(ValueError,'Conflicting'):db.validate_reference(old,reference,True)

    def test_historical_signature_detects_reparenting_and_metadata_loss(self):
        data=fixtures.gene();changed=copy.deepcopy(data)
        changed['gene'][0]['is_current']=1
        self.assertEqual(db.historical_signature(data),db.historical_signature(changed))
        changed['transcript'][0]['gene_id']=999
        self.assertNotEqual(db.historical_signature(data),db.historical_signature(changed))

    def test_snapshot_store_refuses_all_mutations_and_unsafe_identifiers(self):
        with tempfile.TemporaryDirectory() as tmp:
            connection=MagicMock();store=db.Store(connection,'annotation_copy',tmp)
            for sql in ('DELETE FROM gene','UPDATE gene SET version=1','LOCK TABLES gene WRITE','SELECT 1; DELETE FROM gene'):
                with self.assertRaisesRegex(ValueError,'non-read'):store.query(sql)
            connection.cursor.assert_not_called()
            with self.assertRaisesRegex(ValueError,'identifier'):store.select('bad;table','1=1')

    def test_unknown_dependencies_and_archived_removed_versions_refuse(self):
        store=MagicMock();store.select.return_value=[{'transcript_id':100}]
        with self.assertRaisesRegex(ValueError,'object_xref'):
            db.reject_unknown_dependencies(store,{'object_xref':['ensembl_id','ensembl_object_type']},[fixtures.gene()])
        h=fixtures.history();h['gene_archive']=[dict(transcript_stable_id='ENST1',transcript_version=2)]
        current=fixtures.gene(gene_id=20,current=1,transcript_version=2)
        with self.assertRaisesRegex(ValueError,'archived'):db.reject_archived_current_versions(fixtures.gene(),current,h)
        h=fixtures.history();h['stable_id_event']=[dict(type='transcript',old_stable_id='ENST1',old_version=2,new_stable_id='ENST1',new_version=2)]
        with self.assertRaisesRegex(ValueError,'stable-ID'):db.reject_archived_current_versions(fixtures.gene(),current,h)

    def test_snapshot_accepts_dynamic_model_counts(self):
        data=fixtures.gene();store=MagicMock()
        def select(table,where,parameters=()):return copy.deepcopy(data.get(table,[]))
        store.select.side_effect=select
        result=db.whole_gene(store,10)
        self.assertEqual(len(result['transcript']),1)
        data['exon_transcript'][1]['rank']=3
        with self.assertRaisesRegex(ValueError,'ranks'):db.whole_gene(store,10)

    def test_fresh_output_protects_existing_directories_and_links(self):
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'link';path.symlink_to(Path(tmp)/'missing')
            with self.assertRaisesRegex(ValueError,'fresh'):db.fresh_directory(path)

    def test_current_metadata_checks_authors_evidence_and_strand_aware_tags(self):
        before=fixtures.gene();after=copy.deepcopy(before)
        for d in (before,after):
            d['gene'][0]['seq_region_strand']=-1;d['transcript'][0]['seq_region_strand']=-1
        after['attrib_type']=[dict(attrib_type_id=5,code='remark'),dict(attrib_type_id=9,code='LEAP_version')]
        after['transcript_attrib']=[dict(transcript_id=100,attrib_type_id=5,value='LEAP_3'),dict(transcript_id=100,attrib_type_id=9,value='RUN_demo')]
        plan=dict(target_id='ENST1',action='update_transcript',start=80,end=350,original_start=100,original_end=350,leap_version='RUN_demo')
        db.validate_replayed_metadata(before,after,[plan])
        after['transcript_attrib'][0]['value']='LEAP_5'
        with self.assertRaisesRegex(ValueError,'attributes'):db.validate_replayed_metadata(before,after,[plan])
        after['transcript_attrib'][0]['value']='LEAP_3';after['evidence']=[]
        with self.assertRaisesRegex(ValueError,'evidence'):db.validate_replayed_metadata(before,after,[plan])


if __name__=='__main__':unittest.main()
