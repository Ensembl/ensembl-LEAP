"""Synthetic maintenance records; no production IDs, paths or connections."""
import copy


def gene(gene_id=10, current=0, version=3, transcript_id=100, transcript_version=1, start=100, end=350):
    return dict(
        gene=[dict(gene_id=gene_id,stable_id='ENSG1',version=version,is_current=current,
            seq_region_id=7,seq_region_start=start,seq_region_end=end,seq_region_strand=1,canonical_transcript_id=transcript_id)],
        transcript=[dict(transcript_id=transcript_id,gene_id=gene_id,stable_id='ENST1',version=transcript_version,
            is_current=current,canonical_translation_id=transcript_id+1,seq_region_id=7,seq_region_start=start,seq_region_end=end,seq_region_strand=1)],
        exon=[dict(exon_id=1,stable_id='ENSE1',version=1,is_current=1,seq_region_id=7,seq_region_start=start,seq_region_end=150,seq_region_strand=1,phase=-1,end_phase=1),
              dict(exon_id=2,stable_id='ENSE2',version=1,is_current=1,seq_region_id=7,seq_region_start=300,seq_region_end=end,seq_region_strand=1,phase=1,end_phase=-1)],
        exon_transcript=[dict(transcript_id=transcript_id,exon_id=1,rank=1),dict(transcript_id=transcript_id,exon_id=2,rank=2)],
        translation=[dict(translation_id=transcript_id+1,transcript_id=transcript_id,stable_id='ENSP1',version=1,start_exon_id=1,end_exon_id=2,seq_start=21,seq_end=21)],
        evidence=[dict(transcript_id=transcript_id,name='synthetic_read',type='rna')],
        transcript_author=[dict(transcript_id=transcript_id,author_id=1)],gene_author=[dict(gene_id=gene_id,author_id=1)],
        gene_attrib=[],transcript_attrib=[],attrib_type=[],author=[dict(author_id=1,author_name='Example author')])


def history():
    return dict(stable_id_event=[],gene_archive=[],peptide_archive=[],mapping_session=[])


def reference():
    result=gene(current=1)
    return result
