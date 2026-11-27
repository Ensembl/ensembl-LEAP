"""Read-only snapshots and validation shared by database maintenance commands."""
import copy
import datetime
import hashlib
import json
import os
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'bin'))
from annotation_db import load_connection, redact_connection_text

MODEL_TABLES = ('translation', 'exon_transcript', 'evidence', 'transcript_attrib', 'transcript_author')
CORE_TABLES = ('gene', 'transcript', 'exon', 'gene_author', 'gene_attrib', *MODEL_TABLES)
HISTORY_TABLES = ('stable_id_event', 'gene_archive', 'peptide_archive', 'mapping_session')


def require(condition, message):
    if not condition:
        raise ValueError(message)


def validate_run(value):
    require(isinstance(value, str) and re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.:-]{0,254}', value),
            'Provide a run label containing 1-255 letters, digits, underscore, dot, colon or hyphen')
    return value


def canonical(value):
    return json.dumps(value, sort_keys=True, default=str, separators=(',', ':'))


def digest(value):
    return hashlib.sha256(canonical(value).encode()).hexdigest()


def save(path, value):
    path = Path(path)
    temporary = path.with_name(path.name + '.tmp')
    with temporary.open('w') as handle:
        json.dump(value, handle, indent=2, default=str)
        handle.write('\n'); handle.flush(); os.fsync(handle.fileno())
    temporary.replace(path)


def fresh_directory(path):
    path = Path(path)
    require(not path.exists() and not path.is_symlink(), 'Choose a fresh output directory')
    path.mkdir(parents=True, mode=0o700)
    return path.resolve()


def connect(config):
    import pymysql
    return pymysql.connect(**{k: config[k] for k in ('host', 'port', 'user', 'password', 'database')},
        autocommit=True, connect_timeout=15, read_timeout=180, cursorclass=pymysql.cursors.DictCursor)


class Store:
    """This client deliberately has no write mode, including during replay apply."""
    def __init__(self, connection, database, output, label='target'):
        self.connection, self.database, self.output, self.label = connection, database, Path(output), label

    @staticmethod
    def identifier(value):
        require(bool(re.fullmatch(r'[A-Za-z0-9_$]+', value)), 'Unsupported database/table identifier')
        return '`' + value + '`'

    def query(self, sql, parameters=()):
        require(sql.startswith(('SELECT ', 'SHOW ')) and ';' not in sql, 'Maintenance snapshot attempted a non-read operation')
        with (self.output / 'operations.jsonl').open('a') as handle:
            handle.write(canonical(dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
                connection=self.label, sql=sql, parameters=parameters)) + '\n')
        with self.connection.cursor() as cursor:
            cursor.execute(sql, parameters)
            return list(cursor.fetchall())

    def select(self, table, where, parameters=()):
        return self.query('SELECT * FROM ' + self.identifier(self.database) + '.' + self.identifier(table) + ' WHERE ' + where, parameters)

    def identity(self):
        return self.query('SELECT @@hostname AS server_host,@@port AS server_port,@@server_id AS server_id,DATABASE() AS database_name')[0]

    def schema(self):
        rows = self.query('SELECT TABLE_NAME,COLUMN_NAME FROM information_schema.COLUMNS WHERE TABLE_SCHEMA=%s ORDER BY TABLE_NAME,ORDINAL_POSITION', (self.database,))
        result = {}
        for r in rows:
            result.setdefault(r['TABLE_NAME'], []).append(r['COLUMN_NAME'])
        for name in (*CORE_TABLES, 'attrib_type', 'author', 'seq_region', 'coord_system', *HISTORY_TABLES):
            require(name in result, 'Missing required table: ' + name)
        triggers = self.query('SELECT EVENT_OBJECT_TABLE FROM information_schema.TRIGGERS WHERE TRIGGER_SCHEMA=%s', (self.database,))
        require(not any(r['EVENT_OBJECT_TABLE'] in CORE_TABLES for r in triggers), 'Affected tables have triggers; review before replay')
        return result


def fetch_ids(store, table, field, values):
    values = sorted(set(values))
    return store.select(table, field + ' IN (' + ','.join(['%s'] * len(values)) + ')', values) if values else []


def sequence_context(store, identifier):
    rows=store.select('seq_region','seq_region_id=%s',(identifier,))
    require(len(rows)==1,'Reference sequence missing or ambiguous')
    region=rows[0]
    systems=store.select('coord_system','coord_system_id=%s',(region['coord_system_id'],))
    require(len(systems)==1,'Coordinate system missing or ambiguous')
    system=systems[0]
    return dict(name=region['name'],length=region['length'],coordinate_system=system['name'],assembly=system['version'],rank=system['rank'])


def whole_gene(store, gene_id):
    gene = store.select('gene', 'gene_id=%s', (gene_id,))
    tx = store.select('transcript', 'gene_id=%s', (gene_id,))
    require(len(gene) == 1 and tx, 'Selected gene is missing or contains no transcripts')
    require(all(type(r.get('version')) is int and r['version']>0 and r.get('stable_id') for r in gene+tx),
            'Selected gene has invalid stable IDs or numeric versions')
    require(len({r['stable_id'] for r in tx}) == len(tx), 'Selected gene has duplicate transcript stable IDs')
    result = dict(gene=gene, transcript=tx)
    for table in ('gene_author', 'gene_attrib'):
        result[table] = store.select(table, 'gene_id=%s', (gene_id,))
    for table in MODEL_TABLES:
        result[table] = fetch_ids(store, table, 'transcript_id', [t['transcript_id'] for t in tx])
    result['exon'] = fetch_ids(store, 'exon', 'exon_id', [r['exon_id'] for r in result['exon_transcript']])
    require(result['exon'], 'Selected gene has no exons')
    for t in tx:
        links = [r for r in result['exon_transcript'] if r['transcript_id'] == t['transcript_id']]
        require(sorted(r['rank'] for r in links) == list(range(1, len(links) + 1)) and links, 'Invalid or missing exon ranks')
        exons={r['exon_id']:r for r in result['exon']}
        require(all(r['exon_id'] in exons for r in links),'Missing linked exon')
        ordered=sorted([exons[r['exon_id']] for r in links],key=lambda r:r['seq_region_start'])
        require(all(e['seq_region_id']==t['seq_region_id']==gene[0]['seq_region_id'] and
                    e['seq_region_strand']==t['seq_region_strand']==gene[0]['seq_region_strand'] for e in ordered),
                'Gene/transcript/exon reference locations differ')
        require(gene[0]['seq_region_start']<=t['seq_region_start']==ordered[0]['seq_region_start'] and
                gene[0]['seq_region_end']>=t['seq_region_end']==ordered[-1]['seq_region_end'] and
                all(1<=e['seq_region_start']<=e['seq_region_end'] for e in ordered) and
                all(a['seq_region_end']<b['seq_region_start'] for a,b in zip(ordered,ordered[1:])),
                'Invalid exon intervals or parent boundaries')
    result['attrib_type'] = fetch_ids(store, 'attrib_type', 'attrib_type_id', [r['attrib_type_id'] for table in ('gene_attrib', 'transcript_attrib') for r in result[table]])
    result['author'] = fetch_ids(store, 'author', 'author_id', [r['author_id'] for table in ('gene_author', 'transcript_author') for r in result[table]])
    return {name: sorted(rows, key=canonical) for name, rows in result.items()}


def historical_signature(data):
    result = copy.deepcopy(data)
    for name in ('gene', 'transcript', 'exon'):
        result[name] = [{k: v for k, v in r.items() if k != 'is_current'} for r in result[name]]
    return digest(result)


def reference_model(data, omit_provenance=False):
    """Normalize relational IDs across backups; retain original model metadata."""
    types = {r['attrib_type_id']: r['code'] for r in data['attrib_type']}
    authors = {r['author_id']: {k:v for k,v in r.items() if k != 'author_id'} for r in data['author']}
    exons = {r['exon_id']: r for r in data['exon']}
    def attributes(table, field, identifier):
        rows = []
        for r in data[table]:
            if r[field] == identifier:
                code = types[r['attrib_type_id']]
                if not (omit_provenance and table == 'transcript_attrib' and code == 'LEAP_version'):
                    rows.append(dict(code=code, value=r['value']))
        return sorted(rows, key=canonical)
    models = {}
    for t in data['transcript']:
        tid = t['transcript_id']
        links = sorted([r for r in data['exon_transcript'] if r['transcript_id'] == tid], key=lambda r:r['rank'])
        rank = {r['exon_id']:r['rank'] for r in links}
        proteins = []
        canonical_protein = None
        for p in data['translation']:
            if p['transcript_id'] == tid:
                item = {k:v for k,v in p.items() if k not in ('translation_id','transcript_id','start_exon_id','end_exon_id')}
                item.update(start_exon_rank=rank[p['start_exon_id']],end_exon_rank=rank[p['end_exon_id']])
                proteins.append(item)
                if p['translation_id'] == t.get('canonical_translation_id'):
                    canonical_protein = (p['stable_id'],p['version'])
        require(not t.get('canonical_translation_id') or canonical_protein is not None, 'Broken canonical protein reference')
        models[t['stable_id']] = dict(
            transcript={k:v for k,v in t.items() if k not in ('transcript_id','gene_id','canonical_translation_id','is_current')},
            exons=[{k:v for k,v in exons[r['exon_id']].items() if k not in ('exon_id','is_current')} for r in links],
            proteins=sorted(proteins,key=canonical), canonical_protein=canonical_protein,
            attributes=attributes('transcript_attrib','transcript_id',tid),
            evidence=sorted([{k:v for k,v in r.items() if k!='transcript_id'} for r in data['evidence'] if r['transcript_id']==tid],key=canonical),
            authors=sorted([authors[r['author_id']] for r in data['transcript_author'] if r['transcript_id']==tid],key=canonical))
    gene = data['gene'][0]
    canonical_tx = [t['stable_id'] for t in data['transcript'] if t['transcript_id']==gene.get('canonical_transcript_id')]
    require(not gene.get('canonical_transcript_id') or len(canonical_tx)==1, 'Broken canonical transcript reference')
    return dict(gene={k:v for k,v in gene.items() if k not in ('gene_id','canonical_transcript_id','is_current')},
        canonical_transcript=canonical_tx, models=models,
        attributes=attributes('gene_attrib','gene_id',gene['gene_id']),
        authors=sorted([authors[r['author_id']] for r in data['gene_author']],key=canonical))


def validate_reference(baseline, reference, allow_provenance_backfill=False):
    require(digest(reference_model(baseline, True)) == digest(reference_model(reference, True)),
            'Target historical baseline differs from the reference backup')
    target, source = reference_model(baseline), reference_model(reference)
    if not allow_provenance_backfill:
        require(digest(target)==digest(source), 'Baseline provenance differs; use --allow-provenance-backfill only for a documented missing reference backfill')
    else:
        for stable, model in source['models'].items():
            old = [r['value'] for r in model['attributes'] if r['code']=='LEAP_version']
            new = [r['value'] for r in target['models'][stable]['attributes'] if r['code']=='LEAP_version']
            require(old == new or (not old and len(new)==1), 'Conflicting baseline/reference provenance')
            for value in new: validate_run(value)


def validate_replayed_metadata(baseline, final, plans):
    """Protect retained metadata while allowing API-assigned IDs and extension tags."""
    old, new = reference_model(baseline), reference_model(final)
    targets={p['target_id']:p for p in plans if p['action']!='create_canonical_extended'}
    def values(rows):return sorted(rows,key=canonical)
    for stable, before in old['models'].items():
        require(stable in new['models'],'Retained transcript metadata is missing: '+stable)
        after=new['models'][stable];plan=targets.get(stable)
        ignore={'version','modified_date','seq_region_start','seq_region_end'}
        require({k:v for k,v in before['transcript'].items() if k not in ignore}==
                {k:v for k,v in after['transcript'].items() if k not in ignore},'Protected transcript metadata changed: '+stable)
        require(before['evidence']==after['evidence'] and before['authors']==after['authors'],'Transcript evidence/authorship changed: '+stable)
        attrs=copy.deepcopy(before['attributes'])
        if plan and plan['action']!='already_covered':
            attrs=[r for r in attrs if r['code']!='LEAP_version']
            attrs.append(dict(code='LEAP_version',value=plan['leap_version']))
            negative=before['transcript']['seq_region_strand']==-1
            for field,tag in [('start','LEAP_3' if negative else 'LEAP_5'),('end','LEAP_5' if negative else 'LEAP_3')]:
                if plan[field]!=plan['original_'+field] and dict(code='remark',value=tag) not in attrs:
                    attrs.append(dict(code='remark',value=tag))
        require(values(attrs)==after['attributes'],'Retained transcript attributes differ from the intended extension: '+stable)
        require(len(before['exons'])==len(after['exons']),'Exon count changed: '+stable)
        for a,b in zip(before['exons'],after['exons']):
            require(all(a.get(k)==b.get(k) for k in ('seq_region_id','seq_region_strand','phase','end_phase','is_constitutive')),
                    'Protected exon metadata changed: '+stable)
    ignored={'version','modified_date','seq_region_start','seq_region_end'}
    require({k:v for k,v in old['gene'].items() if k not in ignored}=={k:v for k,v in new['gene'].items() if k not in ignored},'Protected gene metadata changed')
    require(old['attributes']==new['attributes'] and old['authors']==new['authors'] and old['canonical_transcript']==new['canonical_transcript'],
            'Gene attributes/authorship/canonical membership changed')


def history(store, genes):
    gene_ids = {g['gene'][0]['stable_id'] for g in genes}
    tx_ids = {t['stable_id'] for g in genes for t in g['transcript']}
    proteins = {t['stable_id'] for g in genes for t in g['translation']}
    events, clauses, params = [], [], []
    for kind, ids in [('gene',gene_ids),('transcript',tx_ids),('translation',proteins)]:
        ids = sorted(ids)
        if ids:
            marks = ','.join(['%s']*len(ids))
            clauses.append('(type=%s AND (old_stable_id IN ('+marks+') OR new_stable_id IN ('+marks+')))')
            params.extend([kind,*ids,*ids])
    events = store.select('stable_id_event',' OR '.join(clauses),params)
    archives = fetch_ids(store,'gene_archive','gene_stable_id',gene_ids)
    return dict(stable_id_event=sorted(events,key=canonical),gene_archive=sorted(archives,key=canonical),
        peptide_archive=sorted(fetch_ids(store,'peptide_archive','peptide_archive_id',[r['peptide_archive_id'] for r in archives if r['peptide_archive_id'] is not None]),key=canonical),
        mapping_session=sorted(fetch_ids(store,'mapping_session','mapping_session_id',[r['mapping_session_id'] for r in events+archives if r['mapping_session_id'] is not None]),key=canonical))


def reject_archived_current_versions(baseline, current, records):
    old = {(t['stable_id'],t['version']) for t in baseline['transcript']}
    removed = {(t['stable_id'],t['version']) for t in current['transcript']} - old
    for r in records['gene_archive']:
        require((r['transcript_stable_id'],r['transcript_version']) not in removed, 'Current-only transcript version is archived; review before rollback')
    for r in records['stable_id_event']:
        if str(r['type']).lower()=='transcript':
            require(not any((r[p+'_stable_id'],r[p+'_version']) in removed for p in ('old','new')), 'Current-only transcript version has stable-ID events; review before rollback')


def reject_unknown_dependencies(store, schema, genes):
    values = dict(gene_id=[g['gene'][0]['gene_id'] for g in genes],
        transcript_id=[t['transcript_id'] for g in genes for t in g['transcript']],
        translation_id=[t['translation_id'] for g in genes for t in g['translation']])
    values['canonical_transcript_id']=values['transcript_id']; values['canonical_translation_id']=values['translation_id']
    for table, columns in schema.items():
        if table in (*CORE_TABLES,*HISTORY_TABLES):continue
        parts, params = [], []
        for field, ids in values.items():
            ids = sorted(set(ids))
            if field in columns and ids:
                parts.append(field+' IN ('+','.join(['%s']*len(ids))+')');params.extend(ids)
        if {'ensembl_id','ensembl_object_type'} <= set(columns):
            for kind, field in [('Gene','gene_id'),('Transcript','transcript_id'),('Translation','translation_id')]:
                ids = sorted(set(values[field]))
                if ids:
                    parts.append('(ensembl_object_type=%s AND ensembl_id IN ('+','.join(['%s']*len(ids))+'))');params.extend([kind,*ids])
        if parts:
            require(not store.select(table,' OR '.join(parts),params), 'Unsupported dependency requires review: '+table)


def outside_rows(store, region_id, gene):
    genes = store.select('gene','seq_region_id=%s AND is_current=1 AND stable_id<>%s',(region_id,gene))
    tx = fetch_ids(store,'transcript','gene_id',[g['gene_id'] for g in genes])
    return dict(gene=sorted(genes,key=canonical),transcript=sorted(tx,key=canonical))
