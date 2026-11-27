"""Read-only checks of Otter's stored transcript records and LEAP provenance.

Otter can store a changed transcript with the same numeric version when reusing
exons. The new database record and its provenance remain independently protected.
"""

from collections import Counter
import csv
import json
from pathlib import Path


def planned_ids(plans):
    ids = set()
    for plan in plans:
        ids.update(plan['source_ids'])
        if plan['action'] != 'create_canonical_extended':
            ids.add(plan['target_id'])
    return sorted(ids)


def snapshot(connection, identifiers, attribute_id, output):
    from sqlalchemy import bindparam, text
    from gxf_dump.exporter import sql_connection
    records = {}
    ids = sorted(set(identifiers))
    if ids:
        query = text('''SELECT t.transcript_id, t.stable_id, t.version,
            t.is_current, COALESCE(g.is_current, 0) AS current_gene,
            t.seq_region_start AS start, t.seq_region_end AS end,
            a.value FROM transcript t LEFT JOIN gene g ON g.gene_id=t.gene_id
            LEFT JOIN transcript_attrib a ON a.transcript_id=t.transcript_id AND a.attrib_type_id=:attribute_id
            WHERE t.stable_id IN :identifiers ORDER BY t.transcript_id''').bindparams(bindparam('identifiers', expanding=True))
        with sql_connection(connection) as db:
            for offset in range(0, len(ids), 500):
                for row in db.execute(query, dict(attribute_id=attribute_id, identifiers=ids[offset:offset+500])):
                    r = dict(row._mapping)
                    key = str(r['transcript_id'])
                    value = r.pop('value')
                    if key not in records:
                        records[key] = dict(r, leap_versions=[])
                    if value is not None:
                        records[key]['leap_versions'].append(value)
    for record in records.values():
        record['leap_versions'].sort()
    Path(output).write_text(json.dumps(records, sort_keys=True, indent=2)+'\n')
    return records


def compare(before, after, plans, output):
    rows = []
    def add(identifier, tid, status, details, old=None, new=None):
        rows.append(dict(transcript_id=tid, stable_id=identifier, status=status, details=details,
                         before_version=old.get('version') if old else '', after_version=new.get('version') if new else '',
                         before_LEAP_version=','.join(old['leap_versions']) if old else '',
                         after_LEAP_version=','.join(new['leap_versions']) if new else ''))
    for tid, old in before.items():
        new = after.get(tid)
        protected = ('stable_id', 'version', 'start', 'end', 'leap_versions')
        if new is None or any(old.get(k) != new.get(k) for k in protected):
            add(old['stable_id'], tid, 'FAIL', 'An existing stored transcript version or its provenance was changed/deleted', old, new)
        else:
            add(old['stable_id'], tid, 'UNCHANGED', 'Stored version and its attribute values preserved', old, new)
    def current(data, identifier):
        return [r for r in data.values() if r['stable_id'] == identifier and r['is_current'] and r['current_gene']]
    for plan in plans:
        for identifier in plan['mane_source_ids']:
            old, new = current(before, identifier), current(after, identifier)
            ok = len(old) == len(new) == 1 and all(old[0].get(k) == new[0].get(k) for k in ('version','start','end','leap_versions'))
            add(identifier, new[0]['transcript_id'] if len(new)==1 else '', 'PASS' if ok else 'FAIL',
                'Original MANE version and provenance preserved' if ok else 'Original MANE version/provenance changed',
                old[0] if len(old)==1 else None, new[0] if len(new)==1 else None)
        if plan['action'] == 'create_canonical_extended':
            continue # New assigned IDs and their LEAP_version are checked in the actual GFF export.
        identifier = plan['target_id']
        old, new = current(before, identifier), current(after, identifier)
        ok = len(old) == len(new) == 1
        if ok and plan['action'] == 'already_covered':
            ok = all(old[0].get(k) == new[0].get(k) for k in ('version', 'start', 'end', 'leap_versions'))
            explanation = 'Already-covered target kept its version/provenance'
        elif ok:
            previous, stored = old[0], new[0]
            problems = []
            # AnnotationBroker::transcripts_diff adds a sequence-change flag
            # (0 or 1) to the previous version. Shared exon reuse can leave the
            # flag at zero even when transcript endpoints have changed.
            previous_version, stored_version = previous.get('version'), stored.get('version')
            if (type(previous_version) is not int or previous_version < 1 or
                    type(stored_version) is not int or stored_version < 1 or
                    stored_version not in (previous_version, previous_version + 1)):
                problems.append('Numeric transcript version must stay unchanged or increase by one under Otter')
            if str(stored['transcript_id']) in before:
                problems.append('Updated transcript must have a new database record')
            if (stored['start'], stored['end']) != (plan['start'], plan['end']):
                problems.append('Stored transcript endpoints disagree with the upload plan')
            if stored['leap_versions'] != [plan['leap_version']]:
                problems.append('Updated transcript must have exactly the requested run identifier')
            ok = not problems
            explanation = '; '.join(problems) if problems else (
                'New database record has planned endpoints and run identifier; numeric version ' +
                ('unchanged under Otter' if stored_version == previous_version else 'increased by one'))
        else:
            explanation = 'Missing or ambiguous current transcript version'
        add(identifier, new[0]['transcript_id'] if len(new)==1 else '', 'PASS' if ok else 'FAIL', explanation,
            old[0] if len(old)==1 else None, new[0] if len(new)==1 else None)
    fields = ['transcript_id','stable_id','status','details','before_version','after_version','before_LEAP_version','after_LEAP_version']
    with Path(output).open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields);writer.writeheader();writer.writerows(rows)
    return dict(counts=dict(Counter(r['status'] for r in rows)),
                existing_version_rows=len(before), observed_version_rows=len(after))
