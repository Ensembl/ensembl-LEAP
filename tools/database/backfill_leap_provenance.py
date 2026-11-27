#!/usr/bin/env python3
"""Report or explicitly backfill a supplied run label on existing LEAP records."""
import argparse
import json
from pathlib import Path
import signal
import sys

sys.dont_write_bytecode = True
from database_support import fresh_directory, save, validate_run
from register_leap_version import patch_database, read_definition
from run_leap_database_upload import configured_connection
from annotation_db import redact_connection_text
from gxf_dump.exporter import sql_connection

ELIGIBLE = """SELECT DISTINCT t.transcript_id, t.stable_id, t.version, t.is_current
FROM transcript t
JOIN transcript_attrib legacy ON legacy.transcript_id=t.transcript_id
JOIN attrib_type legacy_type ON legacy_type.attrib_type_id=legacy.attrib_type_id
WHERE legacy_type.code='remark' AND legacy.value IN ('LEAP_5','LEAP_3')
ORDER BY t.transcript_id"""


def backfill(db, leap_version, apply=False):
    from sqlalchemy import text
    validate_run(leap_version)
    definition = read_definition(db)
    eligible = [dict(r._mapping) for r in db.execute(text(ELIGIBLE))]
    existing = set()
    if definition:
        existing = {r[0] for r in db.execute(text('SELECT DISTINCT transcript_id FROM transcript_attrib WHERE attrib_type_id=:id'), {'id':definition['attrib_type_id']})}
    candidates = [r for r in eligible if r['transcript_id'] not in existing]
    if apply:
        definition = patch_database(db, True)['definition']
        db.execute(text("""INSERT INTO transcript_attrib (transcript_id,attrib_type_id,value)
SELECT DISTINCT t.transcript_id,:run_type,:run_label
FROM transcript t
JOIN transcript_attrib legacy ON legacy.transcript_id=t.transcript_id
JOIN attrib_type legacy_type ON legacy_type.attrib_type_id=legacy.attrib_type_id
LEFT JOIN transcript_attrib existing_run ON existing_run.transcript_id=t.transcript_id
 AND existing_run.attrib_type_id=:run_type
WHERE legacy_type.code='remark' AND legacy.value IN ('LEAP_5','LEAP_3')
 AND existing_run.transcript_id IS NULL"""), {'run_type':definition['attrib_type_id'],'run_label':leap_version})
        db.commit()
        for candidate in candidates:
            values = [r[0] for r in db.execute(text('SELECT value FROM transcript_attrib WHERE transcript_id=:tid AND attrib_type_id=:aid'),
                {'tid':candidate['transcript_id'],'aid':definition['attrib_type_id']})]
            if values != [leap_version]:
                raise ValueError('Backfill verification failed; retain reports and review concurrent changes')
    return dict(status='APPLIED_AND_VERIFIED' if apply else 'DRY_RUN',leap_version=leap_version,
        eligible_records=len(eligible),already_labelled=sum(r['transcript_id'] in existing for r in eligible),
        proposed_records=len(candidates),applied_records=len(candidates) if apply else 0,
        attribute_registration_required=definition is None,candidates=candidates)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    source=parser.add_mutually_exclusive_group(required=True)
    source.add_argument('--dataset');source.add_argument('--db-secrets',type=Path)
    parser.add_argument('--leap-version',required=True)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--perl',default='perl')
    mode=parser.add_mutually_exclusive_group();mode.add_argument('--dry-run',action='store_true');mode.add_argument('--apply',action='store_true')
    args=parser.parse_args();args.mode='write' if args.apply else 'dry-run';args.dna_db_secrets=None
    connections=[];output=None
    def interrupted(*_):raise KeyboardInterrupt()
    old=signal.signal(signal.SIGTERM,interrupted)
    try:
        import os
        os.umask(0o077);validate_run(args.leap_version);output=fresh_directory(args.output)
        with configured_connection(args) as (_,_,connections,provenance):
            with sql_connection(connections[0]) as db:
                save(output/'plan.json',backfill(db,args.leap_version,False))
                result=backfill(db,args.leap_version,args.apply)
            result['connection_source']=provenance['connection_source']
            save(output/'result.json',result)
            print(json.dumps({k:v for k,v in result.items() if k!='candidates'},sort_keys=True))
        return 0
    except (Exception,KeyboardInterrupt) as error:
        message='Interrupted; inspect reports before retrying' if isinstance(error,KeyboardInterrupt) else str(error)
        for connection in connections:message=redact_connection_text(message,connection)
        if output:save(output/'result.json',dict(status='FAILED_OR_INTERRUPTED',details=message))
        print('ERROR: '+message,file=sys.stderr)
        return 130 if isinstance(error,KeyboardInterrupt) else 2
    finally:signal.signal(signal.SIGTERM,old)


if __name__=='__main__':sys.exit(main())
