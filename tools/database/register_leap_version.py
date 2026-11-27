#!/usr/bin/env python3
"""Check or explicitly register the LEAP_version attribute on the selected annotation database."""

import argparse
import json
from pathlib import Path
import signal
import sys

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/'bin'))
from annotation_db import redact_connection_text

CODE = 'LEAP_version'
NAME = 'LEAP run identifier'
DESCRIPTION = 'Identifier of the LEAP run that generated this extended transcript version.'


def read_definition(db):
    from sqlalchemy import text
    rows = list(db.execute(text('SELECT attrib_type_id, code, name, description FROM attrib_type WHERE code = :code'), {'code': CODE}))
    if not rows:
        return None
    if len(rows) != 1 or rows[0]._mapping['code'] != CODE:
        raise ValueError('Conflicting or differently capitalized LEAP_version attribute definition')
    if not isinstance(rows[0]._mapping['name'], str) or not rows[0]._mapping['name'].strip():
        raise ValueError('LEAP_version attribute definition requires a nonempty name for Otter storage')
    return dict(rows[0]._mapping)


def patch_database(db, apply=False):
    from sqlalchemy import text
    existing = read_definition(db)
    if existing:
        return dict(status='EXISTS', definition=existing)
    if not apply:
        return dict(status='MISSING', code=CODE)
    # MyISAM tables do not roll back this insert. Apply only this definition;
    # never alter transcript_attrib or choose a hard-coded attrib_type_id.
    db.execute(text((Path(__file__).with_name('register_leap_version.sql')).read_text()))
    db.commit()
    definition = read_definition(db)
    if not definition:
        raise ValueError('LEAP_version definition was not registered')
    return dict(status='CREATED', definition=definition)


def require_definition(connection):
    from gxf_dump.exporter import sql_connection
    with sql_connection(connection) as db:
        definition = read_definition(db)
    if definition is None:
        raise ValueError('Missing attrib_type code LEAP_version; apply register_leap_version.py to the selected annotation database first')
    return definition


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument('--dataset')
    source.add_argument('--db-secrets', type=Path)
    parser.add_argument('--perl', default='perl')
    parser.add_argument('--apply', action='store_true', help='Register the definition; default only checks it')
    args = parser.parse_args()
    args.mode = 'write' if args.apply else 'dry-run'
    args.dna_db_secrets = None
    # Import lazily: the trial runner also imports our read-only check function.
    from run_leap_database_upload import configured_connection
    from gxf_dump.exporter import sql_connection
    connections = []
    def interrupted(signum, frame):
        raise KeyboardInterrupt()
    previous_term = signal.signal(signal.SIGTERM, interrupted)
    try:
        with configured_connection(args) as (_, _, connections, provenance):
            with sql_connection(connections[0]) as db:
                result = patch_database(db, args.apply)
            print(json.dumps(dict(result, connection_source=provenance['connection_source'],
                                  **({'dataset': args.dataset} if args.dataset else {})), sort_keys=True))
            return 1 if result['status'] == 'MISSING' else 0
    except KeyboardInterrupt:
        print('ERROR: Attribute patch interrupted; recheck the definition before retrying', file=sys.stderr)
        return 130
    except Exception as error:
        message = str(error)
        for connection in connections:
            message = redact_connection_text(message, connection)
        print('ERROR: '+message, file=sys.stderr)
        return 2
    finally:
        signal.signal(signal.SIGTERM, previous_term)


if __name__ == '__main__':
    sys.exit(main())
