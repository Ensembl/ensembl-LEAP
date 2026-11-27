#!/usr/bin/env python3
"""Compare a database export before/after an upload with the uploader's intended models."""

import argparse
from collections import Counter, defaultdict
import csv
from dataclasses import dataclass, field
import gzip
import json
from pathlib import Path
import re
import sys
from urllib.parse import unquote

sys.dont_write_bytecode = True
FIELDS = ['chromosome', 'gene_id', 'transcript_id', 'status', 'action', 'source_ids',
          'before_start', 'before_end', 'expected_start', 'expected_end', 'after_start', 'after_end', 'details']
TERMINAL_TYPES = {'exon', 'UTR', 'five_prime_UTR', 'three_prime_UTR'}


def stable(value):
    return re.sub(r'\.\d+$', '', value)


@dataclass
class Model:
    chrom: str
    identifier: str
    gene: str = ''
    strand: str = ''
    start: int = 0
    end: int = 0
    tags: set = field(default_factory=set)
    biotype: str = ''
    leap_versions: tuple = ()
    features: list = field(default_factory=list)

    @property
    def mane(self):
        return bool({t.lower() for t in self.tags} & {'mane_select', 'mane_plus_clinical'})

    @property
    def canonical(self):
        return 'ensembl_canonical_extended' in {t.lower() for t in self.tags}

    def signature(self):
        # Versions and database-assigned exon/protein IDs can legitimately change.
        # Coordinate-facing CDS/UTR/codon/unknown-feature structure must not.
        records = []
        for kind, start, end, phase, source, score, strand in self.features:
            if kind in TERMINAL_TYPES:
                start = 'outer_start' if start == self.start else start
                end = 'outer_end' if end == self.end else end
            records.append((kind, start, end, phase, source, score, strand))
        return (self.chrom, self.gene, self.strand, self.biotype, tuple(sorted(Counter(records).items(), key=repr)))

    def exact_structure(self):
        return self.signature(), self.start, self.end, frozenset(self.tags), self.leap_versions


def read_models(path):
    models, genes, excluded = {}, {}, Counter()
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(path, 'rt', encoding='utf-8') as handle:
        for number, line in enumerate(handle, 1):
            if not line.strip() or line.startswith('#'):
                continue
            f = line.rstrip('\r\n').split('\t')
            if len(f) != 9:
                raise ValueError(f'{path}:{number}: expected nine columns')
            try:
                start, end = int(f[3]), int(f[4])
                if not 1 <= start <= end:
                    raise ValueError()
                attrs = {}
                for item in f[8].split(';'):
                    if item and item != '.':
                        key, value = item.split('=', 1)
                        if key in attrs:
                            raise ValueError()
                        attrs[key] = unquote(value)
            except ValueError:
                raise ValueError(f'{path}:{number}: malformed interval or attributes') from None
            if f[0] == 'Y' and '_PAR_Y' in f[8]:
                excluded['projected_PAR_Y_records'] += 1
                continue
            if f[2] == 'gene':
                gid = stable(attrs.get('gene_id') or attrs.get('ID', '').removeprefix('gene:'))
                genes[(f[0], gid)] = (start, end)
                continue
            identifier = attrs.get('transcript_id')
            if not identifier:
                raise ValueError(f'{path}:{number}: transcript-associated feature lacks transcript_id')
            key = (f[0], stable(identifier))
            model = models.setdefault(key, Model(*key))
            if f[2] == 'transcript':
                if model.start:
                    raise ValueError(f'{path}:{number}: duplicate current transcript {identifier}')
                model.start, model.end, model.strand = start, end, f[6]
                model.gene = stable(attrs.get('gene_id') or attrs.get('Parent', '').removeprefix('gene:'))
                model.tags = set(attrs.get('tag', '').split(',')) - {''}
                model.leap_versions = tuple(sorted(v for v in attrs.get('LEAP_version', '').split(',') if v))
                model.biotype = attrs.get('transcript_type', attrs.get('transcript_biotype', ''))
                if not model.gene or model.strand not in ('+', '-'):
                    raise ValueError(f'{path}:{number}: missing gene ID or invalid transcript strand')
            else:
                model.features.append((f[2], start, end, f[7], f[1], f[5], f[6]))
    for model in models.values():
        exons = [(s, e) for kind, s, e, *_ in model.features if kind == 'exon']
        if not model.start or not exons:
            raise ValueError(f'{path}: orphan children or no exons: {model.identifier}')
        if min(s for s, e in exons) != model.start or max(e for s, e in exons) != model.end:
            raise ValueError(f'{path}: transcript/exon endpoints disagree: {model.identifier}')
        if any(s < model.start or e > model.end for _, s, e, *_ in model.features):
            raise ValueError(f'{path}: feature outside transcript: {model.identifier}')
        if any(feature[-1] != model.strand for feature in model.features):
            raise ValueError(f'{path}: child strand differs from transcript: {model.identifier}')
        if (model.chrom, model.gene) in genes:
            gs, ge = genes[(model.chrom, model.gene)]
            if model.start < gs or model.end > ge:
                raise ValueError(f'{path}: transcript outside gene: {model.identifier}')
    return models, dict(excluded)


def load_plans(path):
    plans, seen = [], set()
    with Path(path).open() as handle:
        for number, line in enumerate(handle, 1):
            if not line.strip():
                continue
            try:
                plan = json.loads(line)
                required = {'chromosome', 'gene_id', 'target_id', 'action', 'start', 'end', 'source_ids', 'mane_source_ids'}
                if not isinstance(plan, dict) or not required <= plan.keys() or not plan['source_ids']:
                    raise ValueError()
                # Older uploader plans contain digit strings from GFF parsing.
                # Normalize these without accepting floats, booleans or truncation.
                for field in ('start', 'end', 'original_start', 'original_end'):
                    if field not in plan:
                        continue
                    value = plan[field]
                    if isinstance(value, str) and re.fullmatch(r'[0-9]+', value):
                        value = int(value)
                    if type(value) is not int or value < 1:
                        raise ValueError()
                    plan[field] = value
                if plan['start'] > plan['end'] or (
                        'original_start' in plan and 'original_end' in plan and
                        plan['original_start'] > plan['original_end']):
                    raise ValueError()
                key = (plan['chromosome'], plan['target_id'])
                if key in seen or plan['action'] not in {'update_transcript', 'update_canonical_extended', 'create_canonical_extended', 'already_covered'}:
                    raise ValueError()
                seen.add(key)
                plans.append(plan)
            except (ValueError, TypeError):
                raise ValueError(f'{path}:{number}: malformed or duplicate upload plan') from None
    return plans


def compare(before_path, requested_path, after_path, plans_path, output):
    paths = [Path(p) for p in (before_path, requested_path, after_path, plans_path)]
    output = Path(output)
    if any(output.resolve() == p.resolve() or (output.exists() and p.exists() and output.samefile(p)) for p in paths):
        raise ValueError('Report must not overwrite an input')
    before, excluded_before = read_models(before_path)
    requested, excluded_requested = read_models(requested_path)
    after, excluded_after = read_models(after_path)
    plans = load_plans(plans_path)
    rows, targets, covered = [], set(), set()
    by_gene, old_by_gene = defaultdict(list), defaultdict(list)
    for key, model in before.items():
        old_by_gene[(model.chrom, model.gene)].append(model)
    for key, model in after.items():
        by_gene[(model.chrom, model.gene)].append((key, model))

    def row(key, status, details='', plan=None, expected=None):
        old, new = before.get(key), after.get(key)
        example = new or old or requested.get(key)
        rows.append(dict(chromosome=key[0], gene_id=example.gene if example else '', transcript_id=key[1],
            status=status, action=plan['action'] if plan else '', source_ids=','.join(plan['source_ids']) if plan else '',
            before_start=old.start if old else '', before_end=old.end if old else '',
            expected_start=expected[0] if expected else '', expected_end=expected[1] if expected else '',
            after_start=new.start if new else '', after_end=new.end if new else '', details=details))

    for plan in plans:
        chrom, action = plan['chromosome'], plan['action']
        key = (chrom, plan['target_id'])
        problems = []
        source_keys = [(chrom, stable(tid)) for tid in plan['source_ids']]
        covered.update(source_keys)
        sources = [before.get(k) for k in source_keys]
        desired = [requested.get(k) for k in source_keys]
        if not all(sources) or not all(desired):
            row(key, 'FAIL', 'Plan source absent from baseline or requested annotation', plan)
            continue
        template = sources[0]
        if set(plan['mane_source_ids']) != {m.identifier for m in sources if m.mane}:
            problems.append('Plan MANE source list disagrees with the baseline')
        if action == 'create_canonical_extended':
            if not template.mane:
                problems.append('New canonical copy source is not MANE')
            pool = [(k, m) for k, m in by_gene[(chrom, template.gene)] if k not in before and m.canonical and not m.mane
                    and m.signature() == template.signature() and (m.start, m.end) == (plan['start'], plan['end'])]
            if len(pool) == 1:
                key, actual = pool[0]
            else:
                actual = None
                problems.append('Expected exactly one newly assigned canonical-extended model')
            base = template
            if any(m.canonical and m.signature() == template.signature() for m in old_by_gene[(chrom, template.gene)]):
                problems.append('A matching canonical model existed and should have been reused')
        else:
            base = before.get(key)
            actual = after.get(key)
            if base is None:
                problems.append('Planned target absent from baseline')
                base = template
            if base.mane:
                problems.append('Original MANE transcript was selected for direct modification')
        expected = (min([base.start] + [m.start for m in desired]), max([base.end] + [m.end for m in desired]))
        if stable(plan['gene_id']) != base.gene:
            problems.append('Plan gene differs from source/target gene')
        if action != 'create_canonical_extended':
            expected_action = ('already_covered' if expected == (base.start, base.end) else
                               'update_canonical_extended' if base.canonical else 'update_transcript')
            if action != expected_action:
                problems.append('Plan action disagrees with the baseline and requested endpoints')
        if bool(plan.get('canonical')) != (base.canonical or action == 'create_canonical_extended'):
            problems.append('Plan canonical classification disagrees with the baseline')
        if expected != (plan['start'], plan['end']):
            problems.append('Plan does not equal the farther endpoint at each end')
        for original, candidate in zip(sources, desired):
            if original.signature() != candidate.signature() or candidate.start > original.start or candidate.end < original.end:
                problems.append('Input changes protected structure or shortens a source')
            if original.signature() != base.signature():
                problems.append('Source and planned target have incompatible protected structures')
            if original.mane and action != 'create_canonical_extended':
                matches = [m for m in old_by_gene[(chrom, original.gene)] if m.canonical and m.signature() == original.signature()]
                if len(matches) != 1 or matches[0].identifier != base.identifier:
                    problems.append('MANE target is not the unique matching existing canonical model')
        if actual is None:
            problems.append('Uploaded target missing or ambiguous')
        else:
            targets.add(key)
            if actual.signature() != base.signature():
                problems.append('Protected exon/CDS/UTR/codon structure changed')
            if (actual.start, actual.end) != expected:
                problems.append('Final endpoints differ from planned union')
            if plan.get('canonical') and (not actual.canonical or actual.mane):
                problems.append('Canonical/MANE classification is incorrect')
            protected_tags = base.tags - ({t for t in base.tags if t.lower() in {'mane_select', 'mane_plus_clinical'}}
                                         if action == 'create_canonical_extended' else set())
            if not protected_tags <= actual.tags:
                problems.append('An original annotation tag was lost')
            expected_versions = ((plan['leap_version'],) if plan.get('leap_version') is not None
                                 else base.leap_versions)
            if actual.leap_versions != expected_versions:
                problems.append('LEAP_version does not match the intended run provenance')
        row(key, 'FAIL' if problems else 'PASS', '; '.join(problems) or 'Export matches planned endpoints and protected structure', plan, expected)

    for key, old in before.items():
        if key in targets:
            continue
        new = after.get(key)
        if new is None:
            row(key, 'FAIL', 'Existing database transcript disappeared')
        elif old.exact_structure() != new.exact_structure():
            row(key, 'FAIL', 'Unplanned change to original MANE model' if old.mane else 'Unplanned database-model change')
        else:
            row(key, 'UNCHANGED', 'Original MANE preserved' if old.mane else '')
    for key in after.keys() - before.keys() - targets:
        row(key, 'FAIL', 'Unexpected new database transcript')
    for key, candidate in requested.items():
        old = before.get(key)
        if candidate.identifier.startswith('OTT'):
            continue
        if old is None:
            row(key, 'FAIL', 'Requested transcript absent from baseline database')
        elif candidate.signature() != old.signature():
            row(key, 'FAIL', 'Requested model has incompatible protected structure')
        elif (candidate.start, candidate.end) != (old.start, old.end) and key not in covered:
            row(key, 'FAIL', 'Requested endpoint change has no upload plan')
    with output.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS)
        writer.writeheader(); writer.writerows(rows)
    counts = dict(Counter(r['status'] for r in rows))
    summary = dict(counts=counts, before_transcripts=len(before), requested_transcripts=len(requested),
        after_transcripts=len(after), plans=len(plans), excluded_projected_PAR_Y=dict(before=excluded_before, requested=excluded_requested, after=excluded_after),
        comparison='Stable transcript IDs; numeric versions and assigned exon/protein IDs are intentionally ignored. Protected feature coordinates, multiplicity, phases, source, score, biotype and gene/strand are compared. Peptide sequence and LEAP remark checks are in the Perl post-upload report.')
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('before', 'requested', 'after', 'plans', 'output'):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    try:
        summary = compare(args.before, args.requested, args.after, args.plans, args.output)
        print(json.dumps(summary, sort_keys=True))
        return 1 if summary['counts'].get('FAIL') else 0
    except (OSError, ValueError, KeyError, TypeError) as error:
        print('ERROR: '+str(error), file=sys.stderr)
        return 2


if __name__ == '__main__':
    sys.exit(main())
