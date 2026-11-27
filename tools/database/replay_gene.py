#!/usr/bin/env python3
"""Inspect or explicitly roll back one gene and replay LEAP through normal Otter APIs."""
import argparse
from contextlib import ExitStack
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import signal
import subprocess
import sys
import tempfile
from urllib.parse import unquote

sys.dont_write_bytecode = True
import database_support as support
import check_uploaded_leap_annotation as models
import run_leap_database_upload as upload

ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent


def attributes(text):
    return {k:unquote(v) for k,v in (item.split('=',1) for item in text.split(';') if item and item!='.')}


def extract_gene(source, destination, gene, chromosome, strand):
    digest, requests = hashlib.sha256(), []
    with (gzip.open if str(source).endswith('.gz') else open)(source,'rb') as inp, destination.open('w') as out:
        out.write('##gff-version 3\n')
        for line in inp:
            digest.update(line)
            if line.startswith(b'#') or not line.strip():continue
            f=line.decode('utf-8').rstrip('\r\n').split('\t')
            support.require(len(f)==9,'Malformed GFF3 input')
            a=attributes(f[8])
            if models.stable(a.get('gene_id',''))!=gene:continue
            support.require(f[0]==chromosome and f[6]==('+' if strand==1 else '-'),'Selected gene input has an inconsistent chromosome or strand')
            out.write('\t'.join(f)+'\n')
            if f[2]=='transcript':
                identifier=a.get('transcript_id','')
                match=re.fullmatch(r'(.+)\.(\d+)',identifier)
                support.require(match is not None,'Replay requires exact versioned transcript IDs')
                requests.append(dict(id=match[1],version=int(match[2]),start=int(f[3]),end=int(f[4])))
    support.require(requests and len({r['id'] for r in requests})==len(requests),'Selected gene has missing or duplicate input transcripts')
    models.read_models(destination)
    return dict(input_sha256_uncompressed=digest.hexdigest(),requests=requests)


def run_command(command, log, connections, binary_output=None):
    with Path(log).open('w') as handle:
        if binary_output:
            with Path(binary_output).open('wb') as out:
                result=subprocess.run([str(x) for x in command],stdout=out,stderr=subprocess.PIPE)
            text=result.stderr.decode('utf-8',errors='replace')
        else:
            result=subprocess.run([str(x) for x in command],stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
            text=result.stdout.decode('utf-8',errors='replace')
        for c in connections:text=support.redact_connection_text(text,c)
        handle.write(text)
    support.require(result.returncode==0,'Command failed; see '+str(log))


def export(config_file, destination, chromosome, connections, genes=None):
    command=[sys.executable,ROOT/'bin/gxf_dump.py','--db-secrets',config_file,'--chromosome',chromosome,
        '--artifacts','--format','gff3','--output',destination]
    if genes:command+=['--gene-list',genes]
    run_command(command,destination.with_suffix('.log'),connections)


def client_option(value):
    support.require(not any(c in str(value) for c in '\r\n\x00'),'Invalid MySQL option value')
    return '"'+str(value).replace('\\','\\\\').replace('"','\\"')+'"'


def recovery_dump(config, directory, binary, connections):
    with tempfile.TemporaryDirectory(prefix='leap_dump_') as temporary:
        option=Path(temporary)/'client.cnf'
        option.write_text('[client]\n'+'\n'.join(k+'='+client_option(config[k]) for k in ('host','port','user','password'))+'\n')
        os.chmod(option,0o600)
        destination=directory/'recovery_full_database.sql'
        run_command([binary,'--defaults-extra-file='+str(option),'--databases',config['database'],
            '--max-allowed-packet=1G','--lock-tables','--hex-blob','--routines','--triggers','--comments'],
            directory/'recovery_dump.log',connections,destination)
        support.require(destination.stat().st_size>1000,'Recovery dump is empty/incomplete')
        with destination.open('rb') as handle:
            header=handle.read(65536);handle.seek(max(0,destination.stat().st_size-4096));tail=handle.read()
        support.require(config['database'].encode() in header and b'-- Dump completed on' in tail,'Recovery dump lacks database/completion markers')


def require_permissions(store):
    grants=[]
    for row in store.query('SHOW GRANTS'):
        match=re.match(r'GRANT (.*?) ON (.*?) TO ',next(iter(row.values())),re.I)
        if match:grants.append((match[2].replace('`','').replace('\\_','_'),{v.strip().upper() for v in match[1].split(',')}))
    for privilege in ('SELECT','INSERT','UPDATE','DELETE','LOCK TABLES'):
        support.require(any(scope in ('*.*',store.database+'.*') and (privilege in values or 'ALL PRIVILEGES' in values)
            for scope,values in grants),'Apply needs database-wide write/lock permissions: '+privilege)


def gene_subset(source, destination, gene):
    with Path(source).open() as inp, Path(destination).open('w') as out:
        out.write('##gff-version 3\n')
        for line in inp:
            if line.startswith('#') or not line.strip():continue
            f=line.rstrip('\r\n').split('\t')
            if models.stable(attributes(f[8]).get('gene_id',''))==gene:out.write(line)


def versioned_models(path, exclude_gene=None):
    records,_=models.read_models(path);versions={}
    with Path(path).open() as handle:
        for line in handle:
            if line.startswith('#') or not line.strip():continue
            f=line.rstrip('\r\n').split('\t')
            if f[2]=='transcript':
                a=attributes(f[8]);versions[(f[0],models.stable(a['transcript_id']))]=(a['transcript_id'],a.get('protein_id'))
    return {key:(model.exact_structure(),versions[key]) for key,model in records.items() if model.gene!=exclude_gene}


def normal_plans(plans):
    fields=('action','target_id','start','end','original_start','original_end','source_ids','canonical','gene_id','chromosome','mane_source_ids','leap_version')
    return sorted([{k:p[k] for k in fields} for p in plans],key=support.canonical)


def verify_result(store, reference, output, saved, context):
    load=lambda name:json.loads((saved/name).read_text())
    baseline=load('baseline_gene.json');prior=load('current_gene_before.json')
    after_path=output/'after.gff3';gene=context['gene'];chrom=context['chromosome']
    support.require(versioned_models(saved/'before.gff3',gene)==versioned_models(after_path,gene),'Models outside the selected gene changed')
    support.require(support.digest(support.outside_rows(store,baseline['gene'][0]['seq_region_id'],gene))==support.digest(load('outside_before.json')),'Other current gene/transcript SQL rows changed')
    restored=support.whole_gene(store,context['baseline_gene_id'])
    support.require(support.historical_signature(restored)==support.historical_signature(baseline),'Historical baseline content or ownership changed')
    support.require(support.digest(support.whole_gene(reference,context['reference_gene_id']))==support.digest(load('reference_gene.json')),'Reference backup changed')
    support.require(support.digest(support.history(reference,[load('reference_gene.json')]))==support.digest(load('reference_history.json')),'Reference release history changed')
    support.require(support.digest(support.history(store,[baseline,prior]))==support.digest(load('history_before.json')),'Existing release-history rows changed')
    current_rows=store.select('gene','stable_id=%s AND is_current=1',(gene,))
    support.require(len(current_rows)==1,'Missing or ambiguous final current gene')
    current=support.whole_gene(store,current_rows[0]['gene_id']);support.save(output/'current_gene_after.json',current)
    support.require(current['gene'][0]['version'] in (baseline['gene'][0]['version'],baseline['gene'][0]['version']+1),
        'Gene version is outside normal Otter baseline/+1 behaviour')
    plans=models.load_plans(saved/'replay_plans.jsonl');runtime=load('runtime.json')
    support.require(normal_plans(plans)==normal_plans(runtime['plans']),'Executed plans differ from the inspected plans')
    support.validate_replayed_metadata(baseline,current,plans)
    gene_subset(saved/'rolled_back.gff3',output/'baseline.gff3',gene)
    gene_subset(after_path,output/'final.gff3',gene)
    comparison=models.compare(output/'baseline.gff3',saved/'gene_input.gff3',output/'final.gff3',saved/'replay_plans.jsonl',output/'comparison.csv')
    support.require(not comparison['counts'].get('FAIL'),'Final features/endpoints/provenance differ from the baseline and input plans')
    before_models,_=models.read_models(output/'baseline.gff3');after_models,_=models.read_models(output/'final.gff3')
    base_tx={t['stable_id']:t for t in baseline['transcript']};now_tx={t['stable_id']:t for t in current['transcript']}
    targets={p['target_id']:p for p in plans if p['action']!='create_canonical_extended'}
    for stable,old in base_tx.items():
        support.require(stable in now_tx,'Baseline transcript missing after replay')
        new=now_tx[stable];m=before_models[(chrom,stable)];p=targets.get(stable)
        fixed=m.mane or (p is not None and p['action']=='already_covered')
        allowed=(old['version'],) if fixed else (old['version'],old['version']+1)
        support.require(new['version'] in allowed,'Unexpected transcript numeric version: '+stable)
        oldproteins=sorted((p['stable_id'],p['version']) for p in baseline['translation'] if p['transcript_id']==old['transcript_id'])
        newproteins=sorted((p['stable_id'],p['version']) for p in current['translation'] if p['transcript_id']==new['transcript_id'])
        support.require(oldproteins==newproteins,'Retained protein stable ID/version changed: '+stable)
        if p and p['action']!='already_covered':
            support.require(new['transcript_id'] not in {t['transcript_id'] for t in baseline['transcript']},'Extended transcript reused a historical database row')
    # Otter removed the old current gene as a unit; no dangling child rows may remain.
    prior_ids=[t['transcript_id'] for t in prior['transcript']]
    for table in ('transcript',*support.MODEL_TABLES):
        support.require(not support.fetch_ids(store,table,'transcript_id',prior_ids),'Removed current transcripts retain dependencies: '+table)
    support.require(not store.select('gene','gene_id=%s',(context['current_gene_id'],)),'Removed current gene still exists')
    return dict(status='REPLAY_APPLIED_AND_VERIFIED',gene=gene,current_gene_id=current['gene'][0]['gene_id'],
        gene_version=current['gene'][0]['version'],current_models=len(current['transcript']),comparison=comparison,
        historical_baseline_preserved=True,versioning='Normal installed Otter API; no manually assigned versions')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--db-secrets',type=Path,required=True,help='Target annotation database')
    parser.add_argument('--reference-db-secrets',type=Path,required=True,help='Distinct read-only baseline backup')
    parser.add_argument('--dna-db-secrets',type=Path)
    parser.add_argument('--gene');parser.add_argument('--baseline-gene-id',type=int);parser.add_argument('--reference-gene-id',type=int)
    parser.add_argument('--input',type=Path);parser.add_argument('--leap-version')
    parser.add_argument('--allow-provenance-backfill',action='store_true',help='Allow validated provenance present only in the target historical baseline')
    parser.add_argument('--output',type=Path,required=True);parser.add_argument('--perl',default='perl');parser.add_argument('--mysqldump',default='mysqldump')
    mode=parser.add_mutually_exclusive_group();mode.add_argument('--dry-run',action='store_true');mode.add_argument('--apply',action='store_true');mode.add_argument('--verify-only',type=Path,metavar='SAVED_APPLY_DIR')
    args=parser.parse_args();os.umask(0o077)
    result=dict(status='STARTING',mode='verify-only' if args.verify_only else 'apply' if args.apply else 'dry-run')
    connections=[];output=None
    def interrupted(*_):raise KeyboardInterrupt()
    old_signal=signal.signal(signal.SIGTERM,interrupted)
    try:
        if not args.verify_only:
            support.require(args.gene and args.baseline_gene_id and args.reference_gene_id and args.input and args.leap_version,
                'Provide --gene, --baseline-gene-id, --reference-gene-id, --input and --leap-version')
            support.require(args.baseline_gene_id>0 and args.reference_gene_id>0,'Gene record IDs must be positive')
            support.validate_run(args.leap_version)
        target=support.load_connection(args.db_secrets);ref=support.load_connection(args.reference_db_secrets)
        connections=[target,ref]
        dna=support.load_connection(args.dna_db_secrets) if args.dna_db_secrets else None
        if dna:connections.append(dna)
        output=support.fresh_directory(args.output)
        with ExitStack() as stack:
            db=stack.enter_context(support.connect(target));reference_db=stack.enter_context(support.connect(ref))
            store=support.Store(db,target['database'],output);reference=support.Store(reference_db,ref['database'],output,'reference')
            target_id,reference_id=store.identity(),reference.identity()
            support.require(target_id!=reference_id,'Target and reference resolve to the same database')
            schema=store.schema();reference.schema()
            temporary=Path(stack.enter_context(tempfile.TemporaryDirectory(prefix='leap_replay_connections_')))
            frozen=[]
            for index,config in enumerate(connections):
                path=temporary/(str(index)+'.json');path.write_text(json.dumps(config));os.chmod(path,0o600);frozen.append(path)
            if args.verify_only:
                saved=args.verify_only.resolve();context=json.loads((saved/'context.json').read_text())
                prior_result=json.loads((saved/'result.json').read_text())
                support.require(prior_result.get('mode')=='apply','Verification requires saved apply reports')
                support.require(context['target_identity']==target_id and context['reference_identity']==reference_id,'Database identities differ from the saved apply')
                result.update(status='READ_ONLY_VERIFICATION',database_writes_in_this_invocation=False,saved_apply=str(saved))
                support.save(output/'result.json',result)
                export(frozen[0],output/'after.gff3',context['chromosome'],connections)
                result.update(verify_result(store,reference,output,saved,context))
                support.save(output/'result.json',result);print(result['status']+': '+str(output/'result.json'));return 0
            definitions=store.select('attrib_type','code=%s',('LEAP_version',))
            support.require(len(definitions)==1 and definitions[0]['code']=='LEAP_version' and
                isinstance(definitions[0].get('name'),str) and definitions[0]['name'].strip(),
                'Register LEAP_version with tools/database/register_leap_version.py before replay inspection')
            current=store.select('gene','stable_id=%s AND is_current=1',(args.gene,));support.require(len(current)==1,'Current gene missing or ambiguous')
            baseline=support.whole_gene(store,args.baseline_gene_id);prior=support.whole_gene(store,current[0]['gene_id']);reference_gene=support.whole_gene(reference,args.reference_gene_id)
            support.require(all(g['gene'][0]['stable_id']==args.gene for g in (baseline,prior,reference_gene)),'Gene record IDs do not identify the requested stable gene')
            reference_current=reference.select('gene','stable_id=%s AND is_current=1',(args.gene,))
            support.require(len(reference_current)==1 and reference_current[0]['gene_id']==args.reference_gene_id,'Reference gene selection is ambiguous')
            support.require(not baseline['gene'][0]['is_current'] and reference_gene['gene'][0]['is_current'],'Target baseline must be historical; reference baseline must be current')
            support.validate_reference(baseline,reference_gene,getattr(args,'allow_provenance_backfill',False))
            support.require(baseline['gene'][0]['seq_region_id']==prior['gene'][0]['seq_region_id'] and baseline['gene'][0]['seq_region_strand']==prior['gene'][0]['seq_region_strand'],'Current and baseline gene locations differ')
            support.reject_unknown_dependencies(store,schema,[baseline,prior])
            histories=support.history(store,[baseline,prior]);support.reject_archived_current_versions(baseline,prior,histories)
            refhistory=support.history(reference,[reference_gene])
            for name,data in [('baseline_gene.json',baseline),('current_gene_before.json',prior),('reference_gene.json',reference_gene),('history_before.json',histories),('reference_history.json',refhistory)]:support.save(output/name,data)
            location=support.sequence_context(store,baseline['gene'][0]['seq_region_id'])
            support.require(location==support.sequence_context(reference,reference_gene['gene'][0]['seq_region_id']),
                'Target and reference sequence/assembly contexts differ')
            chrom=location['name'];support.require(re.fullmatch(r'[A-Za-z0-9_.-]+',chrom) and chrom not in ('.','..'),'Unsafe chromosome name')
            context=dict(gene=args.gene,baseline_gene_id=args.baseline_gene_id,current_gene_id=current[0]['gene_id'],reference_gene_id=args.reference_gene_id,
                leap_version=args.leap_version,chromosome=chrom,strand=baseline['gene'][0]['seq_region_strand'],sequence_context=location,target_identity=target_id,reference_identity=reference_id)
            support.save(output/'context.json',context)
            selection=extract_gene(args.input,output/'gene_input.gff3',args.gene,chrom,context['strand']);support.save(output/'input_manifest.json',selection);support.save(output/'requests.json',selection['requests'])
            (output/'gene_ids.txt').write_text(args.gene+'\n')
            export(frozen[1],output/'reference.gff3',chrom,connections,output/'gene_ids.txt')
            refmodels,_=models.read_models(output/'reference.gff3');proposed,_=models.read_models(output/'gene_input.gff3')
            support.require(not upload.check_requested_models(refmodels,proposed),'Input changes protected baseline structure or shortens a transcript')
            worker=[args.perl,HERE/'replay_gene_worker.pl','--db-secrets',frozen[0],'--uploader',ROOT/'assets/update_LEAPed_annotation.pl',
                '--gene',args.gene,'--baseline-gene-id',args.baseline_gene_id,'--current-gene-id',current[0]['gene_id'],
                '--requests',output/'requests.json','--leap-version',args.leap_version]
            if dna:worker+=['--dna-db-secrets',frozen[2]]
            run_command(worker+['--action','inspect','--output',output/'runtime.json'],output/'runtime.log',connections)
            runtime=json.loads((output/'runtime.json').read_text())
            support.require(runtime.get('status')=='INSPECT_PASS_NO_WRITES' and runtime['target_identity']==target_id,'Unexpected runtime/database inspection result')
            support.require(not upload.validate_plans(refmodels,proposed,runtime['plans'],args.leap_version),'Inspected plans disagree with independently derived LEAP rules')
            def unchanged():
                support.require(support.digest(support.whole_gene(store,args.baseline_gene_id))==support.digest(baseline) and
                    support.digest(support.whole_gene(store,current[0]['gene_id']))==support.digest(prior) and
                    support.digest(support.history(store,[baseline,prior]))==support.digest(histories),'Target changed during preflight')
                support.require(support.digest(support.whole_gene(reference,args.reference_gene_id))==support.digest(reference_gene) and
                    support.digest(support.history(reference,[reference_gene]))==support.digest(refhistory),'Reference changed during preflight')
            unchanged()
            original_ids={t['stable_id'] for t in baseline['transcript']};current_ids={t['stable_id'] for t in prior['transcript']}
            result.update(status='DRY_RUN_PASS_NO_WRITES',gene=args.gene,plans=runtime['plans'],
                baseline_models=len(original_ids),current_models=len(current_ids),
                current_only_transcripts=sorted(current_ids-original_ids),baseline_only_transcripts=sorted(original_ids-current_ids),
                note='Pure planning only. Rollback restores the whole selected baseline gene; current-only models are removed, and only input-driven changes are replayed.')
            support.save(output/'result.json',result)
            if not args.apply:print(result['status']+': '+str(output/'result.json'));return 0
            require_permissions(store);result['status']='RECOVERY_DUMP_STARTING';support.save(output/'result.json',result)
            recovery_dump(target,output,args.mysqldump,connections)
            export(frozen[0],output/'before.gff3',chrom,connections)
            support.save(output/'outside_before.json',support.outside_rows(store,baseline['gene'][0]['seq_region_id'],args.gene));unchanged()
            result['status']='ROLLBACK_STARTING';support.save(output/'result.json',result)
            run_command(worker+['--action','rollback','--expected-runtime',output/'runtime.json','--output',output/'rollback.json'],output/'rollback.log',connections)
            result['status']='ROLLED_BACK_REPLAY_NOT_STARTED';support.save(output/'result.json',result)
            restored=support.whole_gene(store,args.baseline_gene_id)
            support.require(support.historical_signature(restored)==support.historical_signature(baseline),'Restored baseline content changed')
            export(frozen[0],output/'rolled_back.gff3',chrom,connections)
            support.require(versioned_models(output/'before.gff3',args.gene)==versioned_models(output/'rolled_back.gff3',args.gene),'Rollback changed other genes')
            command=[args.perl,ROOT/'assets/update_LEAPed_annotation.pl','-db_secrets',frozen[0],'-in',output/'gene_input.gff3','-chr',chrom,
                '-leap_version',args.leap_version,'-out',output/'replay','-write']
            if dna:command+=['-dna_db_secrets',frozen[2]]
            support.require(hashlib.sha256((ROOT/'assets/update_LEAPed_annotation.pl').read_bytes()).hexdigest()==runtime['uploader_sha256'],'Uploader changed since inspection')
            result['status']='REPLAY_STARTING';support.save(output/'result.json',result)
            run_command(command,output/'replay.log',connections)
            export(frozen[0],output/'after.gff3',chrom,connections)
            result.update(verify_result(store,reference,output,output,context));result.pop('note',None)
            support.save(output/'result.json',result);print(result['status']+': '+str(output/'result.json'));return 0
    except (Exception,KeyboardInterrupt) as error:
        message='Interrupted' if isinstance(error,KeyboardInterrupt) else str(error)
        for config in connections:message=support.redact_connection_text(message,config)
        result.update(status='FAILED_OR_INTERRUPTED',last_phase=result['status'],details=message,
            recovery='Do not rerun apply after rollback/replay started; inspect the saved recovery dump and reports. Verification mode never writes to the database.')
        if output:support.save(output/'result.json',result)
        print('ERROR: '+message,file=sys.stderr);return 130 if isinstance(error,KeyboardInterrupt) else 2
    finally:signal.signal(signal.SIGTERM,old_signal)


if __name__=='__main__':sys.exit(main())
