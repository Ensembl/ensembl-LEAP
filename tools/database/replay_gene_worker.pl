#!/usr/bin/env perl
# Internal Otter bridge. Inspection never calls the writer or stable-ID allocator.
use strict;
use warnings;
use Getopt::Long;
use JSON::PP;
use Digest::SHA qw(sha256_hex);
use FindBin;
use lib "$FindBin::RealBin/../../assets/upload_support";
use LeapExonLocationGuard;
use Bio::Otter::Lace::Defaults;
use Bio::Vega::SliceLockBroker;
use Sys::Hostname qw(hostname);

# BEGIN ROLLBACK_HELPER
sub rollback_pair {
    my ($ga, $dba, $current, $previous, $recheck) = @_;
    my $broker = Bio::Vega::SliceLockBroker->new(-hostname=>hostname(),
        -author=>$current->gene_author, -adaptor=>$dba);
    my $ok = eval {
        $broker->lock_create_for_objects('LEAP gene rollback/replay', $current, $previous);
        $broker->exclusive_work(sub {
            $recheck->() if $recheck;
            $ga->remove($current);
            $ga->resurrect($previous);
            return;
        }, 1);
        1;
    };
    my $error = $@;
    my $unlocked = eval {$broker->unlock_all; 1;};
    die "Gene rollback failed; inspect recovery dump and retained reports: $error\n" unless $ok && $unlocked;
}
# END ROLLBACK_HELPER

sub read_file {
    open my $fh, '<', $_[0] or die "Cannot read required runtime input\n";
    my $bytes = do {local $/; <$fh>}; close $fh;
    return $bytes;
}
sub query {
    my ($dbc, $sql, @params) = @_;
    my $sth=$dbc->prepare($sql);$sth->execute(@params);
    my $rows=$sth->fetchall_arrayref({});$sth->finish;
    return $rows;
}
sub state_digest {
    my ($dbc, @gene_ids)=@_;
    my %state;
    my $gmarks=join(',',('?') x @gene_ids);
    foreach my $table (qw(gene gene_author gene_attrib transcript)) {
        $state{$table}=query($dbc,"SELECT * FROM $table WHERE gene_id IN ($gmarks)",@gene_ids);
    }
    my @tids=map {$_->{transcript_id}} @{$state{transcript}};
    die "Empty gene state\n" unless @tids;
    my $tmarks=join(',',('?') x @tids);
    foreach my $table (qw(translation exon_transcript evidence transcript_attrib transcript_author)) {
        $state{$table}=query($dbc,"SELECT * FROM $table WHERE transcript_id IN ($tmarks)",@tids);
    }
    my %exons=map {$_->{exon_id}=>1} @{$state{exon_transcript}};
    my @eids=sort {$a<=>$b} keys %exons;
    die "Empty exon state\n" unless @eids;
    my $emarks=join(',',('?') x @eids);
    $state{exon}=query($dbc,"SELECT * FROM exon WHERE exon_id IN ($emarks)",@eids);
    my $json=JSON::PP->new->canonical;
    $state{$_}=[sort {$json->encode($a) cmp $json->encode($b)} @{$state{$_}}] for keys %state;
    return sha256_hex($json->encode(\%state));
}

my ($secrets,$dna,$uploader,$output,$gene,$baseline_id,$current_id,$requests,$expected_runtime,$run);
my $action='inspect';
GetOptions('db-secrets=s'=>\$secrets,'dna-db-secrets=s'=>\$dna,'uploader=s'=>\$uploader,
    'output=s'=>\$output,'gene=s'=>\$gene,'baseline-gene-id=i'=>\$baseline_id,
    'current-gene-id=i'=>\$current_id,'requests=s'=>\$requests,'expected-runtime=s'=>\$expected_runtime,
    'leap-version=s'=>\$run,'action=s'=>\$action) or die "Invalid arguments\n";
die "Missing required bridge arguments\n" unless $secrets && $uploader && $output && $gene &&
    $baseline_id && $current_id && $requests && $run;
die "Expected inspect or rollback action\n" unless $action eq 'inspect' || $action eq 'rollback';
my $text=read_file($uploader);
my ($helpers)=$text=~/# BEGIN JSON_CONNECTION_HELPERS\n(.*?)# END JSON_CONNECTION_HELPERS/s;
die "Uploader lacks JSON connection helpers\n" unless $helpers;
eval $helpers;die "Cannot compile connection helpers\n" if $@;
my $connection=leap_load_connection($secrets);
my $dna_connection=$dna ? leap_load_connection($dna) : undef;
leap_install_connection_redaction($connection,$dna_connection);
my $dba=leap_json_adaptor($connection,$dna_connection);
my $ga=$dba->get_GeneAdaptor;
my $ea=$dba->get_ExonAdaptor;
my $current=$ga->fetch_by_dbID($current_id) or die "Current gene missing\n";
my $previous=$ga->fetch_by_dbID($baseline_id) or die "Baseline gene missing\n";
die "Unexpected gene selection/current flags\n" unless $current_id != $baseline_id &&
    $current->stable_id eq $gene && $current->is_current &&
    $previous->stable_id eq $gene && !$previous->is_current;
my $selected=query($dba->dbc,'SELECT gene_id FROM gene WHERE stable_id=? AND is_current=1',$gene);
die "Ambiguous current gene\n" unless @$selected==1 && $selected->[0]{gene_id}==$current_id;
die "Baseline and current gene locations differ\n" unless
    LeapExonLocationGuard::same_location($current,$previous);
my @old=@{$previous->get_all_Transcripts};
my @now=@{$current->get_all_Transcripts};
die "Selected gene has no transcripts\n" unless @old && @now;
my %old_by_id=map {$_->stable_id=>$_} @old;
die "Duplicate baseline transcript IDs\n" unless keys(%old_by_id)==@old;
my @exons=@{$previous->get_all_Exons};
die "Baseline gene has no exons\n" unless @exons;
my @probes;
foreach my $exon (@exons) {
    my $stored=$ea->fetch_latest_by_stable_id($exon->stable_id);
    die "Baseline stored exon predecessor missing\n" unless $stored;
    my $chosen=LeapExonLocationGuard::choose($ea,$exon,$stored);
    push @probes,{exon=>$exon->stable_id,rejected=>LeapExonLocationGuard::location($stored),
        selected=>LeapExonLocationGuard::location($chosen)} unless $chosen->dbID==$stored->dbID;
}
my $sequence=$exons[0]->seq->seq;
die "Reference DNA unavailable; provide --dna-db-secrets\n" unless defined($sequence) && length($sequence)==$exons[0]->length;
my ($planning)=$text=~/# BEGIN CANONICAL_EXTENDED_HELPERS\n(.*)\z/s;
die "Uploader lacks planning helpers\n" unless $planning;
eval $planning;die "Cannot compile planning helpers\n" if $@;
my $wanted=JSON::PP->new->decode(read_file($requests));
my (%coords,%updates);
foreach my $r (@$wanted) {
    my $t=$old_by_id{$r->{id}} or die "Input transcript is absent from baseline\n";
    die "Input transcript version differs from baseline\n" unless $t->version==$r->{version};
    die "Input shortens a baseline transcript\n" unless $r->{start}<=$t->seq_region_start && $r->{end}>=$t->seq_region_end;
    $coords{$r->{id}}={start=>$r->{start},end=>$r->{end}};
    $updates{$r->{id}}=1 if $r->{start}!=$t->seq_region_start || $r->{end}!=$t->seq_region_end;
}
my $plans=leap_plan_updates($previous,\%updates,\%coords);
my @reported;
foreach my $p (@$plans) {
    push @reported,{(map {$_=>$p->{$_}} qw(action target_id start end original_start original_end source_ids canonical)),
        gene_id=>$gene,chromosome=>$previous->seq_region_name,mane_source_ids=>[map {$_->{id}} @{$p->{mane_sources}}],
        leap_version=>$p->{action} eq 'already_covered' ? undef : $run};
}
my $json=JSON::PP->new->canonical;
@reported=sort {$json->encode($a) cmp $json->encode($b)} @reported;
my %modules;
foreach my $module (qw(LeapExonLocationGuard.pm Bio/Vega/AnnotationBroker.pm Bio/Vega/DBSQL/ExonAdaptor.pm Bio/Vega/DBSQL/GeneAdaptor.pm Bio/EnsEMBL/DBSQL/GeneAdaptor.pm)) {
    my $path=$INC{$module} or die "Required installed module missing: $module\n";
    $modules{$module}={path=>$path,sha256=>sha256_hex(read_file($path))};
}
my $identity=query($dba->dbc,'SELECT @@hostname AS server_host,@@port AS server_port,@@server_id AS server_id,DATABASE() AS database_name')->[0];
$identity->{$_}=0+$identity->{$_} for qw(server_port server_id);
my $report={status=>'INSPECT_PASS_NO_WRITES',modules=>\%modules,uploader_sha256=>sha256_hex($text),
    worker_sha256=>sha256_hex(read_file(__FILE__)),gene=>$gene,baseline_gene=>$baseline_id,current_gene=>$current_id,
    target_identity=>$identity,
    state_digest=>state_digest($dba->dbc,$baseline_id,$current_id),plans=>\@reported,
    chromosome=>$previous->seq_region_name,strand=>$previous->seq_region_strand,
    baseline_models=>scalar(@old),current_models=>scalar(@now),corrected_predecessors=>\@probes};
if ($action eq 'rollback') {
    die "Rollback requires runtime receipt\n" unless $expected_runtime;
    my $prior=$json->decode(read_file($expected_runtime));
    foreach my $key (qw(modules uploader_sha256 worker_sha256 gene baseline_gene current_gene target_identity state_digest plans chromosome strand)) {
        die "Runtime or gene state changed since inspection: $key\n" unless $json->encode($report->{$key}) eq $json->encode($prior->{$key});
    }
    rollback_pair($ga,$dba,$current,$previous,sub {
        die "Gene changed before locked rollback\n" unless state_digest($dba->dbc,$baseline_id,$current_id) eq $prior->{state_digest};
    });
    my $ids=query($dba->dbc,'SELECT gene_id FROM gene WHERE stable_id=? AND is_current=1',$gene);
    die "Rollback did not restore exactly the selected baseline gene\n" unless @$ids==1 && $ids->[0]{gene_id}==$baseline_id;
    $report->{status}='ROLLED_BACK_WITH_OTTER';
}
open my $out,'>',$output or die "Cannot write bridge report\n";
print {$out} $json->pretty->encode($report);close $out or die "Cannot close bridge report\n";
print "$report->{status}\n";
