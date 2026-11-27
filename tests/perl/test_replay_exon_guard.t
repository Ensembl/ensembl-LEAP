use strict;
use warnings;
use Test::More;
use Sys::Hostname qw(hostname);
our ($calls, @events);
BEGIN {
    $INC{'Bio/Vega/AnnotationBroker.pm'} = __FILE__;
    package Bio::Vega::AnnotationBroker;
    sub fetch_new_stable_ids_or_prefetch_latest_db_components {$main::calls++; return;}
    sub db {$_[0]{db}}
}
{
    package CS;
    sub name {'chromosome'}
    sub version {$_[0]{version}}
    package Slice;
    sub coord_system {bless {version=>$_[0]{version}},'CS'}
    package Exon;
    sub stable_id {'ENSE_TEST'}
    sub dbID {$_[0]{id}}
    sub slice {bless {version=>$_[0]{assembly}||'GRCh38'},'Slice'}
    sub seq_region_name {$_[0]{chrom}}
    sub seq_region_strand {$_[0]{strand}//-1}
    sub last_db_version {$_[0]{previous}=$_[1] if @_>1;$_[0]{previous}}
    package Gene;
    sub get_all_Exons {$_[0]{exons}}
    sub stable_id {'ENSG_TEST'}
    sub dbID {$_[0]{id}}
    sub gene_author {'author'}
    package Statement;
    sub execute {
        my ($self,@args)=@_;
        my $want=$self->{db}{desired_location} || ['19','chromosome','GRCh38',-1];
        if ($self->{sql}=~/SELECT sr.seq_region_id/) {
            Test::More::is_deeply(\@args,[@$want[0..2]],'location lookup is chromosome/assembly-specific');
            $self->{rows}=$self->{db}{ambiguous}?[131537,999]:[131537];
        } else {
            Test::More::like($self->{sql},qr/e.seq_region_id=\? AND e.seq_region_strand=\?/,'selection filters chromosome ID and strand');
            Test::More::is_deeply(\@args,['ENSE_TEST',131537,$want->[3]],'values use desired location, not rejected exon');
            $self->{rows}=$self->{db}{missing}?[]:[18];
        }
    }
    sub fetchrow_array {my $self=shift;return unless @{$self->{rows}};return shift @{$self->{rows}};}
    sub finish {}
    package Adaptor;
    sub dbc {$_[0]}
    sub prepare {$_[0]{queries}++;bless {sql=>$_[1],db=>$_[0]},'Statement'}
    sub fetch_by_dbID {$_[0]{selected}}
    package DB;
    sub get_ExonAdaptor {$_[0]{ea}}
    package Bio::Vega::SliceLockBroker;
    sub new {bless {},shift}
    sub lock_create_for_objects {push @main::events,'lock'}
    sub exclusive_work {push @main::events,'work';$_[1]->();}
    sub unlock_all {push @main::events,'unlock'}
    package GA;
    sub remove {push @main::events,'remove:'.$_[1]->dbID;die "remove failed" if $_[0]{fail}}
    sub resurrect {push @main::events,'resurrect:'.$_[1]->dbID}
}
if (my $uploader=$ARGV[2]) {
    my $error;
    {
        local @ARGV=();
        local $0=$uploader;
        require FindBin;
        FindBin->again;
        do $uploader;
        $error=$@;
    }
    like($error,qr/Provide -in and either -dataset or -db_secrets/,'real uploader starts and stops before any database connection');
    is($INC{'LeapExonLocationGuard.pm'},$ARGV[0],'regular uploader automatically loads the bundled guard');
} else {
    require $ARGV[0];
    LeapExonLocationGuard->import;
}
my $wrapped=Bio::Vega::AnnotationBroker->can('fetch_new_stable_ids_or_prefetch_latest_db_components');
LeapExonLocationGuard->import;
is(Bio::Vega::AnnotationBroker->can('fetch_new_stable_ids_or_prefetch_latest_db_components'),$wrapped,'preloaded guard is not installed twice');
my $correct=bless {id=>18,chrom=>'19'},'Exon';
my $wrong=bless {id=>19,chrom=>'10'},'Exon';
my $ea=bless {selected=>$correct},'Adaptor';
my $broker=bless {db=>bless({ea=>$ea},'DB')},'Bio::Vega::AnnotationBroker';
my $exon=bless {id=>18,chrom=>'19',previous=>$wrong},'Exon';
my $gene=bless {exons=>[$exon]},'Gene';
$broker->fetch_new_stable_ids_or_prefetch_latest_db_components($gene);
is($calls,1,'normal installed prefetch is still executed');
is($exon->last_db_version->dbID,18,'wrong-chromosome predecessor replaced with same-chromosome exon');
my $count=$ea->{queries};
$broker->fetch_new_stable_ids_or_prefetch_latest_db_components($gene);
is($ea->{queries},$count,'already matching exon lookup is unchanged');
my $new=bless {id=>99,chrom=>'19'},'Exon';
$broker->fetch_new_stable_ids_or_prefetch_latest_db_components(bless({exons=>[$new]},'Gene'));
ok(!defined $new->last_db_version,'new exons stay new');
is($ea->{queries},$count,'new exons do not trigger fallback selection');
ok(!LeapExonLocationGuard::same_location($correct,bless({chrom=>'19',strand=>1},'Exon')),'wrong strand rejected');
ok(!LeapExonLocationGuard::same_location($correct,bless({chrom=>'19',assembly=>'GRCh37'},'Exon')),'wrong assembly rejected');
$ea->{missing}=1;
eval {LeapExonLocationGuard::choose($ea,$exon,$wrong)};
like($@,qr/No same-location/,'missing matching exon fails; wrong exon is never accepted');
delete $ea->{missing};$ea->{ambiguous}=1;
eval {LeapExonLocationGuard::choose($ea,$exon,$wrong)};
like($@,qr/ambiguous/,'ambiguous reference sequence fails');
delete $ea->{ambiguous};
my $positive=bless {id=>18,chrom=>'19',strand=>1},'Exon';
$ea->{selected}=$positive;
$ea->{desired_location}=['19','chromosome','GRCh38',1];
my $positive_exon=bless {id=>18,chrom=>'19',strand=>1,previous=>bless({chrom=>'10',strand=>1},'Exon')},'Exon';
$broker->fetch_new_stable_ids_or_prefetch_latest_db_components(bless({exons=>[$positive_exon]},'Gene'));
is($positive_exon->last_db_version,$positive,'positive-strand mismatch is corrected through the same installed prefetch');
is($positive_exon->{id},18,'guard preserves the original exon record identity');
open my $worker,'<',$ARGV[1] or die $!;
my $text=do {local $/;<$worker>};close $worker;
my ($helper)=$text=~/# BEGIN ROLLBACK_HELPER\n(.*?)# END ROLLBACK_HELPER/s;
eval $helper;die $@ if $@;
my $current=bless {id=>20},'Gene';my $previous=bless {id=>10},'Gene';
rollback_pair(bless({},'GA'),{},$current,$previous);
is_deeply(\@events,['lock','work','remove:20','resurrect:10','unlock'],'normal Otter rollback is locked and uses exact gene objects');
@events=();eval {rollback_pair(bless({fail=>1},'GA'),{},$current,$previous)};
like($@,qr/rollback failed/,'rollback failures propagate');
is_deeply(\@events,['lock','work','remove:20','unlock'],'failed removal does not resurrect and always attempts unlock');
done_testing;
