#!/usr/bin/env perl
# Private bridge for the upload trial. stdout contains credentials and must only
# be captured by the runner, never piped to a report or printed to a terminal.
use strict;
use warnings;
use Getopt::Long;
use JSON::PP;
use Bio::Otter::Lace::Defaults;
use Bio::Otter::Server::Config;

my $dataset_name;
GetOptions('dataset=s' => \$dataset_name) or exit 2;
unless (defined($dataset_name) && length($dataset_name)) {
    print STDERR "ERROR: Provide --dataset for the configured Otter dataset.\n";
    exit 2;
}

sub connection_for {
    my ($dataset, $prefix) = @_;
    my %connection;
    foreach my $field ([host=>'HOST'], [port=>'PORT'], [user=>'USER'],
                       [password=>'PASS'], [database=>'DBNAME']) {
        my ($key, $method) = @$field;
        $method = $prefix.$method;
        $connection{$key} = $dataset->$method;
    }
    $connection{'password'} = '' unless defined $connection{'password'};
    $connection{'port'} = 3306 unless defined $connection{'port'} && length($connection{'port'});
    $connection{'dialect'} = 'mysql';
    return \%connection;
}

my $snapshot;
my $ok = eval {
    # Configuration errors can include database values. Suppress diagnostics
    # here and let the runner report a fixed, credential-safe error instead.
    local $SIG{'__WARN__'} = sub {};
    local *STDOUT;
    open STDOUT, '>', \my $discard or die "Cannot suppress configuration output";
    my $dataset = Bio::Otter::Server::Config->SpeciesDat->dataset($dataset_name)
        or die "No dataset";
    $snapshot = {
        connection => connection_for($dataset, ''),
        dna_connection => $dataset->DNA_DBNAME ? connection_for($dataset, 'DNA_') : undef,
        read_only => $dataset->READONLY ? JSON::PP::true : JSON::PP::false,
    };
    1;
};
unless ($ok) {
    print STDERR "ERROR: Cannot resolve Otter dataset; check the dataset name and server environment.\n";
    exit 2;
}
print JSON::PP->new->canonical->encode($snapshot), "\n";
