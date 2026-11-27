package LeapExonLocationGuard;
use strict;
use warnings;
use JSON::PP;

# Process-local wrapper: the installed Otter implementation still performs all
# normal ID allocation and versioning. Only a wrong-location exon prefetch is
# replaced before exons_diff can compare it.
my $installed;
sub location {
    my ($exon) = @_;
    my $slice = $exon->slice or die "Exon has no reference slice\n";
    my $cs = $slice->coord_system or die "Exon has no coordinate system\n";
    return [$exon->seq_region_name, $cs->name, $cs->version, $exon->seq_region_strand];
}
sub same_location {
    my ($a, $b) = @_;
    return JSON::PP->new->canonical->encode(location($a)) eq JSON::PP->new->canonical->encode(location($b));
}
sub choose {
    my ($adaptor, $exon, $previous) = @_;
    return $previous if $previous && same_location($exon, $previous);
    my $loc = location($exon);
    my $sth = $adaptor->dbc->prepare(
        'SELECT sr.seq_region_id FROM seq_region sr JOIN coord_system cs ON cs.coord_system_id=sr.coord_system_id WHERE sr.name=? AND cs.name=? AND cs.version <=> ?');
    $sth->execute(@$loc[0..2]);
    my @regions;
    while (my ($id) = $sth->fetchrow_array) { push @regions, $id; }
    $sth->finish;
    die "Missing or ambiguous exon reference sequence\n" unless @regions == 1;
    $sth = $adaptor->dbc->prepare(
        'SELECT e.exon_id FROM exon e WHERE e.stable_id=? AND e.seq_region_id=? AND e.seq_region_strand=? ORDER BY e.is_current DESC,e.modified_date DESC,e.exon_id DESC LIMIT 1');
    $sth->execute($exon->stable_id, $regions[0], $loc->[3]);
    my ($id) = $sth->fetchrow_array;
    $sth->finish;
    die "No same-location stored exon for ".$exon->stable_id."\n" unless defined $id;
    my $selected = $adaptor->fetch_by_dbID($id) or die "Cannot fetch selected exon\n";
    die "Selected exon is on the wrong reference sequence\n" unless same_location($exon, $selected);
    return $selected;
}
sub import {
    return if $installed++;
    require Bio::Vega::AnnotationBroker;
    my $original = Bio::Vega::AnnotationBroker->can('fetch_new_stable_ids_or_prefetch_latest_db_components')
        or die "Installed Otter lacks the expected exon-prefetch interface\n";
    no warnings 'redefine';
    no strict 'refs';
    *{'Bio::Vega::AnnotationBroker::fetch_new_stable_ids_or_prefetch_latest_db_components'} = sub {
        my ($self, $gene) = @_;
        $original->(@_);
        my $ea = $self->db->get_ExonAdaptor;
        foreach my $exon (@{$gene->get_all_Exons}) {
            my $previous = $exon->last_db_version;
            next unless $previous; # Genuine new exons remain new.
            next if same_location($exon, $previous);
            my $correct = choose($ea, $exon, $previous);
            $exon->last_db_version($correct);
            if (my $path = $ENV{'LEAP_EXON_GUARD_LOG'}) {
                open my $log, '>>', $path or die "Cannot write exon guard audit\n";
                print {$log} JSON::PP->new->canonical->encode({
                    gene=>$gene->stable_id, exon=>$exon->stable_id,
                    rejected_location=>location($previous), selected_location=>location($correct),
                    rejected_id=>$previous->dbID, selected_id=>$correct->dbID})."\n";
                close $log or die "Cannot close exon guard audit\n";
            }
        }
        return;
    };
}
1;
