use strict;
use warnings;
use Test::More;
use File::Temp qw(tempfile);
use JSON::PP;

my $path = shift or die 'Expected uploader';
open my $script, '<', $path or die $!;
my $text = do {local $/; <$script>};
my ($helpers) = $text =~ /# BEGIN JSON_CONNECTION_HELPERS\n(.*?)# END JSON_CONNECTION_HELPERS/s;
die 'Missing JSON helper block' unless $helpers;
eval $helpers; die $@ if $@;

sub input {
  my ($value) = @_;
  my ($fh, $filename) = tempfile();
  print $fh ref($value) ? JSON::PP->new->encode($value) : $value;
  close $fh;
  return $filename;
}
my $valid = {host=>'private-db-host', port=>3306, user=>'private-user', password=>'private-password', database=>'private-database', dialect=>'mysql'};
my $connection = leap_load_connection(input($valid));
is_deeply($connection, {map {$_=>$valid->{$_}} qw(host port user password database)}, 'load connection without exposing values');
my %aliases = %$valid;
$aliases{dbname} = delete $aliases{database};
$aliases{pass} = delete $aliases{password};
is_deeply(leap_load_connection(input(\%aliases)), $connection, 'legacy JSON key aliases');
my %empty = %$valid; $empty{password} = '';
is(leap_load_connection(input(\%empty))->{password}, '', 'empty password accepted');
for my $bad ('{"password":"private-password",', '[]', 'null'){
  eval {leap_load_connection(input($bad))};
  like($@, qr/Invalid database secrets/, 'malformed JSON rejected');
  unlike($@, qr/private-password/, 'decoder fragments do not expose secrets');
}
for my $change ({host=>''}, {host=>123}, {user=>123}, {password=>123}, {port=>0}, {port=>65536}, {port=>JSON::PP::true}, {password=>undef},
                {database=>[]}, {dialect=>'sqlite'}, {dbname=>'conflicting'}, {pass=>'conflicting'}){
  eval {leap_load_connection(input({%$valid, %$change}))};
  ok($@, 'invalid connection rejected');
  unlike($@, qr/private-password|private-database|private-user/, 'validation diagnostic is credential-safe');
}
my $redacted = leap_redact_connection_text(join(' ', values %$connection), $connection);
unlike($redacted, qr/private-|3306/, 'all connection values redacted');

{
  package Bio::Vega::DBSQL::DBAdaptor;
  our @calls;
  sub new {my ($class, %args)=@_; push @calls,\%args; bless {},$class}
  sub dnadb {$_[0]{dna}=$_[1] if @_>1; $_[0]{dna}}
  package Bio::EnsEMBL::DBSQL::DBAdaptor;
  our @calls;
  sub new {my ($class,%args)=@_;push @calls,\%args;bless {},$class}
}
$INC{'Bio/Vega/DBSQL/DBAdaptor.pm'}=1;
$INC{'Bio/EnsEMBL/DBSQL/DBAdaptor.pm'}=1;
my $adaptor = leap_json_adaptor($connection);
is($Bio::Vega::DBSQL::DBAdaptor::calls[-1]{'-dbname'}, $valid->{database}, 'JSON target, not an Otter dataset target');
is($Bio::Vega::DBSQL::DBAdaptor::calls[-1]{'-group'}, 'otter', 'normal Otter adaptor group');
ok(!$adaptor->dnadb, 'annotation database supplies DNA by default');
my $with_dna = leap_json_adaptor($connection, {%$connection, database=>'separate-dna'});
isa_ok($with_dna->dnadb, 'Bio::EnsEMBL::DBSQL::DBAdaptor');
is($Bio::EnsEMBL::DBSQL::DBAdaptor::calls[-1]{'-dbname'}, 'separate-dna', 'separate DNA connection');
done_testing();
