use strict;
use warnings;
use Test::More;
use FindBin qw($Bin);
use lib "$Bin/../lib";
use QTrim qw(trim_quality read_fastq process_single process_paired);

my ($seq, $qual) = trim_quality('ACGTACGTACGT', 'IIIIIIII####', 20, 4, 33);
is($seq, 'ACGTACG', 'sliding window cuts at first failing window');
is(length($qual), 7, 'quality trimmed in lockstep');
is((trim_quality('ACGT', '!!!!', 20, 4, 33))[0], '', 'first failing window trims everything');
is((trim_quality('ACGT', 'IIII', 20, 10, 33))[0], 'ACGT', 'window clamps to read length');
is((trim_quality('ACGT', 'IIII', 20, 2, 33))[0], 'ACGT', 'all-passing read stays intact');
is((trim_quality('ACGT', 'hhhh', 20, 4, 64))[0], 'ACGT', 'phred64 offset supported');
eval { trim_quality('ACGT', 'III', 20, 4, 33) };
like($@, qr/mismatch/, 'length mismatch rejected');
eval { trim_quality('ACGT', 'IIII', 20, 0, 33) };
like($@, qr/window/, 'zero window rejected');
eval { trim_quality('ACGT', 'IIII', 100, 4, 33) };
like($@, qr/cutoff/, 'cutoff above 93 rejected');
eval { trim_quality('ACGT', 'IIII', 20, 4, 50) };
like($@, qr/offset/, 'unknown offset rejected');
eval { trim_quality('ACGT', '!!!!', 20, 4, 64) };
like($@, qr/out of range/, 'phred64 below zero rejected');

my $crlf = "\@r1 desc\r\nACGT\r\n+r1 desc\r\nIIII\r\n";
open my $cfh, '<', \$crlf or die "open crlf: $!";
my $rec = read_fastq($cfh);
is($rec->{header}, '@r1 desc', 'CRLF header stripped');
is($rec->{seq}, 'ACGT', 'CRLF sequence parsed');
is($rec->{plus}, '+r1 desc', 'plus line description preserved');
is($rec->{qual}, 'IIII', 'CRLF quality parsed');
ok(!defined read_fastq($cfh), 'EOF returns undef');
close $cfh;

my $trunc = "\@r1\nACGT\n+\n";
open my $tfh, '<', \$trunc or die "open truncated: $!";
eval { read_fastq($tfh) };
like($@, qr/truncated/, 'truncated record rejected');
close $tfh;
my $bad = "r1\nACGT\n+\nIIII\n";
open my $bfh, '<', \$bad or die "open bad: $!";
eval { read_fastq($bfh) };
like($@, qr/invalid FASTQ header/, 'non-@ header rejected');
close $bfh;

my $single_in =
    "\@a\nACGTACGTAC\n+\nIIIIIIIIII\n" .
    "\@b\nACGT\n+\nIIII\n" .
    "\@c\nACGTACGT\n+\nIIII####\n";
my $out = '';
open my $sin, '<', \$single_in or die "open input: $!";
open my $sout, '>', \$out or die "open output: $!";
my $sstats = process_single(fh => $sin, out => $sout, cutoff => 20, window => 4, minlen => 6);
close $sout;
close $sin;
is($sstats->{reads}, 3, 'single reads counted');
is($sstats->{kept}, 1, 'single kept count');
is($sstats->{discarded}, 2, 'short and low-quality reads discarded');
is($sstats->{bases_in}, 22, 'single bases in');
is($sstats->{bases_out}, 10, 'single bases out');
is($out, "\@a\nACGTACGTAC\n+\nIIIIIIIIII\n", 'only passing single record emitted');
eval { process_single(fh => $sin, out => $sout, minlen => -1) };
like($@, qr/minlen must be/, 'negative minlen rejected');

my $r1_in =
    "\@p1/1\nACGTACGT\n+\nIIIIIIII\n" .
    "\@p2/1\nTTTTTTTTTT\n+\nIIIIII####\n" .
    "\@p3/1\nGGGGGGGG\n+\nIIIIIIII\n";
my $r2_in =
    "\@p1/2\nTGCATGCA\n+\nIIIIIIII\n" .
    "\@p2/2\nCCCCCCCC\n+\nIIIIIIII\n" .
    "\@p3/2\nAAAATTTTGGGG\n+\nIIIIIIII####\n";
my ($o1, $o2) = ('', '');
open my $in1, '<', \$r1_in or die "open r1: $!";
open my $in2, '<', \$r2_in or die "open r2: $!";
open my $out1, '>', \$o1 or die "open out1: $!";
open my $out2, '>', \$o2 or die "open out2: $!";
my $pstats = process_paired(fh1 => $in1, fh2 => $in2, out1 => $out1, out2 => $out2,
    cutoff => 20, window => 4, minlen => 8);
close $_ for $in1, $in2, $out1, $out2;
is($pstats->{reads}, 3, 'three pairs counted');
is($pstats->{kept}, 1, 'one pair kept');
is($pstats->{discarded}, 2, 'pairs with a short trimmed mate discarded');
is($pstats->{bases_in}, 54, 'paired bases in counts both mates');
is($pstats->{bases_out}, 16, 'paired bases out counts kept mates');
is($o1, "\@p1/1\nACGTACGT\n+\nIIIIIIII\n", 'mate one output is synchronized');
is($o2, "\@p1/2\nTGCATGCA\n+\nIIIIIIII\n", 'mate two output is synchronized');

my $m1 = "\@x/1\nACGTACGT\n+\nIIIIIIII\n\@y/1\nACGTACGT\n+\nIIIIIIII\n";
my $m2 = "\@x/2\nACGTACGT\n+\nIIIIIIII\n";
my ($mo1, $mo2) = ('', '');
open my $mi1, '<', \$m1 or die "open m1: $!";
open my $mi2, '<', \$m2 or die "open m2: $!";
open my $mo1fh, '>', \$mo1 or die "open mo1: $!";
open my $mo2fh, '>', \$mo2 or die "open mo2: $!";
eval { process_paired(fh1 => $mi1, fh2 => $mi2, out1 => $mo1fh, out2 => $mo2fh, cutoff => 20, window => 4, minlen => 8) };
like($@, qr/different record counts/, 'unequal mate record counts rejected');
close $_ for $mi1, $mi2, $mo1fh, $mo2fh;
done_testing();
