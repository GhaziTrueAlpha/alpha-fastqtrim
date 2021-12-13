#!/usr/bin/env perl
use strict;
use warnings;
use FindBin qw($Bin);
use lib "$Bin/lib";
use Getopt::Long qw(GetOptions);
use QTrim qw(process_single);

my %opt = (cutoff => 20, window => 4, minlen => 30);
my $ok = GetOptions(
    'cutoff=i' => \$opt{cutoff},
    'window=i' => \$opt{window},
    'minlen=i' => \$opt{minlen},
);
if (!$ok || @ARGV != 1) {
    print STDERR "Usage: qtrim.pl [--cutoff N] [--window N] [--minlen N] reads.fastq\n";
    exit 2;
}
open my $in, '<', $ARGV[0] or die "cannot open $ARGV[0]: $!\n";
my $stats = process_single(
    fh => $in, out => \*STDOUT,
    cutoff => $opt{cutoff}, window => $opt{window}, minlen => $opt{minlen},
);
print STDERR join(' ', map { $_ . '=' . $stats->{$_} } qw(reads kept discarded bases_in bases_out)), "\n";
