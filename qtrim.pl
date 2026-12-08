#!/usr/bin/env perl
use strict;
use warnings;
use FindBin qw($Bin);
use lib "$Bin/lib";
use Getopt::Long qw(GetOptions);
use QTrim qw(process_single process_paired);

my %opt = (cutoff => 20, window => 4, minlen => 30, offset => 33, paired => 0, help => 0, version => 0);
my $ok = GetOptions(
    'cutoff=i' => \$opt{cutoff},
    'window=i' => \$opt{window},
    'minlen=i' => \$opt{minlen},
    'offset=i' => \$opt{offset},
    'paired' => \$opt{paired},
    'out1=s' => \$opt{out1},
    'out2=s' => \$opt{out2},
    'help|h' => \$opt{help},
    'version|V' => \$opt{version},
);
usage(2) unless $ok;
usage(0) if $opt{help};
if ($opt{version}) {
    print "qtrim.pl 1.0.0\n";
    exit 0;
}

my $exit = eval {
    my $stats;
    if ($opt{paired}) {
        die "paired mode needs --out1 FILE --out2 FILE and two input FASTQ files\n"
            unless defined $opt{out1} && defined $opt{out2} && @ARGV == 2;
        die "STDIN '-' is not supported in paired mode\n" if grep { $_ eq '-' } @ARGV;
        open my $in1, '<', $ARGV[0] or die "cannot open $ARGV[0]: $!\n";
        open my $in2, '<', $ARGV[1] or die "cannot open $ARGV[1]: $!\n";
        open my $out1, '>', $opt{out1} or die "cannot write $opt{out1}: $!\n";
        open my $out2, '>', $opt{out2} or die "cannot write $opt{out2}: $!\n";
        $stats = process_paired(
            fh1 => $in1, fh2 => $in2, out1 => $out1, out2 => $out2,
            cutoff => $opt{cutoff}, window => $opt{window}, minlen => $opt{minlen}, offset => $opt{offset},
        );
    } else {
        die "single-end mode takes exactly one input FASTQ file\n" unless @ARGV == 1;
        die "--out1/--out2 require --paired\n" if defined $opt{out1} || defined $opt{out2};
        my $in;
        if ($ARGV[0] eq '-') {
            $in = \*STDIN;
        } else {
            open $in, '<', $ARGV[0] or die "cannot open $ARGV[0]: $!\n";
        }
        $stats = process_single(
            fh => $in, out => \*STDOUT,
            cutoff => $opt{cutoff}, window => $opt{window}, minlen => $opt{minlen}, offset => $opt{offset},
        );
    }
    print STDERR join(' ', map { $_ . '=' . $stats->{$_} } qw(reads kept discarded bases_in bases_out)), "\n";
    0;
};
if (!defined $exit) {
    print STDERR "qtrim: $@";
    exit 1;
}
exit $exit;

sub usage {
    my ($code) = @_;
    my $text =
        "Usage: qtrim.pl [--cutoff N] [--window N] [--minlen N] [--offset 33|64] reads.fastq|-\n" .
        "       qtrim.pl --paired --out1 R1.trim.fastq --out2 R2.trim.fastq [options] R1.fastq R2.fastq\n" .
        "       qtrim.pl --version\n";
    if ($code == 0) {
        print STDOUT $text;
    } else {
        print STDERR $text;
    }
    exit $code;
}
