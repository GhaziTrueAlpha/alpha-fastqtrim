package QTrim;
use strict;
use warnings;
use Exporter 'import';
our @EXPORT_OK = qw(trim_quality read_fastq process_single process_paired);

sub trim_quality {
    my ($seq, $qual, $cutoff, $window) = @_;
    $cutoff //= 20;
    $window //= 4;
    my $len = length($seq);
    die "sequence/quality length mismatch\n" if $len != length($qual);
    return ('', '') if $len == 0;
    $window = $len if $window > $len;
    my @q = map { ord($_) - 33 } split //, $qual;
    my $cut = $len;
    for my $start (0 .. $len - $window) {
        my $sum = 0;
        $sum += $q[$_] for $start .. $start + $window - 1;
        if ($sum / $window < $cutoff) {
            $cut = $start;
            last;
        }
    }
    return (substr($seq, 0, $cut), substr($qual, 0, $cut));
}

sub read_fastq {
    my ($fh) = @_;
    my $header = <$fh>;
    return undef unless defined $header;
    chomp $header;
    my $seq = <$fh>;
    my $plus = <$fh>;
    my $qual = <$fh>;
    die "truncated FASTQ record after: $header\n" unless defined $seq && defined $plus && defined $qual;
    chomp($seq, $plus, $qual);
    die "invalid FASTQ header: $header\n" unless $header =~ /^\@/;
    die "invalid FASTQ separator for $header\n" unless $plus =~ /^\+/;
    die "sequence/quality length mismatch for $header\n" unless length($seq) == length($qual);
    return { header => $header, seq => $seq, plus => $plus, qual => $qual };
}

sub process_single {
    my (%arg) = @_;
    my ($fh, $out) = @arg{qw(fh out)};
    my $cutoff = $arg{cutoff} // 20;
    my $window = $arg{window} // 4;
    my $minlen = $arg{minlen} // 30;
    my %stats = (reads => 0, kept => 0, discarded => 0, bases_in => 0, bases_out => 0);
    while (my $rec = read_fastq($fh)) {
        $stats{reads}++;
        $stats{bases_in} += length($rec->{seq});
        my ($seq, $qual) = trim_quality($rec->{seq}, $rec->{qual}, $cutoff, $window);
        if (length($seq) < $minlen) {
            $stats{discarded}++;
            next;
        }
        $stats{kept}++;
        $stats{bases_out} += length($seq);
        print {$out} $rec->{header}, "\n", $seq, "\n", $rec->{plus}, "\n", $qual, "\n";
    }
    return \%stats;
}

sub process_paired {
    my (%arg) = @_;
    my ($fh1, $fh2, $out1, $out2) = @arg{qw(fh1 fh2 out1 out2)};
    my $cutoff = $arg{cutoff} // 20;
    my $window = $arg{window} // 4;
    my $minlen = $arg{minlen} // 30;
    my %stats = (reads => 0, kept => 0, discarded => 0, bases_in => 0, bases_out => 0);
    while (1) {
        my $r1 = read_fastq($fh1);
        my $r2 = read_fastq($fh2);
        if (!defined $r1 && !defined $r2) { last; }
        die "paired FASTQ files have different record counts\n" unless defined $r1 && defined $r2;
        $stats{reads}++;
        $stats{bases_in} += length($r1->{seq}) + length($r2->{seq});
        my ($s1, $q1) = trim_quality($r1->{seq}, $r1->{qual}, $cutoff, $window);
        my ($s2, $q2) = trim_quality($r2->{seq}, $r2->{qual}, $cutoff, $window);
        if (length($s1) < $minlen || length($s2) < $minlen) {
            $stats{discarded}++;
            next;
        }
        $stats{kept}++;
        $stats{bases_out} += length($s1) + length($s2);
        print {$out1} $r1->{header}, "\n", $s1, "\n", $r1->{plus}, "\n", $q1, "\n";
        print {$out2} $r2->{header}, "\n", $s2, "\n", $r2->{plus}, "\n", $q2, "\n";
    }
    return \%stats;
}

1;
