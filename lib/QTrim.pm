package QTrim;
use strict;
use warnings;
use Exporter 'import';
our @EXPORT_OK = qw(trim_quality read_fastq);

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

1;
