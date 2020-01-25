package QTrim;
use strict;
use warnings;
use Exporter 'import';
our @EXPORT_OK = qw(trim_quality);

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

1;
