#!/usr/bin/env perl
use strict;
use warnings;

# Check if the correct number of arguments are provided
if (@ARGV != 2) {
    die "Usage: $0 <A_file> <B_file>\n";
}

my ($a_file, $b_file) = @ARGV;

# Read B file and store the intervals in a hash
my %b_intervals;
open my $b_fh, '<', $b_file or die "Could not open '$b_file': $!\n";
while (<$b_fh>) {
    chomp;
    my ($chr, $start, $end) = split;
    push @{$b_intervals{$chr}}, [$start, $end];
}
close $b_fh;

# Process A file and check if intervals are contained in B file
open my $a_fh, '<', $a_file or die "Could not open '$a_file': $!\n";
while (<$a_fh>) {
    chomp;
    my ($chr, $a_start, $a_end) = split;

    # Check if the chromosome exists in B file
    if (exists $b_intervals{$chr}) {
        foreach my $interval (@{$b_intervals{$chr}}) {
            my ($b_start, $b_end) = @$interval;
            if ($a_start >= $b_start && $a_end <= $b_end) {
                print "$_\n";
                last;
            }
        }
    }
}
close $a_fh;
