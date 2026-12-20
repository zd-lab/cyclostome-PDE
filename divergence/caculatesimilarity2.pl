#!/usr/bin/perl
use strict;
use warnings;

# Check command-line arguments
if (@ARGV != 2) {
    die "Usage: $0 input_file output_file\n";
}

# Get input and output file names from command-line arguments
my ($input_file, $output_file) = @ARGV;

# Open input file
open my $input_fh, '<', $input_file or die "Cannot open input file $input_file: $!";

# Open output file
open my $output_fh, '>', $output_file or die "Cannot open output file $output_file: $!";

# Set gap penalties
my $gap_open_penalty = -2;
my $gap_extension_penalty = -1;

# Traverse each alignment
while (<$input_fh>) {
    my $line2=<$input_fh>;
    my $line3=<$input_fh>;
    my $line4=<$input_fh>;
    # Skip empty lines
    #next if $line =~ /^\s*$/;

    # Parse line data
    my ($id, $chr1, $start1, $end1, $chr2, $start2, $end2) = split /\t/, $_;
    print $chr1;
    my $seq1=uc($line2);
    my $seq2=uc($line3);
    # Ensure sequences are defined and not empty
    next unless defined $seq1 && defined $seq2 && length($seq1) && length($seq2);

    # Perform Needleman-Wunsch alignment and calculate similarity
    my ($aligned_seq1, $aligned_seq2, $similarity) = needleman_wunsch($seq1, $seq2, $gap_open_penalty, $gap_extension_penalty);

    # Output results
    my $output_line = join("\t",
        "[$id]",
        $chr1,
        $start1,
        $end1,
        $chr2,
        $start2,
        $end2,
        $similarity
    );

    print $output_fh "$output_line\n";
}

close $input_fh;
close $output_fh;

print "Similarity calculations completed. Results written to $output_file\n";

sub needleman_wunsch {
    my ($seq1, $seq2, $gap_open_penalty, $gap_extension_penalty) = @_;

    my $len1 = length $seq1;
    my $len2 = length $seq2;

    # Check for zero length
    return ("", "", 0) if $len1 == 0 || $len2 == 0;

    my @matrix;

    # Initialize the matrix
    for my $i (0 .. $len1) {
        $matrix[$i][0] = $i * $gap_extension_penalty;
    }

    for my $j (0 .. $len2) {
        $matrix[0][$j] = $j * $gap_extension_penalty;
    }

    # Fill in the matrix
    for my $i (1 .. $len1) {
        for my $j (1 .. $len2) {
            my $match = $matrix[$i - 1][$j - 1] + (substr($seq1, $i - 1, 1) eq substr($seq2, $j - 1, 1) ? 1 : -1);
            my $delete = $matrix[$i - 1][$j] + ($j == $len2 ? $gap_open_penalty : $gap_extension_penalty);
            my $insert = $matrix[$i][$j - 1] + ($i == $len1 ? $gap_open_penalty : $gap_extension_penalty);

            $matrix[$i][$j] = max($match, $delete, $insert);
        }
    }

    # Trace back to get aligned sequences
    my $i = $len1;
    my $j = $len2;
    my $aligned_seq1 = "";
    my $aligned_seq2 = "";

    while ($i > 0 || $j > 0) {
        if ($i > 0 && $j > 0 && $matrix[$i][$j] == $matrix[$i - 1][$j - 1] + (substr($seq1, $i - 1, 1) eq substr($seq2, $j - 1, 1) ? 1 : -1)) {
            $aligned_seq1 = substr($seq1, $i - 1, 1) . $aligned_seq1;
            $aligned_seq2 = substr($seq2, $j - 1, 1) . $aligned_seq2;
            $i--;
            $j--;
        } elsif ($i > 0 && $matrix[$i][$j] == $matrix[$i - 1][$j] + ($j == $len2 ? $gap_open_penalty : $gap_extension_penalty)) {
            $aligned_seq1 = substr($seq1, $i - 1, 1) . $aligned_seq1;
            $aligned_seq2 = "-" . $aligned_seq2;
            $i--;
        } else {
            $aligned_seq1 = "-" . $aligned_seq1;
            $aligned_seq2 = substr($seq2, $j - 1, 1) . $aligned_seq2;
            $j--;
        }
    }

    # Calculate similarity as the number of matches divided by the alignment length
    my $alignment_length = length($aligned_seq1);
    my $matches = 0;

    for my $i (0 .. $alignment_length - 1) {
        $matches++ if substr($aligned_seq1, $i, 1) eq substr($aligned_seq2, $i, 1);
    }

    my $similarity = $matches / $alignment_length;

    return ($aligned_seq1, $aligned_seq2, $similarity);
}

sub max {
    my ($a, $b, $c) = @_;
    my $max = $a;
    $max = $b if $b > $max;
    $max = $c if $c > $max;
    return $max;
}
