#!/usr/bin/perl

use strict;
use warnings;

if (@ARGV != 2) {
    die "Usage: $0 input_file output_file\n";
}

my ($input_file, $output_file) = @ARGV;

open my $input_fh, '<', $input_file or die "Cannot open input file: $!";

open my $output_fh, '>', $output_file or die "Cannot open output file: $!";

my @merged_lines;

while (<$input_fh>) {
    chomp;
    my @fields = split /\t/;

    if (@merged_lines && $fields[0] eq $merged_lines[-1][0] && $fields[3] eq $merged_lines[-1][3] &&
        $fields[1] - $merged_lines[-1][2] <= 500) {

        $merged_lines[-1][4] += $fields[4];
        $merged_lines[-1][2] = $fields[2];
        $merged_lines[-1][5]++;
    } else {
        push @merged_lines, [@fields, 1];
    }
}

close $input_fh;

foreach my $line (@merged_lines) {
    $line->[4] /= $line->[5] if $line->[5] > 1;

    print $output_fh join("\t", @{$line}[0..4]), "\n";
}

close $output_fh;

print "Merge completed. Results written to $output_file\n";
