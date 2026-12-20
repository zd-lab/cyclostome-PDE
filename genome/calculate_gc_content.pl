#!/usr/bin/env perl
use strict;
use warnings;
use Getopt::Long;

my ($input_file, $output_file);

GetOptions(
    "input=s"  => \$input_file,
    "output=s" => \$output_file
) or die "Error in command line arguments\n";

unless ($input_file && $output_file) {
    die "Usage: perl $0 --input <FILENAME.fa or FILENAME.fa.gz> --output <OUTPUT.txt>\n";
}

my $fh;
if ($input_file =~ /\.gz$/) {
    open($fh, '-|', 'gzip', '-dc', '--', $input_file) or die "Cannot open gzip file $input_file: $!\n";
} else {
    open($fh, '<', $input_file) or die "Cannot open file $input_file: $!\n";
}

my %gc_content;
my $current_chromosome = '';
my $total_gc = 0;
my $total_length = 0;

while (my $line = <$fh>) {
    chomp $line;
    if ($line =~ /^>(\S+)/) {
        $current_chromosome = $1;
        $gc_content{$current_chromosome} = { gc => 0, length => 0 };
    } elsif ($current_chromosome) {
        my $length = length($line);
        my $gc_count = ($line =~ tr/GCgc/GCgc/);
        $gc_content{$current_chromosome}{gc} += $gc_count;
        $gc_content{$current_chromosome}{length} += $length;
        $total_gc += $gc_count;
        $total_length += $length;
    }
}

close $fh or die "Input stream error\n";
die "Empty FASTA\n" unless $total_length;

open my $out, '>', $output_file or die "Cannot open output file $output_file: $!\n";
printf $out "Total GC Content: %.2f%%\n", $total_gc / $total_length * 100;
foreach my $chr (sort keys %gc_content) {
    if ($gc_content{$chr}{length} > 0) {
        printf $out "GC Content for %s: %.2f%%\n", $chr, $gc_content{$chr}{gc} / $gc_content{$chr}{length} * 100;
    }
}
close $out;

print "GC content calculation completed. Results saved to $output_file\n";
