#!/usr/bin/env perl
use strict;
use warnings;

if (@ARGV != 2) {
    die "Usage: $0 <input_file> <output_file>\n";
}

my ($input_file, $output_file) = @ARGV;

open(my $in, '<', $input_file) or die "Could not open input file '$input_file': $!";
open(my $out, '>', $output_file) or die "Could not open output file '$output_file': $!";

my $counter = 1;

while (my $line = <$in>) {
    chomp $line;
    my $kmer = $line;
    my $quality = 'I' x length($kmer);

    # 写入FASTQ格式
    print $out "\@kmer_$counter\n$kmer\n+\n$quality\n";
    $counter++;
}

close($in);
close($out);

print "Conversion completed. Output written to '$output_file'.\n";
