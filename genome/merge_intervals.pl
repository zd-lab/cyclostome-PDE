#!/usr/bin/env perl
use strict;
use warnings;

# Check if the correct number of arguments are provided
if (@ARGV != 2) {
    die "Usage: $0 <input_file> <output_file>\n";
}

my ($input_file, $output_file) = @ARGV;

# Open input and output files
open my $in_fh, '<', $input_file or die "Could not open '$input_file': $!\n";
open my $out_fh, '>', $output_file or die "Could not open '$output_file': $!\n";

# Read the first line to initialize
my $previous_line = <$in_fh>;
exit 0 unless defined $previous_line;
chomp $previous_line;
my ($prev_chr, $prev_start, $prev_end) = split(/\s+/, $previous_line);

while (my $current_line = <$in_fh>) {
    chomp $current_line;
    my ($curr_chr, $curr_start, $curr_end) = split(/\s+/, $current_line);

    if ($curr_chr eq $prev_chr && $curr_start == $prev_end) {
        # Merge intervals
        $prev_end = $curr_end;
    } else {
        # Output the previous interval
        print $out_fh "$prev_chr\t$prev_start\t$prev_end\n";
        # Update previous interval to current
        ($prev_chr, $prev_start, $prev_end) = ($curr_chr, $curr_start, $curr_end);
    }
}

# Print the last interval
print $out_fh "$prev_chr\t$prev_start\t$prev_end\n";

# Close file handles
close $in_fh;
close $out_fh;
