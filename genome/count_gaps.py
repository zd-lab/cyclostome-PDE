from Bio import SeqIO
import sys
import re

def count_gaps(sequence, gap_char='N'):
    gap_lengths = []
    gaps = re.finditer(f"{gap_char}+", str(sequence))
    for gap in gaps:
        gap_lengths.append(len(gap.group()))
    return gap_lengths

def main(fasta_file, gap_char='N'):
    total_gap_count = 0
    total_gap_length = 0
    gap_lengths_per_sequence = []

    for record in SeqIO.parse(fasta_file, "fasta"):
        gap_lengths = count_gaps(record.seq, gap_char)
        gap_count = len(gap_lengths)
        gap_length = sum(gap_lengths)

        total_gap_count += gap_count
        total_gap_length += gap_length
        gap_lengths_per_sequence.append((record.id, gap_count, gap_lengths))

    print(f"Total number of gaps: {total_gap_count}")
    print(f"Total length of gaps: {total_gap_length}")
    print("\nDetails per sequence:")
    for seq_id, gap_count, lengths in gap_lengths_per_sequence:
        print(f"{seq_id}: {gap_count} gaps, lengths: {lengths}")

if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("Usage: python count_gaps.py <genome.fasta> [gap_char]")
        sys.exit(1)

    fasta_file = sys.argv[1]
    gap_char = sys.argv[2] if len(sys.argv) > 2 else 'N'
    main(fasta_file, gap_char)
