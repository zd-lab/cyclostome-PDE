from Bio import SeqIO
import sys

def calculate_n50_n90(lengths, target_fraction):
    cumulative_length = 0
    total_length = sum(lengths)
    target_length = total_length * target_fraction

    for length in sorted(lengths, reverse=True):
        cumulative_length += length
        if cumulative_length >= target_length:
            return length

def main(fasta_file):
    lengths = []

    # Read the sequences and store their lengths
    for record in SeqIO.parse(fasta_file, "fasta"):
        lengths.append(len(record.seq))

    # Calculate N50 and N90
    n50 = calculate_n50_n90(lengths, 0.5)
    n90 = calculate_n50_n90(lengths, 0.9)

    print(f"N50: {n50}")
    print(f"N90: {n90}")

if __name__ == "__main__":
    if len(sys.argv) != 2:
        print("Usage: python n50_n90.py <genome.fasta>")
        sys.exit(1)

    fasta_file = sys.argv[1]
    main(fasta_file)
