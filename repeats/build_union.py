"""Combine selected Velvet contigs and the complete EDTA repeat library."""
import argparse
from pathlib import Path
from Bio import SeqIO

def parse_blast_results(blast_file, identity_threshold, length_fraction_threshold, seq_lengths):
    filtered_sequences = set()
    hits = set()
    with open(blast_file) as f:
        for line in f:
            parts = line.strip().split()
            query_id = parts[0]
            if query_id not in seq_lengths:
                raise ValueError(f"Unknown BLAST query ID: {query_id}")
            hits.add(query_id)
            identity = float(parts[2])
            alignment_length = int(parts[3])
            query_length = seq_lengths.get(query_id, 0)

            if identity < identity_threshold or alignment_length < length_fraction_threshold * query_length:
                filtered_sequences.add(query_id)

    return filtered_sequences, hits

def read_sequences(file):
    sequences = {}
    seq_lengths = {}
    for record in SeqIO.parse(file, "fasta"):
        if record.id in sequences:
            raise ValueError(f"Duplicate contig ID: {record.id}")
        sequences[record.id] = record
        seq_lengths[record.id] = len(record.seq)
    return sequences, seq_lengths

def filter_sequences(sequences, filtered_sequences):
    return [seq for seq in sequences.values() if seq.id in filtered_sequences]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("contigs", type=Path, help="Velvet contigs in FASTA format")
    parser.add_argument("blast", type=Path, help="blastn -outfmt 6, contigs as queries")
    parser.add_argument("edta", type=Path, help="EDTA repeat library used as the database")
    parser.add_argument("output", type=Path, help="new union FASTA")
    args = parser.parse_args()
    seqs, lengths = read_sequences(args.contigs)
    if not seqs:
        parser.error("contig FASTA contains no records")
    chosen, hits = parse_blast_results(args.blast, 90.0, 0.8, lengths)
    # The archived filter tests each row independently. The ID subtraction
    # step adds every contig absent from the entire BLAST output.
    unmatched = set(seqs).difference(hits)
    with args.edta.open() as reference, args.output.open("x") as out:
        SeqIO.write(filter_sequences(seqs, chosen), out, "fasta")
        SeqIO.write(filter_sequences(seqs, unmatched), out, "fasta")
        for line in reference:
            out.write(line)
    print(f"{len(seqs)} contigs, {len(chosen)} with a qualifying row, "
          f"{len(unmatched)} without a hit")


if __name__ == "__main__":
    main()
