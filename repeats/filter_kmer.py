"""Keep each canonical k-mer whose Jellyfish count reaches the supplied cutoff."""
import argparse


def filter_abundant_kmers(input_file, output_file, threshold):
    with open(input_file, 'r') as infile, open(output_file, 'w') as outfile:
        for line in infile:
            kmer, count = line.strip().split()
            count = int(count)
            if count >= threshold:
                outfile.write(f"{kmer}\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dump", help="Jellyfish dump -c output")
    parser.add_argument("output", help="one k-mer per line")
    parser.add_argument("threshold", type=int, help="inclusive count cutoff")
    args = parser.parse_args()
    if args.threshold < 1:
        parser.error("the count cutoff must be positive")
    filter_abundant_kmers(args.dump, args.output, args.threshold)
