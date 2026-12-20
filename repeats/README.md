# Repeat catalogue construction

Construct a separate library for each species. This module ends at the union of reference-derived repeats and selected de novo contigs. The union includes repeats found in somatic tissue.

## Abundant 31-mers

Use Bash on Linux, Python 3, Perl, Jellyfish 2.2.10 and Velvet 1.2.10. Supply canonical 31-mer databases for testis and muscle. For example, to count two libraries and then prepare the combined Velvet input once both databases exist:

```bash
jellyfish count -m 31 -C -s 10G -t 8 -o testis.jf <(gzip -dc testis_R1.fq.gz) <(gzip -dc testis_R2.fq.gz)
jellyfish count -m 31 -C -s 10G -t 8 -o muscle.jf <(gzip -dc muscle_R1.fq.gz) <(gzip -dc muscle_R2.fq.gz)
bash prepare_kmers.sh testis.jf muscle.jf 150 138 Ebu
```

The last command uses the archived *E. burgeri* count cutoffs, in testis and muscle order. The study criterion was three times modal coverage. The code takes explicit inclusive cutoffs and does not estimate the mode. For *L. morii*, both constants in the archived filter were 630. Only the muscle filter was active in that copy, which expected a pre-existing testis list. Verify the testis threshold against the input histogram before rebuilding that list. Each retained 31-mer appears once per tissue, so a 31-mer present in both lists contributes two FASTQ records. The quality string is synthetic.

The wrapper runs `velveth` with a hash length of 29 and stops there. The archived commands do not establish the exact `velvetg` options for the combined input. Use the archived combined assembly where available. A fresh run with `velvetg Ebu/velvet_kmer` uses default settings and may yield different contigs.

## Union with the EDTA library

Supply the combined Velvet contigs, the germline assembly repeat library from EDTA 2.1.3, and the corresponding BLAST+ tabular output. The original search used `blastn -word_size 17 -outfmt 6` with the contigs as queries and the EDTA sequences as the database. The following step uses Python 3 with Biopython.

```bash
python build_union.py contigs.fa hits.tsv EDTA.TElib.fa union_repeats_set.fa
```

The filter evaluates each BLAST row independently. A contig is retained if **any** row has identity below 90% or alignment length below 80% of the contig length, even if another row passes both thresholds. The length is column 4 of the default BLAST table. The script then adds contigs without hits, followed by the entire EDTA library, in that order. Each selected contig ID is emitted once. This step performs no clustering or sequence deduplication. Check that the BLAST search completed successfully because an empty file will admit all contigs.
