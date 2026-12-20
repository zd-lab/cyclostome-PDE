# Genome evaluation, annotation and depth comparisons

These scripts cover selected steps after scaffolding. The Perl and Python utilities retain the study calculations. The Bash scripts consolidate commands from species-specific jobs, accept input paths and thread counts and write to new directories. Run from this directory on Linux with GNU coreutils and the tools for the step of interest on PATH. Each example is independent. Use paths without spaces when working with third-party launchers.

## Assembly statistics

```bash
python n50_n90.py assembly.fa
python count_gaps.py assembly.fa
perl calculate_gc_content.pl --input assembly.fa --output gc.txt
```

The Python utilities use Biopython. N50 and N90 refer to FASTA records including gaps. Each contiguous run of uppercase N counts as one gap. GC uses the full sequence length including ambiguous bases. The GC utility also accepts gzip-compressed FASTA.

## Gene models and transcript support

```bash
bash mask.sh assembly.fa repeats.fa 8 masking
bash annotate.sh masked.fa homology.pep merged.bam species_tag annotation 16
bash extract_cds.sh longest.gff assembly.fa coding
bash transcript_support.sh transcripts.fasta db/swissprot masked.fa 16 support
```

- The masking command uses SeqKit and RepeatMasker with a species-specific repeat library and soft masking. The BRAKER3 example follows the hagfish command. Supply the appropriate masked assembly, protein evidence and aligned RNA-seq BAM. Use a writable AUGUSTUS configuration with a new species name. The hagfish job used a preselected set of scaffolds of at least 100 kb.
- `extract_cds.sh` requires gffread and an already curated longest-transcript annotation matching the assembly. It writes proteins and CDS separately.
- `transcript_support.sh` starts with rnaSPAdes transcripts and a local Swiss-Prot BLAST protein database prefix. It runs CD-HIT-EST, SeqKit, TransDecoder.LongOrfs, BLASTp, minimap2 and samtools. TransDecoder suffixes beginning with `.p` are removed from hit IDs. The retained sequences are full transcripts despite the historical filename `supported.cds`. Inspect `transcripts.bam` and `unmapped.txt`. The script does not estimate expression.

## Assembly comparisons

```bash
bash compare_assemblies.sh testis_chromosomes.fa muscle_chromosomes.fa 10000 comparison
```

Supply the exact FASTA subsets and minimum alignment length in bases for the comparison of interest. The wrapper uses MUMmer 4 with `nucmer --mum` and `delta-filter -i 90`. A misspelling of the filter executable in one shell file has been corrected. The general lamprey comparison used 10,000 bp. The targeted hagfish scaffold comparison used 90,000 bp. Read `comparison.filtered.delta` in the new output directory.

## Low-copy analysis

```bash
bash map_ont.sh testis.fa testis.fastq.gz 16 testis_ont
bash map_ont.sh testis.fa muscle.fastq.gz 16 muscle_ont
bash difcover_low_copy.sh Ebu_testis_muscle "$DIFCOVER" \
    testis_ont/primary.sorted.bam muscle_ont/primary.sorted.bam testis_muscle
```

The long-read example uses NGMLR 0.2.7 and samtools. It excludes unmapped, secondary and supplementary alignments (`-F 2308`) and requires MAPQ ≥ 5. Both libraries must use the same reference. For the muscle–liver comparison, supply the corresponding sorted short-read BAMs aligned with BWA-MEM. Do not use the ONT mapping command for short reads.

Set `DIFCOVER` to the installed `dif_cover_scripts` directory of DifCover 3.0.1 with its compiled window program and R/DNAcopy dependencies. The wrapper runs the union, window, segmentation and enriched-fragment steps. The first sample is the numerator. The values below are from the archived launch scripts and match the stored segmentation filenames.

| Profile | Sample 1 | Sample 2 | Depth 1 | Depth 2 | Target valid bases | Minimum span (bp) | Adjustment |
|---|---|---|---|---|---:|---:|---:|
| `Ebu_testis_muscle` | Testis | Muscle | 16–150 | 15–138 | 500 | 500 | 0.923 |
| `Lmo_testis_muscle` | Testis | Muscle | 12–114 | 12–109 | 1,000 | 500 | 0.951 |
| `Ebu_muscle_liver` | Muscle | Liver | 47–426 | 50–450 | 500 | 500 | 1.04 |

All three profiles use an enrichment threshold of 2 on the adjusted log2 scale. The target count and minimum span are distinct settings. The muscle–liver spike-in analysis in [validation](../validation/) estimates its own normalization from reference windows. That analysis also requires the interval-length files (`*.DNAcopyout.len`) from the separate DifCover length calculation.

## Interval checks

```bash
perl merge_intervals.pl selected.tsv merged.tsv
perl check_intervals.pl gene_spans.tsv merged.tsv > contained.tsv
```

Use headerless, whitespace-delimited records starting with sequence ID, start and end. Prepare the selected intervals in genomic order. The merge joins consecutive records only when the next start equals the previous end on the same sequence. The second utility prints entire gene records fully contained in at least one merged interval. Both inputs must use the same coordinate convention. The scripts perform no coordinate conversion.
