# Validation of germline-restricted scaffolds and muscle-liver sensitivity

These study-specific scripts use the *Eptatretus burgeri* testis assembly, including scaffold IDs `Ebu_jing_chr_19` through `Ebu_jing_chr_26`. Run the commands from this directory on Linux. Use Python 3.10 or newer with NumPy, pysam, openpyxl and ReportLab. Install samtools on PATH with support for `faidx --fai-idx`. Keep Python assertions enabled. Use a fresh output directory for each run. The scripts expect the study assembly, named input files and original coordinate conventions. Sequence data and processed input files are external to this repository.

## GRS reconstruction and join support

Set `A` to the input directory and `O` to a new output directory. Supply the final reference `Ebu.jing.genome.final.fa` with its FASTA index, the pre-scaffolding contigs `genome.fa`, 3D-DNA files `genome.FINAL.assembly` and `genome.FINAL.fasta`, the RepeatMasker report `Ebu.jing.genome.final.fas.out`, Juicer `merged_nodups.txt` and a sorted, indexed testis long-read BAM. Preserve supplementary records and SA tags. The minimap2 settings for the BAM were `-ax map-ont -I 8G -K 1G --secondary=yes -Y -L`.

```bash
A=inputs/grs
O=results/grs
python3 grs/structure.py "$A" "$O"
python3 grs/translate.py "$A" "$O"
python3 grs/long_reads.py "$A/Ebu.jing.genome.final.fa" "$A/testis.sorted.bam" "$O"
python3 grs/hic_pairs.py "$A/merged_nodups.txt" "$O"
python3 grs/joins.py "$O" "$O" "$O/long_gradient_joins.tsv" "$O/support"
```

The reconstruction checks sequence identity before translating coordinates. It also measures repeat coverage and canonical telomere motifs. Gap placeholders retain their assembly lengths. For a separate interval-span audit, run `python3 grs/intervals.py "$A/intervals.xlsx" "$O"`. Provide the testis-enriched interval table as an XLSX worksheet named `Sheet1`. Starting at row 3, its first six columns must contain sequence ID, sequence length, start, end, span and enrichment score, with zero-based half-open coordinates. These spans can include gap placeholders.

The second argument to `joins.py` accepts a separate directory of non-overlapping `same_scaffold_*.tsv.gz` files for a cached run. Each headerless record has the final scaffold ID, two zero-based positions and the smaller of the two original MAPQs. Do not mix the cache and regenerated pairs. `joins.tsv` reports long-read support, direct contacts between adjacent components, local contacts within the inner 25 kb of both neighbors, and all contacts across a boundary. The last category can include distant components. `join_summary.tsv` counts joins with at least one observation under each MAPQ cutoff. Matrices use 10-kb bins and MAPQ ≥ 1.

**Quality audit.** With the archived pair qualities at MAPQ ≥ 1, 179 of 190 joins have direct contacts, 170 have local contacts, 189 have any crossing contact and 26 have long-read support. The first join on Scaf23 lacks qualifying Hi-C support in that archive. Counting one additional join would require verification of the original mapping qualities for both mates and regeneration of the pair file. The code does not override individual MAPQs.

## Full single-copy-equivalent spike-ins

Additional dependencies are Bash, BWA-MEM 0.7.17, R with Bioconductor DNAcopy and a compatible samtools supporting `depth -g` and `-G`. The original workflow used R 4.5.0. Set `SPIKE_ROOT` to a run directory containing an `inputs` folder with the following files.

- `testis.fa` with its samtools and BWA indices, and sorted, indexed `muscle.bam`, `liver.bam` and `testis.bam` aligned to that reference.
- `muscle_R1.fq.gz`, `muscle_R2.fq.gz`, `liver_R1.fq.gz` and `liver_R2.fq.gz`. The first 2,048 read pairs from each tissue supply read lengths and base qualities.
- `muscle_liver/sample1_sample2.unionbedcv` containing contiguous depth runs in reference order, with no header. Its columns are chromosome, zero-based start, exclusive end, muscle depth and liver depth. In this directory also provide the DifCover file matching `*.ratio_per_w_CC0_a47_A426_b50_B450_v500_l500` with a header and the depth ratio in column 7.
- One `*.DNAcopyout.len` in each of `muscle_liver` and `testis_muscle`. Each file has a header followed by sequence ID, sequence length, segment start, span and log2 score.

```bash
export SPIKE_ROOT=analysis/spike_in
bash spike_in/run.sh
```

The scripts select six loci per scaffold, estimate single-copy depth from 36 shared 20-kb windows, simulate paired reads and map them to the full assembly. They add depth to one tissue at a time, retaining the observed background in both. The Python window calculation implements the study's DifCover settings. DNAcopy segments the log2 ratios with 3,000 reference windows. Original case numbers and random seeds are retained for the full-dose simulations. Four technical resamplings per direction, length and locus yield 1,920 positive trials. Recovery requires both enrichment in the spiked direction over at least half the tract and at least half the tract passing the depth filters.

To repeat just the summary with existing `low_trials.tsv.gz`, `low_copy_proxy_loci.tsv` and `normalizer_depths.tsv` in `outputs`, run the commands below. The normalizer file contains key, chrom, start, end and the three columns `muscle_mq5_mean`, `liver_mq5_mean` and `testis_mq5_mean`.

```bash
d="$SPIKE_ROOT"
python3 spike_in/extract_inputs.py "$d/outputs" "$d/full_depth"
python3 spike_in/summarize.py "$d/full_depth" "$d/summary"
python3 spike_in/plot_recovery.py "$d/summary" "$d/recovery.pdf"
```

The summary checks the 48-locus design and the five-locus subset defined by on-target mapping and testis depth at 10 kb. A length qualifies only if recovery reaches 95% there and at all longer tested lengths. These technical estimates apply to the two libraries and tested tracts. They do not measure biological replication or sensitivity for repeats. Set `FONT_DIR` to a local directory containing `arial.ttf` and `arialbd.ttf` for the study typography. Otherwise the plot uses Helvetica.
