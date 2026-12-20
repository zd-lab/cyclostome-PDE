# Sequence divergence and candidate pseudogenes in E. burgeri

These are independent excerpts from the study scripts for Figure 2D-F. Use a fresh working directory for each analysis. Input and output filenames are relative to the working directory. The shell commands use Bash and GNU core utilities.

## Noncoding similarity

* `perl caculatesimilarity2.pl prepared.axt GRC2somatic.all.sum` runs the original pairwise realignment and reports the fraction of matching characters in column 8. Supply four-line AXT records with a tab-delimited header, two ungapped sequence lines and a blank separator. Omit comment lines. Keep LF endings for reproducibility. The original Perl routine includes line endings when comparing the sequence strings.
* `bash exclude_cds.sh` requires the score file above, `braker.longest.gff` and BEDTools (`intersectBed`). The preliminary screen uses similarity >= 0.5 and excludes intervals overlapping annotated CDS on the first sequence. It passes GFF coordinates directly to the interval comparison. Check coordinate conventions before reuse. Its seven-column output lacks the similarity column. The archived commands do not show the join back to the scores.
* `bash summarize_similarity.sh` starts from eight preprocessed, headerless files named `Ebu_jing_chr_N.nocds.above100bp.sum` for N = 20 through 27 in the original assembly. These have already passed the noncoding and span (end minus start > 100 bp) filters. The script takes the scaffold name and similarity from columns 1 and 8. Run `Rscript similarity_density.R` on the resulting two-column table to produce `GRC_noncoding_density_plot.pdf`.
* `perl merged.pl input.tsv merged.tsv` implements the separate interval merge for segment plots. Supply five tab-separated columns in genomic order without a header (scaffold, start, end, somatic chromosome, similarity). The script averages scores across merged records. The density script reads the unmerged scores.

**Archived settings.** The recovered summary script retains scores >= 0.6 and the interval merge allows gaps <= 500 bp. These are the settings in the available scripts. Confirm the intended cutoffs before using them for a specific figure. The 100 bp span filter is a separate operation. The original LASTZ, chaining and netting commands are unavailable here.

## Synonymous divergence

`Rscript ks_density.R` reads `GRC.ds` (scaffold label and numeric Ks value, whitespace separated, no header) and writes `GRC_gene_density_plot.pdf`. The two density scripts use ggplot2 and scales, with vertical lines marking the modes estimated by R's `density()` within each scaffold. They require at least two observations per group. The BLASTp pair selection and KaKs_Calculator runs are outside these excerpts.

## Pseudogene search

`bash tblastn_chr20.sh` runs the protein search for one assembly sequence. It requires `braker.longest.aa` (one identifier per FASTA header), `hagfish_chr20.fa`, SeqKit, BLAST+ and GNU Parallel. The original batching expects 96 batches of up to 200 protein IDs. Check the batch range before using a different protein set. Each search uses 16 threads. Concurrent jobs default to one and can be set with the JOBS environment variable. The output `chr20.align` contains tabular TBLASTN hits. Candidate calling by PseudogenePipeline and calculation of the pseudogene-to-functional-gene ratio are outside this script.
