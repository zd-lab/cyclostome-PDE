# Gonadal expression, co-expression and alternative splicing

Ebu denotes *Eptatretus burgeri* and Lmo denotes *Lampetra morii*. Run commands from the indicated subdirectory. Supply the study-specific inputs locally in `data/`. The scripts retain dataset checks, including sample and gene counts. Use Python with assertions enabled. Each subdirectory has its own inputs and outputs.

## Differential expression · Figure 5A and Figure S64

In `differential_expression/`, run:

```sh
Rscript --vanilla analyze.R
python compare.py
```

* The R script fits genome-wide models and writes full and subset results to `run/`. Supply tab-delimited raw count matrices named `{sp}_full.tsv`, `{sp}_GSG.tsv` and `{sp}_SRC.tsv`. The first column holds unique gene IDs. The six remaining columns are three `testis_*` and three `ovary_*` libraries, in the same order in all three matrices. Each subset must reproduce its raw counts in the full table.
* The R fit for the somatically retained paralogs used R 4.5.0 and DESeq2 1.50.2. The design is `~ tissue`, with ovary as reference. The original GSG results came from a separate analysis. For the published GSG comparison, `compare.py` reads the archived adjusted values from `S27.tsv` (Ebu) and `S28.tsv` (Lmo). Export the corresponding tables with a title line and a tab-delimited header containing `Gene ID`, `log2(fc)`, `PValue`, `FDR` and `State` (up, down or normal). The additional GSG subset outputs in `run/` are excluded from this step.
* `compare.py` also reads the two SRC results in `run/`. It writes `classification/FDR_summary.csv` and the underlying classifications. A gene needs adjusted *P* < 0.05 and |log₂ fold change| ≥ 1. The denominators exclude unavailable adjusted values. Check for 484/487 and 197/245 testis-biased GSGs and 166/406 and 116/347 testis-biased SRC paralogs in Ebu and Lmo, respectively.

## Co-expression · Figure 5C–F and Figure S65

From `coexpression/`, use Python with NumPy and pandas. The network run used R 4.3.2, WGCNA 1.73, dynamicTreeCut 1.63-1 and fastcluster 1.3.0. The separate regression and probability checks use base R and splines. Run the two networks sequentially on a machine with enough memory for dense adjacency and topological overlap matrices.

```sh
python prepare.py
python build_covariates.py
(
  cd final || exit 1
  Rscript --vanilla ../network.R Ebu
  Rscript --vanilla ../network.R Lmo
)
python enrich.py
Rscript --vanilla check.R
```

The original working filenames used by this analysis predate the final table numbering.

| Input under `data/` | Contents |
|---|---|
| `Ebu_input.tsv`, `Lmo_input.tsv` | Gene IDs followed by sample TPMs. The last underscore separates tissue and replicate. |
| `S11.tsv`, `S12.tsv` | GSG catalogues corresponding to final Tables S12 and S13, with two header rows. Ebu uses gene ID in column 2 and coordinates in 4–5. Lmo uses gene ID in column 4 and coordinates in 2–3. |
| `S13.tsv`, `S15.tsv` | Paralog assignments corresponding to final Tables S14 and S16. Two header rows precede comma-separated gene lists for the GSGs and SRC paralogs in columns 1 and 2. |
| `hagfish.gff`, `lamprey.gff`, `{sp}.aa`, `{sp}_annot.gff` | Final gene models, protein sequences and annotated models. |
| `{sp}_original.gff`, `{sp}_original.aa`, `{sp}_proof.tsv` | Original gene models, their proteins and support counts. Generate support counts with `python evidence_from_hints.py Ebu_hintsfile.gff Lmo_hintsfile.gff` if needed. |
| `June_Orthogroups.tsv`, `June_Orthogroups_UnassignedGenes.tsv` | OrthoFinder membership files with species columns `Eptatretus_burgeri` and `Lampetra_morii`. |

After excluding all GSGs, a mean TPM of at least 1 in any tissue retained 16,198 Ebu and 16,917 Lmo genes. Network construction uses sample-level TPMs. Signed-network powers are 23 and 21. The enrichment background retains unassigned genes. The primary test stratifies on mean expression, gene span, copy number and annotation support, then convolves the hypergeometric distributions. In `results/module_tests.tsv`, use the `Primary` scenario and the within-species `FDR` column. `check.R` checks these probabilities independently and writes `results/clustered_logistic.tsv` with orthogroup-clustered standard errors.

## Alternative splicing · Figure 6, Figure S68 and Table S33

The primary event analysis is in `splicing/`. It uses Python 3.12 and the versions in `requirements.txt`. The input is a set of junction-count tables for five event classes from rMATS 4.3.0. To start from those tables:

```sh
python -m pip install -r requirements.txt
python events.py
python stats.py
```

Supply these files under `data/`.

* `samples.tsv` has fields `sp`, `id` and `tissue`. Sample IDs sort in the same order as the BAM lists within each tissue. The event dataset used three testis and two ovary libraries in Ebu and three of each in Lmo.
* `{sp}.metadata.tsv` has one row per analyzed gene with fields `gene`, `chrom`, `strand`, `family` and `symbol`. Use assembly coordinates and stable IDs such as `g9144`. Members of a one-to-one pair share a nonempty family label.
* `sets.json` has keys `Ebu` and `Lmo`. Each maps to lists of IDs named `GSGs`, `GSGs_with_SRC_paralogs`, `SRC_paralogs` and `excluded_from_GSG`, plus `groups` (pairs of lists of GSG IDs and SRC IDs) and `one_to_one` (pairs of single IDs). The AS sets contain 555 and 355 GSGs. Genes from the broader catalogues outside these sets belong in `excluded_from_GSG`.
* `calls/standard/{sp}/output/` contains the five `*.MATS.JC.txt` tables with individual counts and matching `fromGTF.novelJunction.*.txt` and `fromGTF.novelSpliceSite.*.txt` files. Group 1 is Testis and group 2 is Ovary.

To generate these rMATS tables from aligned reads, install pysam in the rMATS environment and run `python run_rmats.py /path/to/rmats.py` before event tabulation. Use uniquely mapped primary proper pairs. Provide `data/rmats/{sp}/Testis.txt` and `Ovary.txt`, each holding a comma-separated list of absolute BAM paths. The parent directory of each BAM must match its sample ID. GTF preparation uses `data/Ebu.braker.gtf`, `data/Lmo.full.gtf`, `data/{sp}.previous.gtf` (single-transcript coordinate anchors) and `data/remap.tsv` (two whitespace-separated columns linking lamprey anchor IDs to source IDs, without a header). Run in a fresh directory to avoid mixing outputs.

The analysis collapses duplicate event coordinates and excludes events assigned to multiple genes. At least two libraries within one tissue must each have IJC + SJC ≥ 10 and effective-length-adjusted PSI ≥ 0.10. The testis totals for GSGs are 1,656 events in 209 Ebu genes and 256 in 76 Lmo genes. See `results/summary.tsv`, `results/one_to_one.tsv` and `results/tests.tsv`. The paired test includes 23 and 11 informative testis pairs. The two-sided signed-rank tests, rank-biserial effects, outlier exclusions and multiple-testing families are implemented in `stats.py`.

The release keeps the primary rMATS settings, event filters and statistical comparisons. The archived workflow also generated supplemental QC summaries and downsampling runs. Its local file orchestration was removed, and the metadata relevant to event counting are read from a compact table. The expression matrices, annotation files, alignment data and intermediate results are not distributed with these scripts.
