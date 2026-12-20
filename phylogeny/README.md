# Cyclostome GSG phylogenies, local synteny and GO enrichment

This directory contains portable versions of the study scripts. The included family manifest supplies the input identifiers and rooting parameters. You must supply protein sequences, genome intervals, tree files for the AU tests and the KOBAS exports separately. Run the commands from this directory, using Python 3.11 or later with assertions enabled. Only the tree postprocessing step imports Biopython (tested with 1.89).

## Protein trees and lineage assignments

The input is the curated gene family membership used for each analysis. The scripts begin downstream of Broccoli and BLASTp. The supplied `families.tsv` contains 898 tip identifiers in their input order across the 51 displayed families. Each run uses seed 245000 plus its run number.

| Column | Meaning |
| --- | --- |
| `Run` | Integer analysis identifier. In ascending order, runs 11–47, 49–53 and 57–65 correspond to Figures S13–S63. The original run numbers determine IQ-TREE seeds. |
| `Family` | Family label, identical within each run. Where no representative is explicitly assigned in `classify.py`, this is the human symbol used for the GO input. |
| `Original` | Unique tip label within a family. The species prefix precedes the first underscore. The four focal prefixes are `E. burgeri`, `E. atami`, `P. marinus` and `L. morii`. The token `_PDE_` identifies GSGs. |
| `Source_ID` | Exact first token of the corresponding FASTA header, without `>`. Use unique identifiers within a family. |
| `Order` | Integer from 1 to the number of tips, specifying display order within a family. |
| `Outgroup` | 1 for a member of the designated outgroup and 0 for the remaining tips. |

Provide ungapped proteins in one or more FASTA files. Include the curated copies of `Homo_sapiens_CDH4`, `Homo_sapiens_FAT3` and `Drosophila_melanogaster_Sema1a` in the input set. When multiple records share an ID, retain only the sequence selected for the family. The preparation script checks for conflicting sequences and writes the label map, sequence hashes and short-name FASTA for each run.

```bash
export TREE_RUNS="$PWD/runs"
export TREE_TOOLS="$CONDA_PREFIX/bin"
export FAMILIES=1
python prepare.py families.tsv proteins.fa
python infer.py
python classify.py
```

`TREE_TOOLS` must be an absolute directory containing `mafft`, `bmge` and `iqtree3`. Set `FAMILIES` for concurrent family jobs. The study used MAFFT 7.525 (L-INS-i), BMGE 1.12-1 in amino acid mode and IQ-TREE 3.0.1. The BMGE parameter sequence and minimum retention criteria are in `infer.py`. All 20 amino acid states are retained. IQ-TREE estimates site frequencies from an LG+F+G4 guide tree under LG+C60+F+G4. Each final search uses 1,000 SH-aLRT and 1,000 UFBoot replicates with `-bnni`. Only the final search in run 49 uses eight threads. All other IQ-TREE commands use one.

Start with a new `TREE_RUNS` directory for each new input set. Completed steps leave `.ok` files for restarts. To run only selected families, give integer run numbers to `infer.py`. Classification requires all 51 runs. Rerooting in `treecore.py` uses the specified outgroup or the closest available split by symmetric difference. It checks split support and distances after rooting.

The `analysis` subdirectory contains rooted consensus and ML trees, assignments, branch evidence, human representatives and one unique gene list per lineage. The two criteria are evaluated independently. A family can qualify for both. No branch support cutoff is imposed for the functional comparison. Run 27 uses GDF9 for hagfishes and BMP15 for lampreys.

## Alternative topologies

Run `bash /path/to/au.sh` from a separate working directory with `iqtree3` on PATH. Provide `nid.faa` (693 sites), `sema6.faa` (689 sites) and the matching `nid.distinct.tre` and `sema6.distinct.tre` files (four and nine distinct candidate trees, respectively). The script performs the separate LG+F+G4 AU tests with 10,000 resamplings. It assumes the candidate sets have already been prepared.

## KOBAS output processing

Submit the two lineage lists separately to KOBAS 3.0 using human homologs, the human genome background and a one-sided Fisher exact test. Keep shared symbols in both lists. Provide **all tested GO terms**, including non-significant terms, in an Excel workbook with two worksheets, `Eptatretus` followed by `Petromyzontidae`. Columns A to H must contain the term name, `Gene Ontology`, GO identifier, input count, background count, raw P, adjusted P and pipe-separated input symbols.

```bash
python kobas_bh.py unfiltered.xlsx enrichment
```

The script checks Benjamini–Hochberg values across all terms in each lineage and corrects differences above 1e-9. It exports all terms, a Table S22 subset with adjusted P ≤ 0.05 and the selected Figure 4D terms with adjusted P < 0.05. It does not call the KOBAS server.

## Germline-enriched intervals

Run from a separate writable directory with the input files. Use the BLAST+ executable directory as the argument to `search.py` (study version 2.2.31+).

```bash
python /path/to/synteny/search.py "$CONDA_PREFIX/bin"
python /path/to/synteny/summarize.py
```

* Use `Ebu.fa`, `Eat.fa`, `Pma.fa` and `Lmo.fa` containing only merged germline-enriched intervals in forward genomic orientation. The first FASTA token must match the interval ID. Retain the three-character species prefixes.
* Supply `regions.tsv` with `interval`, `species`, `seqid`, `start0` and `end0` (zero-based, half-open) and `local_genes.tsv` with `interval`, `gene`, `start1`, `end1` and `strand` (one-based, inclusive, original genomic coordinates). The focal intervals in the study are Eat00087, Ebu00146 and Eat00598. Change the `ref` mapping in `summarize.py` if IDs differ.
* `focal_queries.faa` contains EA60334, EA61012, EA61818, EA86015 and g9054 through g9064. `g9065.faa` contains the additional flanking query. Use the gene IDs as FASTA headers.

The summaries report ordered query neighborhoods, genomic coordinates of cross-species matches, matches per query and intervals containing focal and flanking matches. Inspect the order, orientation, multiplicity and coverage of these matches when evaluating synteny. The search is restricted to the supplied intervals.
