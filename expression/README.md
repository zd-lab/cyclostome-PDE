# Weighted gene co-expression network analysis (WGCNA)

These scripts build signed co-expression networks for *Eptatretus burgeri* (Ebu) and *Lampetra morii* (Lmo) and test whether somatically retained paralogs of germline-specific genes (GSGs) are enriched in individual modules. The analyses correspond to Figure 5C–F and Figure S65.

## Running the analysis

Run the following commands from [coexpression](coexpression/) with input files in its `data/` directory. The Python scripts require NumPy and pandas. Keep Python assertions enabled for the input checks. The network run used R 4.3.2, WGCNA 1.73, dynamicTreeCut 1.63-1 and fastcluster 1.3.0. The separate regression and probability checks use base R and splines. Run the two networks sequentially on a machine with enough memory for dense adjacency and topological overlap matrices.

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

## Inputs

Replace `{sp}` with Ebu or Lmo. The filenames match the scripts, and the table numbers in the second column refer to the manuscript.

| Input under `data/` | Contents |
|---|---|
| `Ebu_input.tsv`, `Lmo_input.tsv` | Gene IDs followed by sample TPMs. The last underscore separates tissue and replicate. |
| `S11.tsv`, `S12.tsv` | GSG catalogues corresponding to final Tables S12 and S13, with two header rows. Ebu uses gene ID in column 2 and coordinates in 4–5. Lmo uses gene ID in column 4 and coordinates in 2–3. |
| `S13.tsv`, `S15.tsv` | Paralog assignments corresponding to final Tables S14 and S16. Two header rows precede comma-separated gene lists for the GSGs and SRC paralogs in columns 1 and 2. |
| `hagfish.gff`, `lamprey.gff`, `{sp}.aa`, `{sp}_annot.gff` | Final gene models, protein sequences and annotated models. |
| `{sp}_original.gff`, `{sp}_original.aa`, `{sp}_proof.tsv` | Original gene models, their proteins and support counts. Generate support counts with `python evidence_from_hints.py Ebu_hintsfile.gff Lmo_hintsfile.gff` if needed. |
| `June_Orthogroups.tsv`, `June_Orthogroups_UnassignedGenes.tsv` | OrthoFinder membership files with species columns `Eptatretus_burgeri` and `Lampetra_morii`. |

## Results

After excluding all GSGs, a mean TPM of at least 1 in any tissue retained 16,198 Ebu and 16,917 Lmo genes. Network construction uses sample-level TPMs. Signed-network powers are 23 and 21. The enrichment background retains unassigned genes. The primary test stratifies on mean expression, gene span, copy number and annotation support, then convolves the hypergeometric distributions. In `results/module_tests.tsv`, use the `Primary` scenario and the within-species `FDR` column. `check.R` checks these probabilities independently and writes `results/clustered_logistic.tsv` with orthogroup-clustered standard errors.
