# Programmed DNA elimination in cyclostomes

Analysis scripts for the study of germline-restricted chromosomes and germline-specific genes (GSGs) in the inshore hagfish *Eptatretus burgeri* and the Korean lamprey *Lampetra morii*, with comparative analyses of *E. atami* and *Petromyzon marinus*.

## Find an analysis

| Study component | Scripts and input requirements | Main figures |
|---|---|---|
| Assembly statistics, annotation, transcript support and low-copy DNA enrichment | [genome](genome/README.md) | 1–3 |
| Scaffold reconstruction, long-read and Hi-C support, muscle–liver spike-in calibration | [validation](validation/README.md) | 1, 3 |
| Noncoding similarity, synonymous divergence and a pseudogene search example | [divergence](divergence/README.md) | 2 |
| Abundant 31-mers and the repeat catalogue | [repeats](repeats/README.md) | 3 |
| Gene trees, lineage assignments, local synteny and GO enrichment checks | [phylogeny](phylogeny/README.md) | 4 |
| Testis–ovary differential expression, co-expression and alternative splicing | [expression](expression/README.md) | 5, 6 |

## Using the scripts

Choose a module and start with its README. Each module describes its input files, software and commands. For a small first check, install Biopython and run `python genome/n50_n90.py assembly.fa` on an uncompressed assembly FASTA.

The repository contains selected study scripts and portable versions of commands from the analysis directories. Machine-specific paths have been replaced by arguments, environment variables or relative filenames. Some analyses begin with curated annotations, protein families, alignment files or intermediate tables. The module notes identify these starting points and any steps that require external software or additional inputs. The family manifest provides tip IDs and rooting choices for the displayed trees.

Use a separate working directory for each run and keep Python assertions enabled. Several scripts check study-specific gene counts, identifiers or sample layouts. Review these checks before applying the scripts to other datasets.

## Data identifiers

| Species | BioProject | Testis assembly | Muscle assembly |
|---|---|---|---|
| *Eptatretus burgeri* (Ebu) | PRJCA032519 | GWHFHHI00000000.1 | GWHFHHJ00000000.1 |
| *Lampetra morii* (Lmo) | PRJCA032530 | GWHFHHE00000000.1 | GWHFHHF00000000.1 |

The study reports the assemblies in the NGDC Genome Warehouse and the sequencing reads in the Genome Sequence Archive under `CRA020644`. Use the assembly version and sequence identifiers required by each script. The repository contains code and configuration files only. Sequence reads, genome assemblies, alignments, external software and figure files are distributed separately from this code.
