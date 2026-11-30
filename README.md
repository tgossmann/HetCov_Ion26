# HetCov_Ion26

Code and data for:

> Javaheri Tehrani S., Ion A.-M. & Gossmann T. I. Sequencing coverage heterogeneity shapes
> population genomic inference through method-dependent tolerance thresholds.
> *Molecular Ecology Resources* (in revision).

## Contents

| Folder / file | Content |
|---|---|
| `pipeline/` | Replicated downsampling pipeline: 100 replicates per coverage level on chromosome 1, ANGSD (SFS, theta, Tajima's D, F_ST), PCAngsd, NGSadmix, statistical tests. See `pipeline/README.md`. |
| `figures/` | Scripts for all figures and tables of the revised manuscript, with a figure-to-script table. See `figures/README.md`. |
| `data/coverage/` | Genome-wide coverage of the *P. m. intermedius* individuals in 50 kb windows (Figs. 2, S1). |
| `scripts/` | Script that produced the coverage tables. |
| `OriginalCommands.md`, `DetailedCommands.md` | Commands of the original single-run analyses (first submission). |

## Data

- European *P. m. major*: NCBI SRA; run accessions in Tables 1 and 2 of the manuscript.
- *P. m. intermedius*: reads mapped to chromosomes 1 and 10 at the European Nucleotide Archive,
  study PRJEB131069 (samples ERS33150975–ERS33150984).

## Software

samtools (>= 1.10), ANGSD 0.941 (incl. realSFS, thetaStat, NGSadmix), PCAngsd, R (>= 4.4)
with ggplot2, dplyr and patchwork.
