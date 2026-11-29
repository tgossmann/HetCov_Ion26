# Genome-wide coverage of P. m. intermedius (Figures 2 and S1)

Mean read depth per individual in 50 kb windows with 10 kb steps on all assembled
chromosomes (RefSeq NC_ accessions) of the Parus major reference genome GCF_001522545.3,
for the ten P. m. intermedius individuals (ENA samples ERS33150975–ERS33150984).

| File | Coverage level | Figure |
|---|---|---|
| coverage_intermedius_full_50kb.tsv.gz | full coverage (~20x) | Fig. 2a |
| coverage_intermedius_2.2x_50kb.tsv.gz | 10% of reads (samtools view -s 42.10) | Fig. S1a |
| coverage_intermedius_0.22x_50kb.tsv.gz | 1% of reads (samtools view -s 42.01) | Figs. 2b, S1b |

Columns: chrom, start, end (0-based, BED-style), then mean depth per individual (Z0016 ... Z0088).
Depth = samtools bedcov sum of per-base depth / window length, over all positions including
zero-depth positions; values are therefore slightly lower than mean depth over covered sites
reported in Table 3.

Generated with `scripts/make_coverage_tables.sh` from the whole-genome BAMs.