# Analysis protocol

## Question

Which PBMC chromatin accessibility changes persist after BCG vaccination?

## Population, analysis and validation

Verify GRCh38 and match baseline and follow-up libraries by individual. Require at least ten counts in at least half the libraries. Estimate within-person changes in log2(1+CPM) and fit conditional paired Poisson count contrasts with library offsets, donor-level sandwich standard errors and separate Benjamini–Hochberg adjustments per visit.

## Interpretation and scope

Bulk PBMC measurements combine cell proportions and within-cell changes. The count model is a Python implementation of a conditional Poisson contrast. Baseline effect modification and a DESeq2 sensitivity fit remain open.

## Primary output

[paired_counts.csv](../results/paired_counts.csv)

## Source

[Study or method](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE241092)
