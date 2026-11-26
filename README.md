# Which PBMC chromatin accessibility changes persist after BCG vaccination?

The paired analysis included 242 people at day 14 and 237 at day 90. Among 51,868 evaluable regions, 61.8% showed the same direction of normalized change. The paired count model found 15,590 day-14 and 509 day-90 regions at BH q < 0.05.

![Which PBMC chromatin accessibility changes persist after BCG vaccination?](results/visit_concordance.png)

## Study design

Verify GRCh38 and match baseline and follow-up libraries by individual. Require at least ten counts in at least half the libraries. Estimate within-person changes in log2(1+CPM) and fit conditional paired Poisson count contrasts with library offsets, donor-level sandwich standard errors and separate Benjamini–Hochberg adjustments per visit.

Bulk PBMC measurements combine cell proportions and within-cell changes. The count model is a Python implementation of a conditional Poisson contrast. A DESeq2 sensitivity fit remains open.

## Reproduce

Use Python 3.12 from this directory in a fresh virtual environment. The analysis downloads the cited public inputs on its first run. Set `BSC_CACHE` to reuse an existing private cache. The offline tests run with the core dependencies.

```sh
python -m pip install -r requirements.txt
python -m unittest discover -v
python verify.py
python analysis.py
python counts.py
python moderation.py
```

The checksum command verifies the committed release. Reruns can change benchmark timings, compressed file timestamps and rendered graphics.

## Data and results

- [Primary results](results/paired_counts.csv)
- [All output tables and figures](results/)
- [Input provenance and checksums](data/sources.json)
- [Protocol](docs/protocol.md)
- [Original data or method](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE241092)

The MIT license covers repository code. Original datasets, model weights and structural coordinates retain the terms of their providers. Only aggregate results are redistributed here.


The exploratory moderator is baseline mean accessibility across eligible chromosome 22 peaks. Regress within-person change on the standardized baseline score for a systematic 1% sample of eligible peaks on other chromosomes. The [moderation results](results/baseline_moderation.csv) report BH-adjusted tests by visit. The observational moderator can reflect technical or composition differences.
