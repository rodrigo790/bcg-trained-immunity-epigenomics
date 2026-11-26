# Execution record

Execution date: 2026-11-26. Analysis completed with public research inputs. The exact input bytes are recorded in [the data manifest](data/sources.json). The reproduction commands are in [README.md](README.md).

The paired analysis included 242 people at day 14 and 237 at day 90. Among 51,868 evaluable regions, 61.8% showed the same direction of normalized change. The paired count model found 15,590 day-14 and 509 day-90 regions at BH q < 0.05.

Bulk PBMC measurements combine cell proportions and within-cell changes. The count model is a Python implementation of a conditional Poisson contrast. Baseline effect modification and a DESeq2 sensitivity fit remain open.

[Repository and current commit history](https://github.com/rodrigo790/bcg-trained-immunity-epigenomics/commits/main) · [Continuous integration](https://github.com/rodrigo790/bcg-trained-immunity-epigenomics/actions)
