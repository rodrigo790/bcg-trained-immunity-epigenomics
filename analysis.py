"""Library-size normalized paired accessibility contrasts on GRCh38 PBMC peaks."""

import gzip
import re
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import ttest_1samp, false_discovery_control, t
from inputs import source, OUT

BASE = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE241nnn/GSE241092/"


def paired(columns, day):
    subjects = {
        m[1] for col in columns if (m := re.fullmatch(r"(300BCG\d+)_d0_PBMC", col))
    }
    pairs = [
        (s + "_d0_PBMC", f"{s}_d{day}_PBMC")
        for s in sorted(subjects)
        if f"{s}_d{day}_PBMC" in columns
    ]
    if len(pairs) < 2:
        raise ValueError("Too few paired participants")
    return list(zip(*pairs))


def main():
    counts = source(BASE + "suppl/GSE241092_countData_allSamples.csv.gz")
    annot = pd.read_csv(
        source(BASE + "suppl/GSE241092_region_annotations.csv.gz"), index_col="peak_id"
    )
    matrix = source(BASE + "matrix/GSE241092_series_matrix.txt.gz")
    with gzip.open(matrix, "rt", encoding="utf8") as handle:
        metadata = handle.read()
    assert "GRCh38" in metadata and annot.index.is_unique

    def chunks():
        return pd.read_csv(counts, index_col=0, chunksize=1500)

    depth = sum(block.sum() for block in chunks())
    pairs = {day: paired(depth.index, day) for day in (14, 90)}
    rows = []
    for block in chunks():
        assert block.index.isin(annot.index).all() and block.min().min() >= 0
        sample = block.loc[(block >= 10).mean(axis=1) >= 0.5]
        normalized = np.log2(1 + sample.div(depth) * 1e6)
        out = pd.DataFrame(index=normalized.index)
        for day, (first, last) in pairs.items():
            diff = (
                normalized[list(last)].to_numpy() - normalized[list(first)].to_numpy()
            )
            out[f"effect_d{day}"] = diff.mean(axis=1)
            out[f"se_d{day}"] = diff.std(axis=1, ddof=1) / np.sqrt(len(first))
            out[f"p_d{day}"] = np.nan_to_num(ttest_1samp(diff, 0, axis=1).pvalue, nan=1)
        rows.append(out)
    result = pd.concat(rows)
    for day in pairs:
        result[f"q_d{day}"] = false_discovery_control(result[f"p_d{day}"])
    result.join(annot).to_csv(
        OUT / "differential_accessibility.tsv.gz", sep="\t", index_label="peak"
    )
    pd.DataFrame(
        [(d, len(a)) for d, (a, b) in pairs.items()], columns=["day", "paired_donors"]
    ).to_csv(OUT / "paired_counts.csv", index=False)
    plt.hexbin(result.effect_d14, result.effect_d90, gridsize=50, bins="log", mincnt=1)
    plt.colorbar(label="Peak count")
    plt.axhline(0, color="grey", lw=0.6)
    plt.axvline(0, color="grey", lw=0.6)
    plt.xlabel("Day 14 minus baseline, log2(1 + CPM)")
    plt.ylabel("Day 90 minus baseline, log2(1 + CPM)")
    plt.tight_layout()
    plt.savefig(OUT / "visit_concordance.png", dpi=150)


if __name__ == "__main__":
    main()
