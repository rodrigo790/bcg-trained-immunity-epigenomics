"""Exploratory baseline accessibility moderator on disjoint genomic regions."""

import numpy as np
import pandas as pd
from scipy.stats import linregress, false_discovery_control
from analysis import paired, BASE
from inputs import OUT, source


def main():
    annotations = pd.read_csv(
        source(BASE + "suppl/GSE241092_region_annotations.csv.gz"), index_col="peak_id"
    )
    prior = pd.read_csv(
        OUT / "differential_accessibility.tsv.gz", sep="\t", usecols=["peak"]
    )["peak"]
    eligible = annotations.loc[prior]
    controls = eligible.index[eligible.chr == "chr22"]
    order = np.array([int(s.removeprefix("CONS")) for s in eligible.index])
    targets = eligible.index[(eligible.chr != "chr22") & (order % 100 == 0)]
    selected = set(controls) | set(targets)
    keep = []
    depth = 0
    path = source(BASE + "suppl/GSE241092_countData_allSamples.csv.gz")
    for chunk in pd.read_csv(path, index_col=0, chunksize=3000):
        depth = depth + chunk.sum()
        keep.append(chunk.loc[chunk.index.isin(selected)])
    data = np.log2(1 + pd.concat(keep).div(depth) * 1e6)
    out = []
    for day in (14, 90):
        baseline, late = paired(data.columns, day)
        moderator = data.loc[controls, list(baseline)].mean(0).to_numpy()
        moderator = (moderator - moderator.mean()) / moderator.std()
        diff = (
            data.loc[targets, list(late)].to_numpy()
            - data.loc[targets, list(baseline)].to_numpy()
        )
        for region, values in zip(targets, diff):
            r = linregress(moderator, values)
            out.append(
                [region, day, len(baseline), len(controls), r.slope, r.stderr, r.pvalue]
            )
    df = pd.DataFrame(
        out,
        columns=[
            "region",
            "day",
            "pairs",
            "baseline_chr22_peaks",
            "change_per_baseline_SD",
            "SE",
            "p",
        ],
    )
    df["BH_q"] = df.groupby("day").p.transform(false_discovery_control)
    df.to_csv(OUT / "baseline_moderation.csv", index=False)


if __name__ == "__main__":
    main()
