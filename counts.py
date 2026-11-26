"""Conditional paired Poisson model with library offsets and donor sandwich SE."""

import numpy as np
import pandas as pd
from scipy.special import expit
from scipy.stats import norm, false_discovery_control
from analysis import BASE, paired
from inputs import source, OUT


def contrast(before, after, log_exposure):
    total = before + after
    beta = np.zeros(len(total))
    for _ in range(12):
        prob = expit(beta[:, None] + log_exposure)
        score = after - total * prob
        info = np.maximum((total * prob * (1 - prob)).sum(1), 1e-12)
        step = score.sum(1) / info
        beta += np.clip(step, -2, 2)
        if abs(step).max() < 1e-8:
            break
    prob = expit(beta[:, None] + log_exposure)
    score = after - total * prob
    info = np.maximum((total * prob * (1 - prob)).sum(1), 1e-12)
    n = before.shape[1]
    se = np.sqrt(n / (n - 1) * (score**2).sum(1)) / info
    p = 2 * norm.sf(abs(beta) / np.maximum(se, 1e-12))
    return beta / np.log(2), se / np.log(2), p


def main():
    f = source(BASE + "suppl/GSE241092_countData_allSamples.csv.gz")

    def chunks():
        return pd.read_csv(f, index_col=0, chunksize=2500)

    depth = sum(b.sum() for b in chunks())
    pairs = {d: paired(depth.index, d) for d in (14, 90)}
    frames = []
    for b in chunks():
        b = b[(b >= 10).mean(axis=1) >= 0.5]
        if b.empty:
            continue
        out = pd.DataFrame(index=b.index)
        for d, (first, last) in pairs.items():
            a, bcols = list(first), list(last)
            exposure = np.log(depth[bcols].to_numpy() / depth[a].to_numpy())
            beta, se, p = contrast(b[a].to_numpy(), b[bcols].to_numpy(), exposure)
            out[f"log2FC_{d}"] = beta
            out[f"robust_SE_{d}"] = se
            out[f"p_{d}"] = p
        frames.append(out)
    result = pd.concat(frames)
    for d in pairs:
        result[f"BH_q_{d}"] = false_discovery_control(result[f"p_{d}"])
    result.to_csv(OUT / "paired_count_contrasts.tsv.gz", sep="\t", index_label="peak")


if __name__ == "__main__":
    main()
