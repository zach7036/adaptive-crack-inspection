"""Simultaneous agreement bounds including median calibration uncertainty at all 23 targets."""
import csv
from pathlib import Path

import numpy as np
from scipy.stats import beta, binom

ROOT = Path(__file__).resolve().parent


def interval(observations):
    ordered = np.sort(observations)
    k = int(binom.ppf(.025 / (2 * 27), len(ordered), .5))
    return ordered[k - 1], ordered[-k]


def candidates(sample, lower, upper):
    cuts = np.unique(np.r_[lower, upper, sample[(sample >= lower) & (sample <= upper)]])
    return np.r_[cuts, np.nextafter(cuts[cuts < upper], np.inf)]


def run():
    rows = []
    for L in (16, 32, 48, 64):
        a = np.genfromtxt(ROOT / f"signals-{L}.csv", delimiter=",", names=True)
        train, test = a[::2], a[1::2]
        assert np.all(train["id"] % 2 == 0)
        cal = np.load(ROOT / f"calibration-{L}.npy")
        v = test["V"]
        for r in sorted({4, 6, 8, 12, 16, L}):
            x = test[f"t{r}"]
            xc = candidates(x, *interval(train[f"t{r}"]))
            ordered = np.argsort(x)
            nx = np.searchsorted(x[ordered], xc)
            n = len(v)
            lo, hi = n, 0
            for cut in candidates(v, *interval(cal)):
                y = v < cut
                both = np.r_[0, np.cumsum(y[ordered])][nx]
                correct = n - nx - sum(y) + 2 * both
                lo, hi = min(lo, min(correct)), max(hi, max(correct))
            tail = .025 / (2 * 23)
            lb = beta.ppf(tail, lo, n-lo+1) if lo else 0.
            ub = beta.ppf(1-tail, hi+1, n-hi) if hi<n else 1.
            right = (x < np.median(train[f"t{r}"])) == (v < np.median(cal))
            early = x < v
            rows.append([L,r,n,right.mean(),lb,ub,early.sum(),right[early].mean()])
    with (ROOT / "bounds.csv").open("w") as f:
        writer = csv.writer(f)
        writer.writerow(["L","r","n","agreement","lower","upper","nonterminal_n","nonterminal_agreement"])
        writer.writerows(rows)


if __name__ == "__main__":
    run()
