"""Analytic frontiers and finite-sample paired comparison at the physical median."""
import argparse
import csv
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "propagation"))
from summarize import cp, endpoints, median_band


def weights(b):
    return 2*(4/np.pi)**b-1, 4*(1-2/np.pi)**b


def fraction(b, budget, adaptive):
    a, h = weights(b)
    if adaptive:
        return (a*min(2*budget, 1) + h*budget)/(a+h)
    if a < h:
        return budget/2
    return (a*min(budget, 1) + h*max(0, budget-1))/(a+h)


def summarize(rows, b):
    sub = rows[rows["exponent"] == b]
    cal, val = sub[sub["cohort"] == 0], sub[sub["cohort"] == 1]
    for sample, n in ((cal,1200),(val,1600)):
        np.testing.assert_array_equal(sample["id"], np.arange(n))
    v, p, y = val["vertical"], val["patch"], val["physical"]
    median = np.median(cal["physical"])
    band = median_band(cal["physical"], .01/4)
    def scores(c):
        return (v < c) == (y < c), (p < c) == (y < c)
    counts = []
    for c in endpoints(np.r_[v,p,y], band):
        vc, pc = scores(c)
        counts.append([sum(pc & ~vc), sum(vc & ~pc)])
    counts = np.array(counts)
    lo, hi = np.array([cp(len(val), a, z, .04/8)
                       for a,z in zip(counts.min(axis=0), counts.max(axis=0))]).T
    vc, pc = scores(median)
    a,h = weights(b)
    return dict(exponent=b, width=32, median=median, median_lo=band[0], median_hi=band[1],
                vertical=vc.mean(), patch=pc.mean(), patch_minus_vertical=pc.mean()-vc.mean(),
                diff_lo=lo[0]-hi[1], diff_hi=hi[0]-lo[1],
                vertical_limit=1.5-2**(-a/(a+h)), patch_limit=1.5-2**(-.5))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--directory", type=Path, default=HERE)
    args = p.parse_args()
    inputs = np.genfromtxt(args.directory/"specimens.csv", names=True, delimiter=",")
    if len(inputs) != 5600 or not all(np.isfinite(inputs[c]).all() for c in inputs.dtype.names):
        raise ValueError("Incomplete study")
    results = [summarize(inputs, b) for b in (.5,2)]
    with (args.directory/"results.csv").open("w") as out:
        writer = csv.DictWriter(out, fieldnames=results[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)
    critical = brentq(lambda b: weights(b)[0]-weights(b)[1], 0, 1)
    print("Critical exponent", critical)
    for b in (.5, critical, 1., 2.):
        budgets = [brentq(lambda t: fraction(b,t,adapt)-np.log2(5/3), 0, cap)
                   for adapt,cap in ((True,1),(False,2))]
        print(b, *budgets)
