"""Summarize independent panels, including uncertainty in the median cutoff."""
import argparse
import csv
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import brentq
from scipy.special import logsumexp

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "propagation"))
from summarize import endpoints, kl_interval, median_band

SHAPES = ("straight", "jog", "disconnected")
LEVELS = np.arange(5) / 4
FRACTIONS = np.array([.025, .05, .1, .2, .4, .7, .95])


def calibration(width):
    signal = ROOT.parent / "signals"
    values = [np.load(signal / f"calibration-{width}.npy"),
              np.genfromtxt(signal / f"signals-{width}.csv", delimiter=",", names=True)["V"]]
    if width == 64:
        values.append(np.genfromtxt(signal / "confirm64.csv", delimiter=",", names=True)["V"])
    return np.concatenate(values)


def read_panel(path, first, count):
    data = np.genfromtxt(path, delimiter=",", names=True)
    np.testing.assert_array_equal(data["id"], np.arange(first, first + count))
    if any(not np.all(np.isfinite(data[c])) for c in data.dtype.names):
        raise ValueError(f"Incomplete measurements in {path}")
    return data


def effects(labels):
    """Labels have final axis A, B, C, D. Return per-panel paired flip fractions."""
    a, b, c, d = np.moveaxis(labels.astype(int), -1, 0)
    motif = (abs(a-b) + abs(c-d)) / 2
    shell = (abs(a-c) + abs(b-d)) / 2
    both = (abs(a-d) + abs(b-c)) / 2
    interaction = (a-b-c+d)**2 / 4
    return motif, shell, both, interaction


def score_histograms(v, cutoff):
    motif, _, _, interaction = effects(v < cutoff)
    contrasts = np.column_stack((motif[:, 1]-motif[:, 0], motif[:, 1]-motif[:, 2]))
    scores = np.column_stack((motif, (1+contrasts)/2, interaction))
    return [np.bincount((4*x).astype(int), minlength=5) for x in scores.T]


def lower_bet(histograms, tail):
    """Invert a fixed mixture of mean-one products at the unknown true cutoff."""
    hist = np.unique(histograms, axis=0)
    if np.any(hist[:, 0] == hist.sum(axis=1)):
        return 0.
    def equation(mu):
        log_factor = np.log(1-FRACTIONS[:, None] + FRACTIONS[:, None]*LEVELS/mu)
        log_capital = logsumexp(hist @ log_factor.T, axis=1)-np.log(len(FRACTIONS))
        return log_capital.min() + np.log(tail)
    # If even an arbitrarily small representable mean is accepted, round down.
    return 0. if equation(1e-14) <= 0 else brentq(equation, 1e-14, 1.)


def geometry(width, directory):
    data = read_panel(directory / f"geometry-{width}.csv", 0, 1000)
    v = np.stack([np.column_stack([data[f"{s}_{arm}"] for arm in "ABCD"])
                  for s in SHAPES], axis=1)
    cal = calibration(width)
    median = np.median(cal)
    band = median_band(cal, .025/4)
    cuts = endpoints(v, band)
    hists = np.array([score_histograms(v, cut) for cut in cuts])
    motif, shell, both, interaction = effects(v < median)
    contrasts = [motif[:, 1]-motif[:, 0], motif[:, 1]-motif[:, 2]]
    names = [f"motif-{s}" for s in SHAPES] + ["jog-minus-straight", "jog-minus-disconnected"]
    names += [f"interaction-{s}" for s in SHAPES]
    means = [*motif.mean(axis=0), *(x.mean() for x in contrasts), *interaction.mean(axis=0)]
    rows = []
    for j, (name, mean) in enumerate(zip(names, means)):
        tail = .025/20 if j < 5 else .025/12
        h = hists[:, j, :]
        lo, hi = lower_bet(h, tail), 1-lower_bet(h[:, ::-1], tail)
        if 3 <= j < 5:
            lo, hi = 2*lo-1, 2*hi-1
        rows.append(dict(width=width, effect=name, estimate=mean, lower=lo, upper=hi))
    for name, means in (("shell", shell.mean(axis=0)), ("both", both.mean(axis=0))):
        for shape, mean in zip(SHAPES, means):
            rows.append(dict(width=width, effect=f"{name}-{shape}", estimate=mean, lower="", upper=""))
    return rows


def heldout(a, b, k):
    """Expected sum of held-out errors over all index pairs and a fair tie break."""
    weights = [(k-a)*(k-b), a*(k-b)+(k-a)*b, a*b]
    total = 0.
    for t, weight in enumerate(weights):
        train = a+b-t
        loss = np.where(train < k-1, t, np.where(train > k-1, 2-t, 1))
        total += weight*loss/k**2
    return total


def oracle(directory):
    data = read_panel(directory / "oracle-64.csv", 20000, 1200)
    v = np.stack([np.column_stack([data[f"{arm}{i}"] for i in range(8)])
                  for arm in ("null", "weak")], axis=1)
    def scores(c):
        a, b = (v < c).sum(axis=2).T
        return np.mean(1-abs(1-(a+b)/8)), np.mean(heldout(a, b, 8))
    cal = calibration(64)
    median = np.median(cal)
    band = median_band(cal, .005)
    worst = max(scores(c)[1] for c in endpoints(v, band))
    cap = heldout(*np.indices((9, 9)), 8).max()
    upper = cap * kl_interval(worst/cap, len(data), .04)[1]
    matched, held = scores(median)
    return dict(width=64, exteriors=len(data), calibration_n=len(cal), median=median,
                median_low=band[0], median_high=band[1], matched=matched, heldout=held,
                worst_band_heldout=worst, score_max=cap, upper=min(1., upper))


def write(path, rows):
    with path.open("w") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--directory", type=Path, default=ROOT)
    p.add_argument("--study", choices=("geometry", "oracle", "both"), default="both")
    args = p.parse_args()
    if args.study in ("geometry", "both"):
        write(args.directory / "geometry-results.csv",
              geometry(32, args.directory) + geometry(64, args.directory))
    if args.study in ("oracle", "both"):
        write(args.directory / "oracle-results.csv", [oracle(args.directory)])
