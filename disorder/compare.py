"""Paired threshold surveys for the first connected pair on the torus."""
import argparse
import csv
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "symmetry"))
from torus import TorusMesh

WIDTH = 32
VV = 4 / np.pi
VH = 1 - 2 / np.pi
mesh = None


def physical_time(graph, t):
    L = graph.L
    seen = np.zeros((L, L), dtype=bool)
    applied = 0.
    for edge, v, _, _ in graph.path(t):
        applied = max(applied, v)
        y, x = divmod(int(edge), L)
        if y < L:
            a, b = (y, x), (y, (x-1) % L)
        else:
            y -= L
            a, b = (y, x), ((y-1) % L, x)
        if seen[a] or seen[b]:
            return applied
        seen[a] = seen[b] = True
    raise ArithmeticError("Disconnected before the first pair")


def fixed_times(v, h):
    L = len(v)
    if L % 2:
        raise ValueError("The two equal-budget masks require an even width")
    right = np.roll(v, -1, axis=1)
    vv = np.maximum(np.minimum(v, right), np.maximum(v, right)/VV)
    # Only verticals within the patch can complete a VH test.
    local = v.copy()
    local[L//2:] = np.inf
    near = np.minimum(local, np.roll(local, -1, axis=1))
    near = np.minimum(near, np.roll(near, 1, axis=0))
    vh = np.maximum(near[:L//2], h[:L//2]/VH)
    return L*vv.min(), L*min(vv[:L//2].min(), vh.min())


def simulate(job):
    global mesh
    exponent, cohort, i = job
    if mesh is None:
        mesh = TorusMesh(WIDTH)
    rng = np.random.default_rng(np.random.SeedSequence([16853723, WIDTH, int(2*exponent), cohort, i]))
    t = rng.random(2*WIDTH**2)**(1/exponent)
    v, h = t.reshape(2, WIDTH, WIDTH)
    vertical, patch = fixed_times(v, h)
    return exponent, cohort, i, physical_time(mesh, t), vertical, patch


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument("--output", type=Path, default=HERE / "specimens.csv")
    args = parser.parse_args()
    jobs = ((e, cohort, i) for e in (.5, 2) for cohort, n in ((0,1200), (1,1600)) for i in range(n))
    with args.output.open("x") as out, ProcessPoolExecutor(args.workers) as pool:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(("exponent","cohort","id","physical","vertical","patch"))
        writer.writerows(pool.map(simulate, jobs, chunksize=8))
