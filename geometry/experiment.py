"""Cross four-fuse geometry with the surrounding thresholds in flagged tiles."""
import argparse
import csv
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "propagation"))
from fast import FastMesh
from intervention import strong

SHAPES = ("straight", "jog", "disconnected")
_cache = {}


def layout(L):
    if L < 8 or L % 4:
        raise ValueError("Width must be a multiple of four and at least eight")
    row, col = np.indices((L // 4, L // 4)).reshape(2, -1) * 4
    a = (row + 1) * L + col
    stem = np.stack([a + j for j in range(4)], axis=1)
    horizontal = L*L + (row + 1)*L + col
    jog = np.stack([a, a+1, horizontal+1, a+L+2], axis=1)
    disconnected = jog.copy()
    disconnected[:, 2] = horizontal+3
    return dict(straight=stem, jog=jog, disconnected=disconnected)


def specimen(L, i):
    if L not in _cache:
        _cache[L] = FastMesh(L), layout(L)
    mesh, shapes = _cache[L]
    rng = np.random.default_rng(np.random.SeedSequence([60737151, L, i]))
    stem = shapes["straight"]
    B = len(stem)
    p = -np.expm1(-np.log(2) / B)
    u = p**.25
    count = rng.binomial(B, p)
    while count == 0:
        count = rng.binomial(B, p)
    flags = rng.choice(B, size=count, replace=False)
    # The old and new backgrounds use the same canonical coordinates for every shape.
    background = rng.random(len(mesh.a))
    background[stem] = strong(rng, B, u)
    fresh = rng.random(len(mesh.a))
    weak = u*rng.random((count, 4))
    halo = np.zeros(len(mesh.a), dtype=bool)
    vtiles = halo[:L*L].reshape(L, L)
    htiles = halo[L*L:].reshape(L-1, L)
    for idx in flags:
        h, j = divmod(int(idx), L//4)
        h, j = 4*h, 4*j
        vtiles[h:h+4, j:j+4] = True
        htiles[h:h+4, j:j+4] = True
    out = dict(id=i, flags=count)
    for name, motif in shapes.items():
        x = background.copy()
        y = fresh.copy()
        if name != "straight":
            # Two disjoint exchanges realize the shape permutation in each tile.
            src = stem[:, 2:].ravel()
            dst = motif[:, 2:].ravel()
            for arr in (x, y):
                arr[src], arr[dst] = arr[dst], arr[src]
        sites = motif[flags]
        shell = halo.copy()
        shell[sites] = False
        old = x[sites].copy()
        def peak():
            return max(voltage for _, voltage in mesh.path(x))
        out[name+'_A'] = peak()
        x[sites] = weak
        out[name+'_B'] = peak()
        x[shell] = y[shell]
        out[name+'_D'] = peak()
        x[sites] = old
        out[name+'_C'] = peak()
    return out


def worker(job):
    return specimen(*job)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("width", type=int, choices=(32,64))
    parser.add_argument("count", type=int)
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    path = args.output or ROOT / f"geometry-{args.width}.csv"
    with ProcessPoolExecutor(args.workers) as pool, path.open("x") as f:
        writer = None
        for row in pool.map(worker, ((args.width,i) for i in range(args.count))):
            if writer is None:
                writer = csv.DictWriter(f, fieldnames=list(row), lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
            f.flush()
