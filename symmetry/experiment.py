"""Generate prespecified torus and cylinder influence and noise-sensitivity datasets."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT.parent / "propagation"))
from torus import TorusMesh
from large_mesh import Mesh

_cache = {}


def get_torus(L):
    key = ("torus", L)
    if key not in _cache:
        _cache[key] = TorusMesh(L)
    return _cache[key]


def get_cyl(L):
    key = ("cyl", L)
    if key not in _cache:
        _cache[key] = Mesh(L)
    return _cache[key]


def torus_cal_one(job):
    L, i = job
    mesh = get_torus(L)
    rng = np.random.default_rng(np.random.SeedSequence([71042101, L, i]))
    x = rng.random(2 * L * L)
    return dict(id=i, V=mesh.peak_voltage(x))


def torus_panel_one(job):
    L, i, noise_limit = job
    mesh = get_torus(L)
    m = 2 * L * L
    rng = np.random.default_rng(np.random.SeedSequence([71042102, L, i]))
    x = rng.random(m)
    v0 = mesh.peak_voltage(x)

    # Vertical orbit representative (edge 0)
    xv = x.copy()
    xv[0] = rng.random()
    vv = mesh.peak_voltage(xv)

    # Horizontal orbit representative (edge L^2)
    xh = x.copy()
    xh[L * L] = rng.random()
    vh = mesh.peak_voltage(xh)

    row = dict(id=i, V0=v0, Vv=vv, Vh=vh)
    for rho, tag in ((0.80, "r80"), (0.90, "r90"), (0.95, "r95")):
        if i < noise_limit:
            keep = rng.random(m) < rho
            xr = np.where(keep, x, rng.random(m))
            row[tag] = mesh.peak_voltage(xr)
        else:
            row[tag] = ""
    return row


def cyl_cal_one(job):
    L, i = job
    mesh = get_cyl(L)
    rng = np.random.default_rng(np.random.SeedSequence([71042103, L, i]))
    x = rng.random(len(mesh.a))
    return dict(id=i, V=max(v for _, v in mesh.path(x)))


def cyl_panel_one(job):
    L, i = job
    mesh = get_cyl(L)
    m = len(mesh.a)
    rng = np.random.default_rng(np.random.SeedSequence([71042104, L, i]))
    x = rng.random(m)
    v0 = max(v for _, v in mesh.path(x))

    # Uniformly random vertical fuse
    ev = int(rng.integers(0, L * L))
    xv = x.copy()
    xv[ev] = rng.random()
    vv = max(v for _, v in mesh.path(xv))

    # Uniformly random horizontal fuse
    eh = int(rng.integers(L * L, m))
    xh = x.copy()
    xh[eh] = rng.random()
    vh = max(v for _, v in mesh.path(xh))

    row = dict(id=i, V0=v0, Vv=vv, v_row=ev // L, Vh=vh, h_row=(eh - L * L) // L)
    for rho, tag in ((0.50, "r50"), (0.80, "r80"), (0.90, "r90"), (0.95, "r95")):
        keep = rng.random(m) < rho
        xr = np.where(keep, x, rng.random(m))
        row[tag] = max(v for _, v in mesh.path(xr))

    # Top half of rows resampled
    xt = x.copy()
    half_v = (L // 2) * L
    xt[half_v : L * L] = rng.random(L * L - half_v)
    xt[L * L + half_v :] = rng.random(m - (L * L + half_v))
    row["V_top"] = max(v for _, v in mesh.path(xt))

    # Right half of columns resampled
    xc = x.copy()
    xc[: L * L].reshape(L, L)[:, L // 2 :] = rng.random((L, L - L // 2))
    xc[L * L :].reshape(L - 1, L)[:, L // 2 :] = rng.random((L - 1, L - L // 2))
    row["V_col"] = max(v for _, v in mesh.path(xc))
    return row


def run_and_save(path, fn, jobs, workers):
    t0 = time.perf_counter()
    with path.open("x", newline="") as f, ProcessPoolExecutor(workers) as pool:
        writer = None
        for row in pool.map(fn, jobs, chunksize=4):
            if writer is None:
                writer = csv.DictWriter(f, fieldnames=list(row), lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
    print(f"Wrote {path.name} ({len(jobs)} rows) in {time.perf_counter() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--workers", type=int, default=6)
    p.add_argument("--outdir", type=Path, default=ROOT)
    p.add_argument("--part", choices=("torus", "cylinder", "both"), default="both")
    args = p.parse_args()
    out = args.outdir
    out.mkdir(parents=True, exist_ok=True)

    if args.part in ("torus", "both"):
        for L, n_cal, n_pan, n_noise in ((16, 1500, 2000, 600), (24, 1000, 1200, 400), (32, 600, 800, 300)):
            run_and_save(out / f"torus-cal-{L}.csv", torus_cal_one, [(L, i) for i in range(n_cal)], args.workers)
            run_and_save(out / f"torus-panel-{L}.csv", torus_panel_one, [(L, i, n_noise) for i in range(n_pan)], args.workers)

    if args.part in ("cylinder", "both"):
        run_and_save(out / "cyl-cal-24.csv", cyl_cal_one, [(24, i) for i in range(1000)], args.workers)
        for L, n_pan in ((16, 1200), (24, 600), (32, 400)):
            run_and_save(out / f"cyl-panel-{L}.csv", cyl_panel_one, [(L, i) for i in range(n_pan)], args.workers)
