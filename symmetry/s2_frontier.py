"""Verify the exact S_2 connected-pair Poisson limit (kappa = 3) and 3x adaptivity gap.

Tests both the bi-periodic torus T_L (zero boundary effects) and the aligned cylinder C_L
against the exact asymptotic median sqrt(log(2)/3) = 0.480675, VV share (8/pi - 1)/3 = 0.51549,
adaptive 90% budget 0.48629 L^2, and nonadaptive 90% budget 1.45711 L^2.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
import math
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
C_VV = 4.0 / math.pi
C_VH = 1.0 - 2.0 / math.pi
EXACT_MED = math.sqrt(math.log(2.0) / 3.0)
BETA_90 = 3.0 * math.log2(5.0 / 3.0) / (2.0 + 8.0 / math.pi)  # 0.4862877...
X_FIXED_90 = 1.0 + (3.0 * math.log2(5.0 / 3.0) - (8.0 / math.pi - 1.0)) / (4.0 - 8.0 / math.pi)  # 1.457114...


def get_mesh(kind, L):
    key = (kind, L)
    if key not in _cache:
        _cache[key] = TorusMesh(L) if kind == "torus" else Mesh(L)
    return _cache[key]


def eval_policies_torus(x, L, cutoff_s):
    """Evaluate the optimal adaptive (budget BETA_90*L^2) and nonadaptive surveys on T_L."""
    p = cutoff_s / L
    vmat = x[: L * L].reshape(L, L)
    hmat = x[L * L :].reshape(L, L)

    # 1. Adaptive survey: even columns in floor(2*BETA_90*L) rows, follow up weak hits <= C_VV * p.
    # Enforce hard budget cap floor(BETA_90 * L^2) + slack only for finite-L check; we also track exact reads.
    rows_adapt = min(L, int(round(2.0 * BETA_90 * L)))
    adapt_hit = False
    adapt_reads = 0
    for r in range(rows_adapt):
        for c in range(0, L - (L % 2), 2):
            adapt_reads += 1
            tv = vmat[r, c]
            if tv <= C_VV * p:
                for dc in (-1, 1):
                    adapt_reads += 1
                    tv2 = vmat[r, (c + dc) % L]
                    if min(tv, tv2) <= p and max(tv, tv2) <= C_VV * p:
                        adapt_hit = True
                if tv <= p:
                    # On T_L: vertical edge (r,c) connects (r,c) to (r+1,c).
                    # Incident horizontal edges are at vertex row r and vertex row (r+1)%L,
                    # columns (c-1)%L and c.
                    for hr in (r, (r + 1) % L):
                        for hc in ((c - 1) % L, c):
                            adapt_reads += 1
                            if hmat[hr, hc] <= C_VH * p:
                                adapt_hit = True

    # 2. Optimal nonadaptive at SAME budget BETA_90 * L^2 (complete vertical rows only)
    rows_same = int(round(BETA_90 * L))
    vv_sub = vmat[:rows_same]
    vv_next = np.roll(vv_sub, -1, axis=1)
    fixed_same_hit = bool(
        np.any((np.minimum(vv_sub, vv_next) <= p) & (np.maximum(vv_sub, vv_next) <= C_VV * p))
    )

    # 3. Optimal nonadaptive at 90% budget X_FIXED_90 * L^2 (all L^2 verticals + (X_FIXED_90-1)*L^2 horizontals)
    vv_all_next = np.roll(vmat, -1, axis=1)
    vv_all_hit = bool(
        np.any((np.minimum(vmat, vv_all_next) <= p) & (np.maximum(vmat, vv_all_next) <= C_VV * p))
    )
    h_rows = int(round((X_FIXED_90 - 1.0) * L))
    vh_hit = False
    if h_rows > 0:
        hsub = hmat[:h_rows]
        # Horizontal edge at vertex row hr, col c connects (hr,c)-(hr,c+1).
        # Incident vertical edges are (hr,c), (hr,c+1), (hr-1,c), (hr-1,c+1) mod L.
        v_up = vmat[:h_rows]
        v_dn = np.roll(vmat, 1, axis=0)[:h_rows]
        v_min = np.minimum.reduce([
            v_up,
            np.roll(v_up, -1, axis=1),
            v_dn,
            np.roll(v_dn, -1, axis=1),
        ])
        vh_hit = bool(np.any((hsub <= C_VH * p) & (v_min <= p)))
    fixed_90_hit = vv_all_hit or vh_hit

    return adapt_hit, adapt_reads, fixed_same_hit, fixed_90_hit


def run_one(job):
    kind, L, i = job
    mesh = get_mesh(kind, L)
    m = len(mesh.a)
    rng = np.random.default_rng(np.random.SeedSequence([77220011, 0 if kind == "torus" else 1, L, i]))
    x = rng.random(m)
    first_edge = {}
    applied = 0.0
    s2 = None
    pair_kind = None
    if kind == "torus":
        it = ((e, req) for e, req, _, _ in mesh.path(x))
    else:
        it = mesh.path(x)
    for edge, req in it:
        if req > applied:
            applied = req
        if edge < L * L:
            r, c = divmod(int(edge), L)
            f1, f2 = r * L + (c - 1) % L, r * L + c
            is_h = False
        else:
            r, c = divmod(int(edge - L * L), L)
            if kind == "torus":
                # Horizontal edge at vertex row r separates dual row (r-1)%L and dual row r
                f1, f2 = ((r - 1) % L) * L + c, r * L + c
            else:
                # Cylinder horizontal index r corresponds to interior vertex row r+1, separating dual rows r and r+1
                f1, f2 = r * L + c, (r + 1) * L + c
            is_h = True
        if f1 in first_edge or f2 in first_edge:
            s2 = applied
            prev = first_edge.get(f1, first_edge.get(f2))
            prev_h = prev >= L * L
            pair_kind = "VH" if (is_h != prev_h) else ("HH" if is_h else "VV")
            break
        first_edge[f1] = edge
        first_edge[f2] = edge

    if kind == "torus":
        a_hit, a_reads, fs_hit, f90_hit = eval_policies_torus(x, L, EXACT_MED)
        return dict(id=i, S2=s2, kind=pair_kind, adapt=int(a_hit), adapt_reads=a_reads,
                    fixed_same=int(fs_hit), fixed_90=int(f90_hit))
    return dict(id=i, S2=s2, kind=pair_kind)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--workers", type=int, default=6)
    p.add_argument("--outdir", type=Path, default=ROOT)
    args = p.parse_args()

    summary = []
    print(f"Exact theory: med(S_2) = {EXACT_MED:.5f}, VV = {(8/math.pi-1)/3:.4f}, "
          f"VH = {(4-8/math.pi)/3:.4f}, beta_90 = {BETA_90:.5f}, x_fixed_90 = {X_FIXED_90:.5f}, "
          f"gap = {X_FIXED_90/BETA_90:.4f}x", flush=True)

    for kind, specs in (
        ("torus", ((16, 1500), (32, 1200), (48, 800), (64, 600))),
        ("cylinder", ((16, 1500), (32, 1200), (48, 800), (64, 600))),
    ):
        for L, N in specs:
            t0 = time.perf_counter()
            with ProcessPoolExecutor(args.workers) as pool:
                rows = list(pool.map(run_one, [(kind, L, i) for i in range(N)], chunksize=8))
            s2 = np.array([r["S2"] for r in rows])
            med = float(np.median(s2))
            vv = float(np.mean([r["kind"] == "VV" for r in rows]))
            vh = float(np.mean([r["kind"] == "VH" for r in rows]))
            hh = float(np.mean([r["kind"] == "HH" for r in rows]))
            rec = dict(geometry=kind, width=L, n=N, median_S2=med, vv_share=vv, vh_share=vh, hh_share=hh)
            if kind == "torus":
                y_lim = s2 < EXACT_MED
                rec["adapt_acc"] = float(np.mean(np.array([r["adapt"] for r in rows], bool) == y_lim))
                rec["adapt_reads_share"] = float(np.mean([r["adapt_reads"] for r in rows])) / (L * L)
                rec["fixed_same_acc"] = float(np.mean(np.array([r["fixed_same"] for r in rows], bool) == y_lim))
                rec["fixed_90_acc"] = float(np.mean(np.array([r["fixed_90"] for r in rows], bool) == y_lim))
                print(
                    f"{kind:8s} L={L:2d} (N={N:4d}, {time.perf_counter()-t0:4.1f}s): "
                    f"med={med:.5f}, VV={vv:.4f}, VH={vh:.4f}, HH={hh:.4f} | "
                    f"Adapt({rec['adapt_reads_share']:.3f}L^2)={rec['adapt_acc']:.4f}, "
                    f"FixedSame(0.486L^2)={rec['fixed_same_acc']:.4f}, "
                    f"Fixed90(1.457L^2)={rec['fixed_90_acc']:.4f}",
                    flush=True,
                )
            else:
                rec["adapt_acc"] = ""
                rec["adapt_reads_share"] = ""
                rec["fixed_same_acc"] = ""
                rec["fixed_90_acc"] = ""
                print(
                    f"{kind:8s} L={L:2d} (N={N:4d}, {time.perf_counter()-t0:4.1f}s): "
                    f"med={med:.5f}, VV={vv:.4f}, VH={vh:.4f}, HH={hh:.4f}",
                    flush=True,
                )
            summary.append(rec)

    out_csv = args.outdir / "s2-frontier-results.csv"
    with out_csv.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(summary[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(summary)
    print(f"Wrote {out_csv.name}")


if __name__ == "__main__":
    main()
