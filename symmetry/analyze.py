"""Exact finite-sample familywise analysis for torus and cylinder influence and noise sensitivity."""
import argparse
import csv
import math
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "propagation"))
from summarize import cp, endpoints, median_band


def read_csv_checked(path, expected_count):
    rows = []
    with path.open("r", newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            rows.append(row)
    if len(rows) != expected_count:
        raise ValueError(f"{path}: expected {expected_count} rows, got {len(rows)}")
    ids = [int(r["id"]) for r in rows]
    if ids != list(range(expected_count)):
        raise ValueError(f"{path}: unexpected specimen ID sequence")
    return rows


def col_float(rows, name):
    return np.array([float(r[name]) for r in rows], dtype=np.float64)


def cyl_calibration(L, directory):
    sig = ROOT.parent / "signals"
    if L in (16, 32):
        a = np.load(sig / f"calibration-{L}.npy")
        b = np.genfromtxt(sig / f"signals-{L}.csv", delimiter=",", names=True)["V"]
        return np.concatenate([a, b])
    if L == 24:
        return col_float(read_csv_checked(directory / "cyl-cal-24.csv", 1000), "V")
    raise ValueError(f"Unsupported width {L}")


def swept_flip_interval(v0, v1, band, tail):
    cuts = endpoints(np.r_[v0, v1], band)
    counts = [int(np.sum((v0 < c) != (v1 < c))) for c in cuts]
    lo, hi = cp(len(v0), min(counts), max(counts), tail)
    return lo, hi, min(counts), max(counts)


def analyze_torus(directory):
    inf_rows = []
    noise_rows = []
    specs = ((16, 1500, 2000, 600), (24, 1000, 1200, 400), (32, 600, 800, 300))
    for L, n_cal, n_pan, n_noise in specs:
        cal = col_float(read_csv_checked(directory / f"torus-cal-{L}.csv", n_cal), "V")
        pan = read_csv_checked(directory / f"torus-panel-{L}.csv", n_pan)
        v0 = col_float(pan, "V0")
        vv = col_float(pan, "Vv")
        vh = col_float(pan, "Vh")

        med = float(np.median(cal))
        band = median_band(cal, 0.025 / 6)

        # Simultaneous 95% family over 6 orbit influences (3 widths x 2 orbits)
        lo_v, hi_v, _, _ = swept_flip_interval(v0, vv, band, 0.025 / 12)
        lo_h, hi_h, _, _ = swept_flip_interval(v0, vh, band, 0.025 / 12)

        est_v = float(np.mean((v0 < med) != (vv < med)))
        est_h = float(np.mean((v0 < med) != (vh < med)))
        total_inf = L * L * (est_v + est_h)
        es_ub = 0.5 * L * L * (float(np.mean((vv - v0) ** 2)) + float(np.mean((vh - v0) ** 2)))
        var_v = float(np.var(v0, ddof=1))
        es_deg = es_ub / var_v

        u_max = max(hi_v, hi_h)
        cert_m90 = math.ceil(0.40 / u_max)
        sym_m90 = math.ceil(math.sqrt(0.32 * L * L - 0.5))
        sym_fixed_m90 = math.ceil(0.64 * L * L)

        inf_rows.append(
            dict(
                width=L,
                cal_n=n_cal,
                panel_n=n_pan,
                median=med,
                median_low=float(band[0]),
                median_high=float(band[1]),
                std_V=float(np.std(cal, ddof=1)),
                inf_v=est_v,
                inf_v_low=lo_v,
                inf_v_high=hi_v,
                inf_h=est_h,
                inf_h_low=lo_h,
                inf_h_high=hi_h,
                total_inf=total_inf,
                efron_stein_deg=es_deg,
                cert_m90_influence=cert_m90,
                exact_m90_symmetry=sym_m90,
                exact_m90_nonadaptive=sym_fixed_m90,
            )
        )

        # Descriptive / exploratory torus noise sensitivity on first n_noise specimens
        sub = pan[:n_noise]
        v0s = col_float(sub, "V0")
        for rho, tag in ((0.80, "r80"), (0.90, "r90"), (0.95, "r95")):
            vr = col_float(sub, tag)
            d_est = float(np.mean((v0s < med) != (vr < med)))
            corr = float(np.corrcoef(v0s, vr)[0, 1])
            noise_rows.append(
                dict(
                    width=L,
                    n=n_noise,
                    rho=rho,
                    disagreement=d_est,
                    corr_V=corr,
                    bayes_ceiling_point=0.5 * (1.0 + math.sqrt(max(0.0, 1.0 - 2.0 * d_est))),
                )
            )
    return inf_rows, noise_rows


def analyze_cylinder(directory):
    noise_rows = []
    inf_rows = []
    aniso_rows = []
    specs = ((16, 1200), (24, 600), (32, 400))
    for L, n_pan in specs:
        cal = cyl_calibration(L, directory)
        pan = read_csv_checked(directory / f"cyl-panel-{L}.csv", n_pan)
        v0 = col_float(pan, "V0")
        vv = col_float(pan, "Vv")
        vh = col_float(pan, "Vh")
        v_top = col_float(pan, "V_top")
        v_col = col_float(pan, "V_col")
        med = float(np.median(cal))
        band = median_band(cal, 0.025 / 6)

        # Family 1: 12 noise-sensitivity disagreements (3 widths x 4 rho values)
        for rho, tag in ((0.50, "r50"), (0.80, "r80"), (0.90, "r90"), (0.95, "r95")):
            vr = col_float(pan, tag)
            d_est = float(np.mean((v0 < med) != (vr < med)))
            lo, hi, _, _ = swept_flip_interval(v0, vr, band, 0.025 / 24)
            acc_ceil = 0.5 * (1.0 + math.sqrt(max(0.0, 1.0 - 2.0 * lo)))
            corr = float(np.corrcoef(v0, vr)[0, 1])
            noise_rows.append(
                dict(
                    width=L,
                    cal_n=len(cal),
                    n=n_pan,
                    rho=rho,
                    disagreement=d_est,
                    lower=lo,
                    upper=hi,
                    bayes_acc_ceiling=acc_ceil,
                    corr_V=corr,
                )
            )

        # Family 2: 6 mean single-fuse influences (3 widths x 2 orientations)
        lo_v, hi_v, _, _ = swept_flip_interval(v0, vv, band, 0.025 / 12)
        lo_h, hi_h, _, _ = swept_flip_interval(v0, vh, band, 0.025 / 12)
        est_v = float(np.mean((v0 < med) != (vv < med)))
        est_h = float(np.mean((v0 < med) != (vh < med)))
        total_inf = L * L * est_v + L * (L - 1) * est_h
        es_ub = 0.5 * (
            L * L * float(np.mean((vv - v0) ** 2))
            + L * (L - 1) * float(np.mean((vh - v0) ** 2))
        )
        var_v = float(np.var(v0, ddof=1))
        es_deg = es_ub / var_v

        # Check boundary vs interior vertical rows (descriptive)
        v_rows = np.array([int(r["v_row"]) for r in pan])
        is_bus = (v_rows == 0) | (v_rows == L - 1)
        flips_v = (v0 < med) != (vv < med)
        inf_v_bus = float(flips_v[is_bus].mean()) if is_bus.any() else float("nan")
        inf_v_int = float(flips_v[~is_bus].mean())

        inf_rows.append(
            dict(
                width=L,
                cal_n=len(cal),
                n=n_pan,
                median=med,
                median_low=float(band[0]),
                median_high=float(band[1]),
                inf_v_mean=est_v,
                inf_v_low=lo_v,
                inf_v_high=hi_v,
                inf_v_bus=inf_v_bus,
                inf_v_interior=inf_v_int,
                inf_h_mean=est_h,
                inf_h_low=lo_h,
                inf_h_high=hi_h,
                total_inf=total_inf,
                efron_stein_deg=es_deg,
                exact_m90_symmetry=math.ceil(math.sqrt(0.32 * L - 0.25)),
                exact_m90_nonadaptive=math.ceil(0.64 * L),
            )
        )

        aniso_rows.append(
            dict(
                width=L,
                n=n_pan,
                top_half_flip=float(np.mean((v0 < med) != (v_top < med))),
                top_half_corr=float(np.corrcoef(v0, v_top)[0, 1]),
                right_cols_flip=float(np.mean((v0 < med) != (v_col < med))),
                right_cols_corr=float(np.corrcoef(v0, v_col)[0, 1]),
            )
        )
    return inf_rows, noise_rows, aniso_rows


def write_csv(path, rows):
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--directory", type=Path, default=ROOT)
    args = p.parse_args()
    d = args.directory

    t_inf, t_noise = analyze_torus(d)
    c_inf, c_noise, c_aniso = analyze_cylinder(d)

    write_csv(d / "torus-influence-results.csv", t_inf)
    write_csv(d / "torus-noise-results.csv", t_noise)
    write_csv(d / "cylinder-influence-results.csv", c_inf)
    write_csv(d / "cylinder-noise-results.csv", c_noise)
    write_csv(d / "cylinder-anisotropy-results.csv", c_aniso)

    print("=== TORUS TWO-ORBIT INFLUENCE & CERTIFIED BOUNDS ===")
    for r in t_inf:
        print(
            f"L={r['width']:2d}: med={r['median']:.4f}, Inf_v={r['inf_v']:.4f} [{r['inf_v_low']:.4f},{r['inf_v_high']:.4f}], "
            f"Inf_h={r['inf_h']:.4f} [{r['inf_h_low']:.4f},{r['inf_h_high']:.4f}], "
            f"I(Y)={r['total_inf']:.2f}, ES_deg={r['efron_stein_deg']:.1f} | "
            f"cert_m90_inf>={r['cert_m90_influence']}, exact_sym_adapt>={r['exact_m90_symmetry']}, exact_sym_fixed>={r['exact_m90_nonadaptive']}"
        )
    print("\n=== CYLINDER NOISE SENSITIVITY (95% SIMULTANEOUS) ===")
    for r in c_noise:
        print(
            f"L={r['width']:2d}, rho={r['rho']:.2f}: d={r['disagreement']:.4f} [{r['lower']:.4f},{r['upper']:.4f}], "
            f"Bayes_Acc_UB={r['bayes_acc_ceiling']:.4f}, corr(V)={r['corr_V']:.4f}"
        )
    print("\n=== CYLINDER MEAN INFLUENCE & ANISOTROPY ===")
    for r, a in zip(c_inf, c_aniso):
        print(
            f"L={r['width']:2d}: Inf_v={r['inf_v_mean']:.4f} [{r['inf_v_low']:.4f},{r['inf_v_high']:.4f}] "
            f"(bus={r['inf_v_bus']:.4f}, int={r['inf_v_interior']:.4f}), "
            f"Inf_h={r['inf_h_mean']:.4f} [{r['inf_h_low']:.4f},{r['inf_h_high']:.4f}], "
            f"I(Y)={r['total_inf']:.2f}, ES_deg={r['efron_stein_deg']:.1f} | "
            f"top_half_flip={a['top_half_flip']:.3f} (r={a['top_half_corr']:.3f}), "
            f"right_cols_flip={a['right_cols_flip']:.3f} (r={a['right_cols_corr']:.3f})"
        )
