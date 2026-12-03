"""Build publication-quality vector SVG (and PNG when Matplotlib is installed) from checked CSVs."""
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent


def load(name):
    return np.atleast_1d(
        np.genfromtxt(ROOT / name, delimiter=",", names=True, encoding="utf8", dtype=None)
    )


def render_svg(c_noise, t_inf, c_inf, out_path):
    W, H = 960, 400
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}">',
        "<style>",
        "  text { font-family: 'Segoe UI', 'DejaVu Sans', Arial, sans-serif; fill: #163141; }",
        "  .title { font-size: 14px; font-weight: 600; }",
        "  .axis-label { font-size: 12px; fill: #334155; }",
        "  .tick { font-size: 11px; fill: #475569; }",
        "  .legend { font-size: 11px; fill: #1e293b; }",
        "  .grid { stroke: #e2e8f0; stroke-width: 1; }",
        "  .axis { stroke: #475569; stroke-width: 1.2; }",
        "</style>",
        f'<rect width="{W}" height="{H}" fill="#ffffff"/>',
    ]

    # ---------- Panel A: Noise sensitivity & certified Bayes ceilings ----------
    ax0 = dict(x0=72, y0=48, w=380, h=280)
    ymin0, ymax0 = 0.50, 0.96

    def xA(idx):
        return ax0["x0"] + (idx + 0.5) * (ax0["w"] / 4.0)

    def yA(val):
        return ax0["y0"] + ax0["h"] * (1.0 - (val - ymin0) / (ymax0 - ymin0))

    parts.append(f'<text class="title" x="{ax0["x0"] + ax0["w"]/2:.1f}" y="28" text-anchor="middle">Noise sensitivity of global failure (cylinder)</text>')
    for tick in (0.50, 0.60, 0.70, 0.80, 0.90):
        yy = yA(tick)
        parts.append(f'<line class="grid" x1="{ax0["x0"]}" y1="{yy:.1f}" x2="{ax0["x0"]+ax0["w"]}" y2="{yy:.1f}"/>')
        parts.append(f'<text class="tick" x="{ax0["x0"]-8}" y="{yy+4:.1f}" text-anchor="end">{int(round(tick*100))}%</text>')

    # 90% target dashed line
    y90 = yA(0.90)
    parts.append(f'<line x1="{ax0["x0"]}" y1="{y90:.1f}" x2="{ax0["x0"]+ax0["w"]}" y2="{y90:.1f}" stroke="#6c7380" stroke-width="1.3" stroke-dasharray="5,4"/>')
    parts.append(f'<text class="tick" x="{ax0["x0"]+6}" y="{y90-6:.1f}" fill="#6c7380">90% target</text>')

    # Axes
    parts.append(f'<line class="axis" x1="{ax0["x0"]}" y1="{ax0["y0"]+ax0["h"]}" x2="{ax0["x0"]+ax0["w"]}" y2="{ax0["y0"]+ax0["h"]}"/>')
    parts.append(f'<line class="axis" x1="{ax0["x0"]}" y1="{ax0["y0"]}" x2="{ax0["x0"]}" y2="{ax0["y0"]+ax0["h"]}"/>')
    for idx, lab in enumerate(("50%", "80%", "90%", "95%")):
        xx = xA(idx)
        parts.append(f'<line class="axis" x1="{xx:.1f}" y1="{ax0["y0"]+ax0["h"]}" x2="{xx:.1f}" y2="{ax0["y0"]+ax0["h"]+5}"/>')
        parts.append(f'<text class="tick" x="{xx:.1f}" y="{ax0["y0"]+ax0["h"]+20}" text-anchor="middle">{lab}</text>')
    parts.append(f'<text class="axis-label" x="{ax0["x0"]+ax0["w"]/2:.1f}" y="376" text-anchor="middle">Randomly inspected fuse share (nonadaptive)</text>')
    parts.append(f'<text class="axis-label" x="20" y="{ax0["y0"]+ax0["h"]/2:.1f}" text-anchor="middle" transform="rotate(-90,20,{ax0["y0"]+ax0["h"]/2:.1f})">Bayes upper bound (estimate + 95% limit)</text>')

    stylesA = ((16, -15, "#14796f", "circle"), (24, 0, "#b64f25", "square"), (32, 15, "#734d97", "tri"))
    for L, dx, col, shape in stylesA:
        sub = c_noise[c_noise["width"] == L]
        for idx, row in enumerate(sub):
            pt = 0.5 * (1.0 + np.sqrt(max(0.0, 1.0 - 2.0 * float(row["disagreement"]))))
            hi = float(row["bayes_acc_ceiling"])
            cx = xA(idx) + dx
            cy = yA(pt)
            cy_hi = yA(hi)
            parts.append(f'<line x1="{cx:.1f}" y1="{cy:.1f}" x2="{cx:.1f}" y2="{cy_hi:.1f}" stroke="{col}" stroke-width="1.8"/>')
            parts.append(f'<line x1="{cx-4:.1f}" y1="{cy_hi:.1f}" x2="{cx+4:.1f}" y2="{cy_hi:.1f}" stroke="{col}" stroke-width="1.8"/>')
            if shape == "circle":
                parts.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="4.2" fill="{col}"/>')
            elif shape == "square":
                parts.append(f'<rect x="{cx-3.8:.1f}" y="{cy-3.8:.1f}" width="7.6" height="7.6" fill="{col}"/>')
            else:
                parts.append(f'<polygon points="{cx:.1f},{cy-4.6:.1f} {cx-4.4:.1f},{cy+3.8:.1f} {cx+4.4:.1f},{cy+3.8:.1f}" fill="{col}"/>')

    # Legend A (bottom right)
    lx, ly = ax0["x0"] + ax0["w"] - 102, ax0["y0"] + ax0["h"] - 64
    for k, (L, _, col, shape) in enumerate(stylesA):
        yy = ly + k * 19
        if shape == "circle":
            parts.append(f'<circle cx="{lx}" cy="{yy-4}" r="4" fill="{col}"/>')
        elif shape == "square":
            parts.append(f'<rect x="{lx-3.6}" y="{yy-7.6}" width="7.2" height="7.2" fill="{col}"/>')
        else:
            parts.append(f'<polygon points="{lx},{yy-8.4} {lx-4.2},{yy-0.4} {lx+4.2},{yy-0.4}" fill="{col}"/>')
        parts.append(f'<text class="legend" x="{lx+12}" y="{yy}">Width {L}</text>')

    # ---------- Panel B: Total influence, Efron-Stein degree, and exact symmetry bound ----------
    ax1 = dict(x0=542, y0=48, w=380, h=280)
    ymin1, ymax1 = 0.0, 38.0

    def xB(L_val):
        return ax1["x0"] + 36 + (L_val - 16.0) / 16.0 * (ax1["w"] - 72)

    def yB(val):
        return ax1["y0"] + ax1["h"] * (1.0 - (val - ymin1) / (ymax1 - ymin1))

    parts.append(f'<text class="title" x="{ax1["x0"] + ax1["w"]/2:.1f}" y="28" text-anchor="middle">Growing total influence and adaptive bound</text>')
    for tick in (0, 10, 20, 30):
        yy = yB(tick)
        parts.append(f'<line class="grid" x1="{ax1["x0"]}" y1="{yy:.1f}" x2="{ax1["x0"]+ax1["w"]}" y2="{yy:.1f}"/>')
        parts.append(f'<text class="tick" x="{ax1["x0"]-8}" y="{yy+4:.1f}" text-anchor="end">{tick}</text>')

    parts.append(f'<line class="axis" x1="{ax1["x0"]}" y1="{ax1["y0"]+ax1["h"]}" x2="{ax1["x0"]+ax1["w"]}" y2="{ax1["y0"]+ax1["h"]}"/>')
    parts.append(f'<line class="axis" x1="{ax1["x0"]}" y1="{ax1["y0"]}" x2="{ax1["x0"]}" y2="{ax1["y0"]+ax1["h"]}"/>')
    for L_val in (16, 24, 32):
        xx = xB(L_val)
        parts.append(f'<line class="axis" x1="{xx:.1f}" y1="{ax1["y0"]+ax1["h"]}" x2="{xx:.1f}" y2="{ax1["y0"]+ax1["h"]+5}"/>')
        parts.append(f'<text class="tick" x="{xx:.1f}" y="{ax1["y0"]+ax1["h"]+20}" text-anchor="middle">{L_val}</text>')
    parts.append(f'<text class="axis-label" x="{ax1["x0"]+ax1["w"]/2:.1f}" y="376" text-anchor="middle">Mesh width L</text>')
    parts.append(f'<text class="axis-label" x="498" y="{ax1["y0"]+ax1["h"]/2:.1f}" text-anchor="middle" transform="rotate(-90,498,{ax1["y0"]+ax1["h"]/2:.1f})">Total influence / degree / queries</text>')

    widths = [float(w) for w in t_inf["width"]]
    series = [
        ("Total influence I(Y), torus", [float(v) for v in t_inf["total_inf"]], "#14796f", "", "circle"),
        ("Total influence I(Y), cylinder", [float(v) for v in c_inf["total_inf"]], "#734d97", "6,3", "square"),
        ("Efron-Stein E[deg(V_L)], torus", [float(v) for v in t_inf["efron_stein_deg"]], "#b64f25", "2,3", "tri"),
        ("Adaptive lower bound (torus)", [float(v) for v in t_inf["exact_m90_symmetry"]], "#163141", "", "diamond"),
    ]
    for label, vals, col, dash, shape in series:
        pts = " ".join(f"{xB(w):.1f},{yB(v):.1f}" for w, v in zip(widths, vals))
        dash_attr = f' stroke-dasharray="{dash}"' if dash else ""
        parts.append(f'<polyline fill="none" stroke="{col}" stroke-width="2.0"{dash_attr} points="{pts}"/>')
        for w, v in zip(widths, vals):
            cx, cy = xB(w), yB(v)
            if shape == "circle":
                parts.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="4.2" fill="{col}"/>')
            elif shape == "square":
                parts.append(f'<rect x="{cx-3.8:.1f}" y="{cy-3.8:.1f}" width="7.6" height="7.6" fill="{col}"/>')
            elif shape == "tri":
                parts.append(f'<polygon points="{cx:.1f},{cy-4.6:.1f} {cx-4.4:.1f},{cy+3.8:.1f} {cx+4.4:.1f},{cy+3.8:.1f}" fill="{col}"/>')
            else:
                parts.append(f'<polygon points="{cx:.1f},{cy-4.8:.1f} {cx+4.8:.1f},{cy:.1f} {cx:.1f},{cy+4.8:.1f} {cx-4.8:.1f},{cy:.1f}" fill="{col}"/>')

    # Legend B (top left)
    lx, ly = ax1["x0"] + 16, ax1["y0"] + 18
    for k, (label, _, col, dash, shape) in enumerate(series):
        yy = ly + k * 19
        dash_attr = f' stroke-dasharray="{dash}"' if dash else ""
        parts.append(f'<line x1="{lx}" y1="{yy-4}" x2="{lx+22}" y2="{yy-4}" stroke="{col}" stroke-width="2"{dash_attr}/>')
        parts.append(f'<text class="legend" x="{lx+28}" y="{yy}">{label}</text>')

    parts.append("</svg>")
    out_path.write_text("\n".join(parts) + "\n", encoding="utf8")


def plot():
    c_noise = load("cylinder-noise-results.csv")
    t_inf = load("torus-influence-results.csv")
    c_inf = load("cylinder-influence-results.csv")
    render_svg(c_noise, t_inf, c_inf, ROOT / "symmetry-results.svg")
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.ticker import PercentFormatter
    except ImportError:
        return
    # Optional high-DPI PNG when Matplotlib is installed
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10})
    fig, axes = plt.subplots(1, 2, figsize=(9.8, 4.0), layout="constrained")
    ax = axes[0]
    ax.axhline(0.90, color="#6c7380", ls="--", lw=1.1, label="90% target")
    x = np.arange(4)
    for L, dx, color, marker in ((16, -0.18, "#14796f", "o"), (24, 0.0, "#b64f25", "s"), (32, 0.18, "#734d97", "^")):
        sub = c_noise[c_noise["width"] == L]
        ceil = sub["bayes_acc_ceiling"]
        point = 0.5 * (1.0 + np.sqrt(np.maximum(0.0, 1.0 - 2.0 * sub["disagreement"])))
        ax.errorbar(x + dx, point, yerr=[np.zeros_like(point), np.maximum(0.0, ceil - point)],
                    fmt=marker, color=color, capsize=3.2, lw=1.5, ms=5.5, label=f"Width {L}")
    ax.set(xticks=x, xticklabels=["50%", "80%", "90%", "95%"], ylim=(0.50, 0.96),
           xlabel="Randomly inspected fuse share (nonadaptive)",
           ylabel="Bayes upper bound (estimate + 95% limit)",
           title="Noise sensitivity of global failure (cylinder)")
    ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    ax.legend(loc="lower right", frameon=False, fontsize=9)
    ax = axes[1]
    widths = t_inf["width"].astype(float)
    ax.plot(widths, t_inf["total_inf"], "o-", color="#14796f", lw=1.8, ms=6, label="Total influence I(Y), torus")
    ax.plot(widths, c_inf["total_inf"], "s--", color="#734d97", lw=1.6, ms=5.5, label="Total influence I(Y), cylinder")
    ax.plot(widths, t_inf["efron_stein_deg"], "^:", color="#b64f25", lw=1.6, ms=5.5, label="Efron-Stein E[deg(V_L)], torus")
    ax.plot(widths, t_inf["exact_m90_symmetry"], "d-", color="#163141", lw=1.5, ms=5, label="Adaptive lower bound (torus)")
    ax.set(xticks=[16, 24, 32], ylim=(0, 38), xlabel="Mesh width L",
           ylabel="Total influence / degree / queries", title="Growing total influence and adaptive bound")
    ax.legend(loc="upper left", frameon=False, fontsize=8.8)
    for ax in axes:
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", alpha=0.14)
        ax.set_axisbelow(True)
    fig.savefig(ROOT / "symmetry-results.png", dpi=190)
    plt.close(fig)


if __name__ == "__main__":
    plot()
