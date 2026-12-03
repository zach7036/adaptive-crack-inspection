"""Draw the exact threshold stencil for the protected-column proof."""
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11})
fig, ax = plt.subplots(figsize=(8.2, 4.6), layout="constrained")
ax.axhspan(0, 4, color="#edf3fa")
for x in range(-2, 3):
    ax.plot([x,x], [-1,5], color="#b6c2cc", lw=1)
for y in range(-1, 6):
    ax.plot([-2,2], [y,y], color="#b6c2cc", lw=1)
ax.plot([0,0], [0,4], color="#006d68", lw=5, solid_capstyle="butt")
for y in range(4):
    ax.plot([-1,1], [y,y], color="#b64f25", lw=2.5, ls="--")
ax.plot([0,0], [-1,0], color="#b64f25", lw=2.5, ls="--")
for y in range(5):
    ax.scatter([0], [y], s=24, color="#163141", zorder=5)
for y in range(4):
    ax.text(-2.18,y+.5,f"Row {y+1}",ha="right",va="center",fontsize=10)
ax.text(0,-1.18,"Extra vertical fuse",ha="center",va="top",fontsize=10,color="#843818")
ax.set_aspect("equal")
ax.set(xlim=(-3.05,2.2), ylim=(-1.6,4.75))
ax.axis("off")
handles = [Line2D([0],[0], color="#006d68", lw=4, label="Each green threshold exceeds a"),
           Line2D([0],[0], color="#b64f25", lw=2.5, ls="--", label="Dashed thresholds sum to less than a")]
ax.legend(handles=handles, loc="center left", bbox_to_anchor=(1, .67), frameon=False,
          handlelength=2, fontsize=10)
ax.text(1.03,.40,"A winding crack inside the four\nshaded rows would have to cross\none of the protected green fuses.",
        transform=ax.transAxes,va="top",fontsize=11,linespacing=1.5)
fig.savefig(Path(__file__).with_name("barrier.png"),dpi=160,bbox_inches="tight")
