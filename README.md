# Adaptive crack inspection

How many fuse strengths must an inspector measure to predict when a crack will first appear? This research draft studies a square electrical fuse network with independent, uniformly distributed strengths. After each burn, currents redistribute throughout the mesh.

**[Read the manuscript (PDF)](paper/Adaptive_Crack_Inspection.pdf)** · [LaTeX source](paper/Adaptive_Crack_Inspection.tex)

## Main result

To predict with 90% accuracy whether the first straight crack of length $r$ appears below its population median voltage, the optimal adaptive budget is asymptotic to $\log_2(5/3)L^2/r$. When all measurement locations are chosen in advance, the optimal budget is asymptotic to $\log_2(5/3)L^2$. Here $L$ is the width and height of the cylinder, and $r^2\log(r+1)=o(\log L)$. An adaptive inspector can follow up a weak reading by measuring neighboring fuses, saving a factor asymptotic to $r$.

For the first *connected* crack of any fixed size, allowing turns and branches, the manuscript derives an area-order inspection cost. Whether a vanishing fraction of measurements suffices to predict **global electrical failure** remains open.

## Larger meshes and global failure

The [follow-up study](propagation/FINDINGS.md) tests the 16-fuse criterion through width 128 and derives an inspection lower bound from pairs of specimens that differ only in hidden weak regions. Read the [PDF addendum](propagation/Global_Failure_Addendum.pdf) or explore the [specimen-level data and reproduction instructions](propagation/README.md).

## Reproduce the results

- [Connected cracks and global failure](signals/README.md) includes source, specimen-level simulation data, confidence intervals, and direct-solver checks. The study covers 3,910 exploratory specimens and a separate 1,200-specimen confirmation sample.
- [Straight-crack inspection](straight-cracks/README.md) includes the earlier experiments, scripts, and supporting electrical estimates.

To reproduce the connected-crack accuracy and uncertainty tables from the included data on a system with Python, NumPy, and SciPy, run:

```sh
cd signals
python analyze.py
python median_bounds.py
python confirmation_bounds.py
```

The numerical studies use simulated networks. The manuscript is a research draft for independent review.
