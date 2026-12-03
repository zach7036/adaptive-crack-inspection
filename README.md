# Adaptive crack inspection

How many fuse strengths must an inspector measure to predict when a crack will first appear? This research draft studies a square electrical fuse network with independent, uniformly distributed strengths. After each burn, currents redistribute throughout the mesh.

**[Read the manuscript (PDF)](paper/Adaptive_Crack_Inspection.pdf)** · [LaTeX source](paper/Adaptive_Crack_Inspection.tex)

## Main result

To predict with 90% accuracy whether the first straight crack of length $r$ appears below its population median voltage, the optimal adaptive hard cap is asymptotic to $\log_2(5/3)L^2/r$. When all measurement locations are chosen in advance, the optimal budget is asymptotic to $\log_2(5/3)L^2$. Here $L$ is the width and height of the cylinder, and $2\le r\le c_*\sqrt{\log L}$ for some absolute $c_*>0$. An adaptive inspector can follow up a weak reading by measuring neighboring fuses, saving a factor asymptotic to $r$.

For the first *connected* crack $S_r$ of any fixed size $r\ge 2$, allowing turns and branches, the manuscript proves an exact Poisson limit law $\mathbb{P}(S_r>sL^{1-2/r})\to e^{-\kappa_{\mathrm{conn},r}s^r}$, an area-order cost $\Theta_r(L^2)$, and a lower bound of $2-O_r(\varepsilon)$ on the fixed-to-adaptive budget ratio at accuracy $1-\varepsilon$ for each fixed $r$. For $r=2$, an exact Kirchhoff cancellation gives $\kappa_{\mathrm{conn},2}=(\tfrac{8}{\pi}-1)+4(1-\tfrac{2}{\pi})=3$ and closed-form $90\%$ budgets of $0.4863\,L^2$ (adaptive) versus $1.4571\,L^2$ (nonadaptive)—a $2.9964\times$ adaptivity gap exceeding $r=2$. Whether a vanishing fraction of adaptive measurements suffices to predict **global electrical failure** remains open between $\Omega(L)$ and $O(L^2)$ on the torus.

## How large are cracks before breakdown?

At voltage $dL/(\ln L)^4$, for sufficiently small fixed $d>0$, the longest straight crack and the largest connected cluster of burned fuses both have size $(4/7+o_{\mathbb P}(1))\ln L/\ln\ln L$. The network still conducts with probability tending to one. The proof sharpens the previous interval from $1/2$ to $2/3$ to a single coefficient. For every fixed $0<s<4/7$ and $2\le r\le s\ln L/\ln\ln L$, the median straight-crack voltage is within constant factors of $L^{1-2/r}/\sqrt r$. In the inspection range above, the optimal adaptive cost at 90% accuracy is $0.737L^2/r$ under a hard cap and $0.577L^2/r$ in expectation when early stopping is allowed, to leading order. [Results, assumptions and numerical checks](growing/README.md)

## When the optimal survey changes

For the first connected pair, the optimal fixed reading pattern changes at a lower-tail exponent of **0.956079**. A compact patch containing both fuse orientations wins below the transition. Reading vertical fuses first wins above it. In a width-32 test using 1,024 readings per survey, the patch won by 7.19 percentage points at exponent 0.5 and the all-vertical survey won by 14.25 points at exponent 2. [Proof, paired validation and data](disorder/README.md) · [Review of the Gemini revision](disorder/review.md)

## Larger meshes and global failure

Whether the breakdown field $V_L/L$ vanishes and whether adaptive inspection can predict global breakdown with $o(L^2)$ readings remain open. The [follow-up study](propagation/FINDINGS.md) tests the 16-fuse criterion through width 128 and derives an inspection lower bound from pairs of specimens that differ only in hidden weak regions. Read the [PDF addendum](propagation/Global_Failure_Addendum.pdf) or explore the [specimen-level data and reproduction instructions](propagation/README.md).

## Geometry of the final separating crack

A fuse whose strength exceeds the combined strength of the other edges crossing an interior cut can never burn. This gives two bounds on every crack winding around the cylinder at disconnection. With probability tending to one, it visits more than $c\log L/\log\log L$ rows for each fixed $c<1/2$ (up to integer rounding), and a cycle of length $n$ makes more than $n/400$ turns. The [proof and diagram](geometry/protected-paths.md) and [printable note](geometry/Protected_Fuses.pdf) include an exact example in which a growing straight crack loses both collinear tip currents.

A separate 1,200-exterior test at width 64 puts a one-sided 95% upper confidence limit of **16.64%** on how often even an optimal pairing of hidden four-fuse runs can flip the global median label. The previous lower-bound criterion requires more than 20%. [Experimental findings](geometry/FINDINGS.md) · [Data and reproduction instructions](geometry/README.md)

## Symmetry bounds, sharpness, and noise sensitivity for global failure

General finite-group symmetry lower bounds apply directly to the global breakdown median bit $Y=\mathbf{1}_{V_L<\mathrm{med}(V_L)}$ with no unproved physical assumptions, and a random functional graph on a group acting regularly on itself shows that both the nonadaptive $\Omega(|G|)$ and adaptive $\Omega(\sqrt{|G|})$ bounds are tight up to constants for general invariant balanced functions ([proofs](symmetry/symmetry-bounds.md)):

- **Bi-periodic $L\times L$ torus:** nonadaptive 90%-accurate global-failure prediction requires area-order $\bar m_{90,\mathrm{fixed}}^{\mathrm{torus}}(L)\ge 0.64\,L^2$ readings (completely settling the nonadaptive toroidal scaling), and arbitrary adaptive policies require $\bar m_{90}^{\mathrm{torus}}(L)\ge0.8L$. On the torus, the cut-protection turn bound also sharpens to more than $n/160$ turns and $L/320$ horizontal primal fuses.
- **Aligned square cylinder:** $\bar m_{90,\mathrm{fixed}}(L)\ge 0.64\,L$ nonadaptively ($\ge 1.28\,L$ avoiding the central symmetry row), $\bar m_{90}(L)\ge0.8\sqrt L$ adaptively (and $\Omega(L)$ for row-balanced adaptive policies).
- **Single-fuse influence and noise sensitivity (39,800 trajectories at widths 16–32):** estimated toroidal mean ANOVA degree rose from 16.6 to 26.4 across the three widths. Its asymptotic growth rate remains open. On the cylinder, when each fuse is observed independently with probability 0.95, the simultaneous 95% upper limits on Bayes accuracy fall below 90% at all three widths (ceilings 88.4%, 85.4%, 87.1%). [Experimental findings](symmetry/FINDINGS.md) · [Data and reproduction instructions](symmetry/README.md)

## Reproduce the results

- [Growing straight cracks and early stopping](growing/README.md) includes the energy and flow checks, the archived-cohort stopping survey, and its measured accuracy and costs.
- [Symmetry, influence, and toroidal breakdown](symmetry/README.md) includes the exact toroidal solver, rational-arithmetic and combinatorial verification checks, 39,800 trajectories, finite-sample confidence bounds, and vector figure.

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
