# Global-failure influence, noise sensitivity, and finite-width bounds

This study pairs the [unconditional symmetry and single-fuse influence theorems](symmetry-bounds.md) with 39,800 exact trajectories on both the bi-periodic $L\times L$ torus and the aligned $L\times L$ square cylinder at widths $L\in\{16,24,32\}$. All sample sizes, seed namespaces, calibration sources, and familywise error budgets were recorded beforehand in [design.md](design.md).

## Two-orbit toroidal influence and certified finite-width bounds

On the bi-periodic torus, every fuse lies in one of two translation orbits (vertical or horizontal, each of size $L^2$). By Proposition 3 in [symmetry-bounds.md](symmetry-bounds.md), $\bar m_{90}^{\mathrm{torus}}(L)\ge 0.40/\max(\mathrm{Inf}_v,\mathrm{Inf}_h)$ with no 20% disagreement cliff. Independent calibration samples contain 1,500, 1,000, and 600 trajectories at widths 16, 24, and 32; independent influence panels contain 2,000, 1,200, and 800 specimens. Simultaneous 95% intervals sweep exact binomial order-statistic median bands (total error 0.025 across three widths) and invert exact Clopper–Pearson intervals across the six orbit-width endpoints (total error 0.025).

| Width | Torus median $V_L$ | $\mathrm{Inf}_v$ (95% sim.) | $\mathrm{Inf}_h$ (95% sim.) | Total $I(Y)$ | $\mathbb E[\deg(V_L)]$ | Hard-cap $m_{90}$ lower bound (influence) | Hard-cap $m_{90}$ lower bound (symmetry) | Fixed hard-cap lower bound |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 16 | 4.741 | 3.75% (2.56–5.65%) | 2.00% (0.87–3.07%) | 14.7 | 16.6 | $\ge 8$ | $\ge 13$ | $\ge 164$ |
| 24 | 6.076 | 1.75% (0.74–3.98%) | 1.58% (0.69–3.24%) | 19.2 | 21.4 | $\ge 11$ | $\ge 20$ | $\ge 369$ |
| 32 | 7.233 | 2.62% (0.55–4.68%) | 0.63% (0.03–2.48%) | 33.3 | 26.4 | $\ge 9$ | $\ge 26$ | $\ge 656$ |

Three structural findings stand out:

1. **Torus and cylinder share the same bulk failure scale.** Toroidal medians ($4.741, 6.076, 7.233$) match cylindrical medians ($4.671, 6.063, 7.257$) within 1.5% at $L=16$, 0.2% at $L=24$, and 0.3% at $L=32$.
2. **Total influence and Efron–Stein Fourier degree grow roughly linearly with $L$.** On the torus, $\mathbb E[\deg(V_L)]=\tfrac12\sum_e\mathbb E[(V_L-V_L^{\oplus e})^2]/\mathrm{Var}(V_L)$ increases smoothly as $16.6 \to 21.4 \to 26.4$, and total binary influence $I(Y)=\sum_e\mathrm{Inf}_e(Y)$ rises from $14.7$ to $33.3$ (and from $14.4$ to $22.9$ on the cylinder). This matches the physical expectation that the number of pivotal fuses scales with the length of the macroscopic separating crack ($\ge (1+1/320)L$ on the torus).
3. **The torus symmetry bound is unconditional at every width.** It gives an expected-cost lower bound of $0.8L$. Integer ceilings in the table apply to worst-case hard caps. The three measured sizes leave the influence exponent unresolved. Complete results: [torus-influence-results.csv](torus-influence-results.csv) · [torus-noise-results.csv](torus-noise-results.csv).

## Extreme noise sensitivity of global failure on the cylinder

On the aligned cylinder, independent panels of 1,200, 600, and 400 specimens at widths 16, 24, and 32 measure the label disagreement $d_\rho=\Pr(Y(X)\ne Y(X^{(\rho)}))$ when each fuse is kept independently with probability $\rho\in\{0.50,0.80,0.90,0.95\}$ and resampled otherwise. Conditional on the kept set $S$ and readings $X_S$, $X$ and $X^{(\rho)}$ are conditionally independent copies, so $d_\rho=2\mathbb E[p_S(1-p_S)]$ and the Bayes-optimal accuracy of *any* classifier given those random nonadaptive readings satisfies
$$
 \mathrm{Acc}_{\mathrm{Bayes}}(\rho) \;\le\; \frac{1+\sqrt{\max(0,\,1-2d_\rho)}}{2}.
$$
The table reports simultaneous 95% intervals over all 12 width-by-density endpoints (0.025 median-band error across three widths plus 0.025 across 24 Clopper–Pearson tails), using the independent calibration cohorts of 7,600 ($L=16$), 1,000 ($L=24$), and 7,300 ($L=32$) specimens.

| Width | Kept share $\rho$ | Disagreement $d_\rho$ (95% sim.) | Certified 95% Bayes accuracy ceiling | Voltage $\mathrm{corr}(V_0,V_\rho)$ |
|---:|---:|---:|---:|---:|
| 16 | 50% | 47.83% (43.29–53.06%) | $\le 68.31\%$ | 0.081 |
| 16 | 80% | 40.92% (36.08–45.87%) | $\le 76.38\%$ | 0.242 |
| 16 | 90% | 35.58% (30.49–40.29%) | $\le 81.23\%$ | 0.423 |
| 16 | 95% | 24.75% (20.47–29.28%) | $\le 88.42\%$ | 0.581 |
| 24 | 50% | 48.50% (38.42–55.35%) | $\le 74.06\%$ | 0.143 |
| 24 | 80% | 41.17% (34.86–50.53%) | $\le 77.51\%$ | 0.221 |
| 24 | 90% | 36.00% (29.59–44.12%) | $\le 81.94\%$ | 0.397 |
| 24 | 95% | 32.17% (24.87–39.16%) | $\le 85.44\%$ | 0.570 |
| 32 | 50% | 50.25% (41.50–59.24%) | $\le 70.62\%$ | 0.066 |
| 32 | 80% | 41.25% (33.27–50.06%) | $\le 78.92\%$ | 0.226 |
| 32 | 90% | 36.75% (29.48–45.75%) | $\le 82.03\%$ | 0.430 |
| 32 | 95% | 31.00% (22.52–38.78%) | $\le 87.07\%$ | 0.551 |

Even observing **95% of all fuses uniformly at random** is simultaneously certified below the 90% accuracy target at all three widths (ceilings 88.4%, 85.4%, and 87.1%), and observing 50% of all fuses leaves essentially zero correlation ($\mathrm{corr}=0.066$–$0.143$, disagreement 47.8%–50.3%). Toroidal noise sensitivity tracks the same curve (at $L=32$, $\rho=0.95$ gives $d=30.0\%$, $\mathrm{corr}=0.516$; $\rho=0.80$ gives $d=46.0\%$, $\mathrm{corr}=0.123$).

![Noise sensitivity and influence growth](symmetry-results.svg)

## Directional anisotropy on the cylinder

Resampling the **right half of columns** flips the global median label 45.6%, 44.2%, and 45.5% of the time across widths 16, 24, and 32 ($\mathrm{corr}(V)=0.088, 0.115, 0.147$), whereas resampling the **top half of rows** flips 42.7%, 37.8%, and 39.8% ($\mathrm{corr}(V)=0.244, 0.349, 0.274$). Because every disconnecting crack must wind around all $L$ columns, cutting across half the columns almost completely decorrelates the failure voltage, while half-row resampling retains partial signal from cracks localized in the untouched half. Full tables: [cylinder-noise-results.csv](cylinder-noise-results.csv) · [cylinder-influence-results.csv](cylinder-influence-results.csv) · [cylinder-anisotropy-results.csv](cylinder-anisotropy-results.csv).

## Exact $S_2$ connected-pair law and $3\times$ adaptivity gap

An additional 8,200-trajectory verification ([s2_frontier.py](s2_frontier.py), [s2-frontier-results.csv](s2-frontier-results.csv)) tests the exact connected-pair theorem ($\kappa_{\mathrm{conn},2}=(\tfrac{8}{\pi}-1)+4(1-\tfrac{2}{\pi})=3$, $\mathrm{med}(S_2)\to\sqrt{\log 2/3}=0.48068$, $\mathrm{VV}$ share $51.55\%$, $\mathrm{VH}$ share $48.45\%$, optimal adaptive $90\%$ budget $0.4863\,L^2$, optimal nonadaptive $90\%$ budget $1.4571\,L^2$, gap $2.9964\times$) on both $T_L$ and $C_L$ through width 64. On $T_L$, the $\mathrm{VV}/\mathrm{VH}$ shares reach $51.83\%/48.17\%$ at $L=64$ (zero $\mathrm{HH}$ pairs), and the adaptive survey (using $0.508\,L^2$ reads at $L=64$) matches the $88.2\%$ accuracy of the $1.457\,L^2$ nonadaptive survey while the $0.486\,L^2$ nonadaptive survey achieves only $66.7\%$.

The finite-width pair-survey experiment scores against the limiting median, rounds the survey rows, and counts repeated reads without imposing a hard cap. The width-specific median comparison in the [disorder follow-up](../disorder/README.md) uses two exact fixed budgets.
