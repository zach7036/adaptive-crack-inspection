# Single-fuse influence, noise sensitivity, and toroidal breakdown study

This design record was written before generating the simulation files below.

## Study A: Bi-periodic torus calibration and two-orbit influence bounds

Use the aligned bi-periodic L-by-L torus with twisted vertical unit voltage drop (cohomology 1-form 1/L on vertical edges, 0 on horizontal edges). By exact 2D translation invariance, all 2L^2 edges fall into exactly two orbits: vertical and horizontal.

- Widths and independent calibration sizes: (L=16, n=1,500), (L=24, n=1,000), (L=32, n=600). Seed namespace 71042101, IDs 0..n-1.
- Widths and independent influence/noise panel sizes: (L=16, N=2,000), (L=24, N=1,200), (L=32, N=800). Seed namespace 71042102, IDs 0..N-1.
- On each panel specimen X, record V0 = V_L(X), V_v = V_L(X with edge 0 resampled), V_h = V_L(X with edge L^2 resampled), and noise-perturbed peak voltages at keep probabilities rho in {0.50, 0.80, 0.90, 0.95} (for the first 600, 400, 300 specimens at L=16, 24, 32 respectively, or all panel specimens where affordable — here we record rho = 0.80, 0.90, 0.95 on the first 600, 400, 300 specimens to keep pure-Python runtime compact).
- Simultaneous 95% familywise coverage across the 3 widths for the 6 influence endpoints (2 orbits x 3 widths): allocate 0.025 total to the 3 independent two-sided binomial order-statistic median bands (0.025/6 per tail) and 0.025 total to the 6 two-sided exact Clopper-Pearson intervals swept across the median bands (0.025/12 per tail). For each width, the upper endpoint U_max = max(U_v, U_h) yields the certified finite-width adaptive lower bound m_90 >= ceil(0.40 / U_max).

## Study B: Cylinder single-fuse influence, noise sensitivity, and half-mesh anisotropy

Use the aligned L-by-L square cylinder of the main manuscript.

- Independent median calibration: existing pooled calibration+signals arrays at L=16 (n=7,600) and L=32 (n=7,300); fresh independent calibration at L=24 (n=1,000, seed namespace 71042103, IDs 0..999).
- Fresh independent panel sizes: (L=16, N=1,200), (L=24, N=600), (L=32, N=400). Seed namespace 71042104, IDs 0..N-1.
- On each panel specimen X, record:
  - V0 = V_L(X),
  - V_v = V_L(X with one uniformly random vertical fuse resampled) and its row index,
  - V_h = V_L(X with one uniformly random horizontal fuse resampled) and its row index,
  - V_rho for rho in {0.50, 0.80, 0.90, 0.95} (keeping each fuse independently with probability rho),
  - V_top (resampling top half of rows) and V_col (resampling right half of columns).
- Simultaneous 95% familywise coverage for the 12 noise-sensitivity disagreements (3 widths x 4 rho values): allocate 0.025 across the 3 median bands (0.025/6 per tail) and 0.025 across the 12 two-sided Clopper-Pearson intervals (0.025/24 per tail). The lower bound d_lo on d_rho certifies the Bayes-optimal accuracy ceiling (1 + sqrt(max(0, 1 - 2*d_lo))) / 2 for random nonadaptive sampling at density rho.
- Simultaneous 95% familywise coverage for the 6 mean-influence intervals (vertical and horizontal across 3 widths) as a separate 95% family: allocate 0.025 across the 3 median bands and 0.025 across 12 tails.
