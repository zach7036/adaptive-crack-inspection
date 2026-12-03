# Symmetry bounds, single-fuse influence, and noise sensitivity

These bounds concern inspection for global failure. The [current manuscript](../paper/Adaptive_Crack_Inspection.pdf) also gives [exact inspection costs for straight-crack initiation](../growing/README.md).

- [Symmetry, sharpness, and toroidal geometry proofs](symmetry-bounds.md)
- [Experimental findings and certified finite-width bounds](FINDINGS.md) · [Prespecified study design](design.md)
- [Exact $S_2$ connected-pair verification](s2-frontier-results.csv) · [Torus two-orbit results](torus-influence-results.csv) · [Torus noise results](torus-noise-results.csv) · [Cylinder noise results](cylinder-noise-results.csv) · [Cylinder influence results](cylinder-influence-results.csv) · [Cylinder anisotropy results](cylinder-anisotropy-results.csv)

## Reproduce the summary tables and figure

From this directory, with Python 3, NumPy, SciPy, and Matplotlib, run:

```sh
python check_all.py
python analyze.py
python plot_symmetry.py
python s2_frontier.py
```

`check_all.py` runs an exact rational-arithmetic replay of the toroidal solver at width 5 (matching floating-point required voltages to machine precision and verifying that the conductance losses over the complete deletion sequence sum to one), checks 2D shift invariance and local cut-protection survival across 40 complete toroidal trajectories, verifies the sharpened toroidal turn-bound exponent $\alpha = 1/160$, exhaustively verifies the exact random-mapping combinatorial identities for $N = 2, 3, 4, 5$, and tests the $O(\sqrt{N})$ adaptive sharpness predictor through $N = 10{,}000$.

## Regenerate the simulation datasets

Each dataset uses its own disjoint `SeedSequence` namespace and refuses to overwrite existing files. To regenerate all 36,000+ trajectories in a fresh directory and re-run the analysis:

```sh
mkdir -p rerun
python experiment.py --workers 6 --outdir rerun --part both
python analyze.py --directory rerun
```
