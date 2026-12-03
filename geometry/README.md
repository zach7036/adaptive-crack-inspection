# Protected paths and four-fuse interventions

This study concerns the final separating crack. For sizes earlier in loading, see the [early crack-size theorem and checks](../growing/README.md) in the [current manuscript](../paper/Adaptive_Crack_Inspection.pdf).

- [Protected fuses and transverse excursions (proof)](protected-paths.md) · [Printable PDF](Protected_Fuses.pdf)
- [Four-fuse experiments and conditional bounds](FINDINGS.md) · [Geometry study design](design.md) · [Independent confirmation design](oracle-design.md)
- [Geometry data, width 32](geometry-32.csv) · [Geometry data, width 64](geometry-64.csv) · [Every-row oracle data, width 64](oracle-64.csv)

From this directory, run the following with Python, NumPy and SciPy to reproduce the two result tables. The source CSVs contain full peak voltages, so a different cutoff can be analyzed.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python analyze.py
```

To regenerate the simulation records in a fresh directory and check the model, build the native solver first. The deterministic geometric checks also use SymPy for a full exact-arithmetic bus-to-bus replay. The reference voltage checks use a different factorization procedure.

```sh
cc -O3 -std=c99 -shared -fPIC ../propagation/trajectory.c -lm -o ../propagation/trajectory.so
python check.py
python check_shield.py
mkdir -p rerun
python experiment.py 32 1000 --output rerun/geometry-32.csv
python experiment.py 64 1000 --output rerun/geometry-64.csv
python oracle.py --output rerun/oracle-64.csv
python analyze.py --directory rerun
```

Each panel and exterior uses its own seeded stream. Each generator refuses to overwrite an existing file, and the analysis checks the full expected sequence of specimen IDs. Twelve width-32 arms matched an independent sparse refactorization solver to a maximum absolute peak-voltage difference below $3\times10^{-13}$. All 4,949 locally certified fuses survived across 50 further complete trajectories (25 each at widths 15 and 32). The exact checks enumerate all four-label interactions and compare both replica bounds to the exact optimum on a rational probability grid.

To rebuild the barrier illustration with Matplotlib and typeset the research note with Pandoc and a standard TeX Live installation:

```sh
python plot_barrier.py
pandoc protected-paths.md --from=markdown+tex_math_dollars-implicit_figures -V geometry:margin=0.87in -V fontsize=11pt -V colorlinks=true --pdf-engine=pdflatex -o Protected_Fuses.pdf
```
