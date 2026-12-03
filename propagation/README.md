# Larger-width and paired-intervention study

This study tests whether early initiation predicts global failure. The [current manuscript](../paper/Adaptive_Crack_Inspection.pdf) establishes the size of early cracks. Their connection to the specimen’s eventual breakdown remains open. [Larger-width findings and intervention proof](FINDINGS.md). The design file specifies widths, sample counts, seeds and outcomes. Raw CSV files contain one row per independent specimen or independent intervention family. No original threshold values from physical specimens are used.

## Reproduce the statistics from the included records

From this directory with Python 3, NumPy and SciPy:

```sh
python summarize.py
```

The four output files are `larger-width-results.csv`, `paired-results.csv`, `confirmation-128-results.csv`, and `replica-results.csv`. The paired analysis reuses independent population-median calibration samples in `../signals`. The column `query_lower_bound` is the ceiling of a nonnegative lower confidence bound on the 90% query budget. A zero in this column gives no positive bound from that particular intervention.

## Build the Linux solver and check it

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
cc -O3 -std=c99 -shared -fPIC trajectory.c -lm -o trajectory.so
cc -O3 -shared -fPIC ../signals/fuse.c -lm -o ../signals/libfuse.so
cc -O3 -shared -fPIC ../signals/cutoff.c -lm -o ../signals/libsigned.so
python check_solver.py
```

`fast.py` converts the pristine sparse LU factor into a symmetrically permuted Cholesky factor. The C routine updates it after each burn. `large_mesh.py` also contains the independent cross-check solver, which rebuilds a sparse LU factor every 32 burns and uses rank-one updates between rebuilds. The full checks additionally compare with the repository's original dense solver and archived specimens. The geometric and statistical definitions are in [FINDINGS.md](FINDINGS.md).

## Regenerate the simulations

Use a fresh output directory. Each command refuses to overwrite an existing simulation file. The number of workers changes runtime only. IDs determine streams independently of scheduling.

```sh
mkdir -p rerun
python large_mesh.py 80 800 --workers 8 --output rerun/width-80.csv
python large_mesh.py 96 800 --workers 8 --output rerun/width-96.csv
python large_mesh.py 128 400 --workers 8 --output rerun/width-128.csv
python intervention.py 32 600 --workers 4 --output rerun/pairs-32.csv
python intervention.py 64 600 --workers 4 --output rerun/pairs-64.csv
```

The runs used one BLAS thread per worker. Runs use `numpy.random.SeedSequence` and `default_rng`; compiled solver floating-point results can differ slightly between platforms.

## Independent follow-ups

From the same directory and with the same compiler and environment settings:

```sh
python large_mesh.py 128 1600 --start-id 20000 --workers 8 --output rerun/confirm-128.csv
python replicas.py 32 600 --workers 5 --output rerun/replicas-32.csv
python replicas.py 64 1000 --workers 5 --output rerun/replicas-64.csv
```

The width-128 confirmation uses independent specimens. Each row of the replica study is an independent exterior with eight strong-arm and eight weak-arm failure voltages. Use `summarize.py` on the included data to reproduce `confirmation-128-results.csv` and `replica-results.csv` as well as the two original study tables.

Run `python check_matching.py` for exact rational checks of the finite-replica bracket and hit formula. Run `python plot.py` with Matplotlib to rebuild the figure after summarizing. SciPy 1.17.0, NumPy 2.3.5, Python 3.12.16 and GCC 14.2.0 were used for the reported runs.

After regenerating all seven simulation files in `rerun/`, run `python summarize.py --directory rerun` to summarize those records using the supplied independent calibration arrays.

The [PDF addendum](Global_Failure_Addendum.pdf) is a printable version of [FINDINGS.md](FINDINGS.md). To typeset it locally after building the figure, use Pandoc and a standard TeX Live installation:

```sh
pandoc FINDINGS.md --from=markdown+tex_math_dollars -V geometry:margin=0.88in -V fontsize=11pt --pdf-engine=pdflatex -o Global_Failure_Addendum.pdf
```
