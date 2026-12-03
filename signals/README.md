# Adaptive threshold inspection at crack initiation

This directory contains the scripts and raw data for the connected-cluster study. The [current manuscript](../paper/Adaptive_Crack_Inspection.pdf) and [source](../paper/Adaptive_Crack_Inspection.tex) cover fixed-size connected initiation. The [early crack-size theorem](../growing/README.md) treats the largest connected cluster while the cylinder still conducts.

## Reproduce the tables

Run the following from signals/ using Python 3, NumPy and SciPy. The CSV inputs include 3,910 exploratory specimens and 1,200 fresh width-64 confirmation specimens. The four NPY files are peak-voltage calibration samples from earlier independent streams. Running these analysis commands uses the supplied sample records.

```sh
python analyze.py
python median_bounds.py
python confirm64.py --analyze-only
python confirmation_bounds.py
```

confirm64.py imports the full simulator, so build the two local shared libraries below before using that command. The other three analysis scripts can operate directly on the tables. timing.csv and snapshot.csv include all the exploratory sizes and cutoffs. bounds.csv accounts for exploratory median uncertainty. confirm_summary.csv contains the split-only 95% interval and confirmation_bounds.csv the two intervals reported together in the manuscript, with at least 95% simultaneous coverage.

## Regenerate trajectories and run checks

From signals/ on Linux with a C compiler and the dependencies above:

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
cc -O3 -shared -fPIC fuse.c -lm -o libfuse.so
cc -O3 -shared -fPIC cutoff.c -lm -o libsigned.so
python check_trace.py
python shield.py
python collect.py 16 1600
python collect.py 32 1300
python collect.py 48 650
python collect.py 64 360
python confirm64.py --workers 5
python analyze.py
python median_bounds.py
python confirmation_bounds.py
```

A portable compiler build can give very small floating-point differences. The dense pristine inverse and per-worker replay buffer at width 64 require substantial memory. Reduce the worker count if needed. Each specimen's strengths use a deterministic stream keyed by width and ID. Exploratory IDs start at zero; confirmation IDs run from 10000 to 11199.

The raw files record the first voltage at which a connected component reaches each tested size, the maximum required voltage, the largest component immediately before its first peak step, and conductance loss and largest component at three calibration voltages. A cluster size counts dual bonds. Subsequent burns at the same applied voltage are part of the same avalanche. Conductance and cluster snapshots are privileged physical observations. Their accuracy does not count as an inspection algorithm using original thresholds alone.

check_trace.py independently recomputes six width-16 paths by directly solving all live grounded equations. It matches the recorded observables against general graph connected-component counts. shield.py builds an explicit attainable width-25 shielded configuration, verifies its conductance and both tip currents, constructs strengths realizing the deletion order, and replays that sequence through the full simulator. The examples are model calculations. For the general results and assumptions, see the manuscript.
