# First-crack inspection frontier

The report includes the uniform growing-window approximation, the exact adaptive and nonadaptive accuracy frontiers, and a finite-width comparison to the final failure voltage. The prior electrical estimates and fixed-length note are provided as PDFs in the archive.

From the source directory, on Linux with a C compiler, Python 3, NumPy and SciPy, reproduce the finite checks as follows.
```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
cc -O3 -march=native -shared -fPIC fuse.c -lm -o libfuse.so
cc -O3 -march=native -shared -fPIC cutoff.c -lm -o libsigned.so
python test_runs.py 16 2000
python test_runs.py 32 1500
python test_runs.py 48 850
python test_runs.py 64 480
python agreement.py
python pair_scan.py
```
The test files are independent of the enclosed original runs and calibration arrays. agreement.csv gives two-sided simultaneous confidence limits; scan.csv gives descriptive accuracy at the calibration cutoff. The scan experiment regenerates only the initial vertical strengths, using exactly the same specimen seeds as the path calculation. Its allocation never uses the actual failure trajectory. The simulated solver uses double precision and a small-current disconnection tolerance. The proof does not use the solver.
