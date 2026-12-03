# Straight-crack inspection study archive

The [current manuscript](../paper/Adaptive_Crack_Inspection.pdf) extends the exact inspection frontiers to $2\le r\le c_*\sqrt{\ln L}$, determines the optimal cost under early stopping, and gives the sharp $4/7$ early crack-size coefficient on the cylinder. [Current results, assumptions and checks](../growing/README.md)

This directory preserves the [original proof in its narrower range](Optimal_Crack_Inspection.tex), the earlier notes [First Straight Cracks](First_Straight_Cracks.pdf) and [Fuse Voltage and Late Burns](Fuse_Voltage_and_Late_Burns.pdf), and the specimens used for the original and subsequent surveys.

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
