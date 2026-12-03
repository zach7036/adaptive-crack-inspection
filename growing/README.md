# How large are cracks while the mesh still conducts?

In an aligned square cylinder of width and height $L$ with independent uniform fuse strengths, apply the voltage $v=dL/(\ln L)^4$ for a sufficiently small fixed $d>0$. The longest straight run of burned vertical fuses and the largest connected cluster of burned fuses have the same leading size, with probability tending to one:

$$
\left(\frac47+o_{\mathbb P}(1)\right)\frac{\ln L}{\ln\ln L}.
$$

The manuscript previously bounded the coefficient between $1/2$ and $2/3$. The new argument matches the two sides. The largest component can contain turns and branches. Equality of leading sizes refers to the two maxima across the specimen. The network still conducts with probability tending to one at this loading level, and the question of how many readings predict its eventual failure voltage remains open. [Full proof in Section 3.3 of the manuscript](../paper/Adaptive_Crack_Inspection.pdf) · [LaTeX source](frontier.tex)

## Three ranges with different conclusions

Write $q=\ln L$. A straight crack of length $r$ consists of $r$ consecutive vertical fuses in the same row. Its first appearance voltage is $T_r$.

| Range | Result on the cylinder |
|---|---|
| $2\le r\le c_*\sqrt q$ for some absolute $c_*>0$ | Exact leading query costs for predicting whether $T_r$ lies below its median. At 90% accuracy, the optimal adaptive hard cap is $\log_2(5/3)L^2/r$ and the optimal adaptive mean is $(0.4/\ln 2)L^2/r$. Preselecting all locations costs $\log_2(5/3)L^2$ in either budget convention, to leading order. |
| $2\le r\le s q/\ln q$ for any fixed $0<s<4/7$ | The median of $T_r$ is between constant multiples of $L^{1-2/r}/\sqrt r$, with constants depending only on $s$. For growing $r$ this comparison holds with probability tending to one. The exact inspection costs in this wider range remain open. |
| $v=dL/q^a$ for fixed $a>4$, $d>0$, or $a=4$ and sufficiently small fixed $d>0$ | Both extreme sizes, divided by $q/\ln q$, converge in probability to $2/(a-1/2)$. At $a=4$ this gives $4/7$. |

## Why the bounds meet

Normalize the mesh so an intact vertical fuse initially carries current one. Deleting any $k\le c_0 L$ fuses changes the full current vector by at most $Ck^2$ in **squared** Euclidean norm, uniformly over their locations. A straight slit attains this energy order. Along any deletion sequence, the sum of squared currents just before each fuse is removed is bounded by the final energy change.

This puts a necessary constraint on all the strengths in a candidate cluster at once. Its probability can be bounded by the volume of a ball. For the reverse direction, a straight slit enhances the current at its advancing tip by order $\sqrt r$. This permits progressively stronger fuses to burn along the slit. Many well-separated candidate slits give a matching lower bound on the maximum size. Taylor and Sweitzer previously established square-root tip enhancement on the infinite square lattice. The proposed proof uses a finite-cylinder estimate uniform up to the bus bars and handles the electrical influence of exterior burns. [Taylor and Sweitzer (1998)](https://doi.org/10.1239/aap/1035228073)

For the expected inspection cost, the inspector surveys every $r$-th column in selected rows and follows up promising readings. It stops at the first confirmed isolated-window success. After surveying a fraction $y$ of rows, the probability of continuing tends to $2^{-y}$. Integrating this survival probability gives the mean cost. A matching influence bound applies even when the stopping time depends on all previous readings.

## Numerical checks

Direct electrical solves checked 118 straight-slit states at widths 32, 64 and 128, including slits touching a bus. For a length-32 slit at width 128 the middle-row normalized tip current was 4.554 and the bus-row current was 3.930. A separate check constructed a feasible flow for 18 damaged tori and compared it with the current obtained by independently solving the periodic network. [Slit measurements](slit-check.csv) · [Flow check](check_flow.py)

The stopping survey used 4,830 archived evaluation specimens across four widths. Each cutoff was estimated from a separate training cohort. At width 64 the same 480 evaluation specimens gave the following results for their respective crack labels.

| Straight length | Accuracy | Mean original fuse readings | Mean divided by $L^2/r$ |
|---|---:|---:|---:|
| 2 | 90.83% | 1,205.5 | 0.589 |
| 3 | 85.42% | 940.1 | 0.689 |
| 4 | 82.92% | 965.4 | 0.943 |

Only the length-two survey reached 90% observed accuracy at this width. These finite-size measurements use calibrated cutoffs and assess straight-crack initiation. The asymptotic coefficients above come from the proof. [All widths, cutoffs and results](stopping-check.csv) · [Archived specimens](../straight-cracks/README.md)

From this directory, using Python, NumPy and SciPy, run

```sh
OPENBLAS_NUM_THREADS=1 python check_energy.py
OPENBLAS_NUM_THREADS=1 python check_flow.py
OPENBLAS_NUM_THREADS=1 python stop_survey.py
```
