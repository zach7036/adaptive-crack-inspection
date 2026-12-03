# When is it worth inspecting horizontal fuses?

For the first connected pair in a vertically loaded square fuse network, the best fixed survey changes at a lower-tail exponent of **0.9560791876**. This is an asymptotic result for both the cylinder and the torus. It applies to every continuous threshold law with $F(tx)/F(t)\to x^b$ as $t\downarrow0$ for each $x>0$. The experiments below use $F(t)=t^b$. All budgets are hard caps in units of $L^2$.

Below the transition an optimal survey reads both edge orientations in a contiguous patch. Above it, an optimal survey reads vertical fuses first. The reason is that reading a vertical completes different kinds of pairs depending on which neighboring fuses have already been read. Per bulk vertical fuse the weight of the straight pair is $A=2(4/\pi)^b-1$ and the combined weight of its four possible turned pairs is $B=4(1-2/\pi)^b$. At fixed orientation budgets $v,h$ the fully observed fraction of pair intensity is at most $(Av+B\min(v,h))/(A+B)$. Patches and complete vertical rows attain the appropriate branches. The crossover is exactly $A=B$.

| Threshold exponent | Optimal adaptive 90% budget | Optimal fixed 90% budget |
|---:|---:|---:|
| 0.5 | 0.59987 | 1.47393 |
| 0.9560791876 (transition) | 0.49131 | 1.47393 |
| 1 (uniform) | 0.48629 | 1.45711 |
| 2 | 0.40731 | 0.91056 |

[Proof and full accuracy curves](frontiers.tex) · [Manuscript PDF](../paper/Adaptive_Crack_Inspection.pdf)

## A finite-width test of the predicted reversal

At width 32 each of two fixed torus surveys reads exactly 1,024 of the 2,048 fuses. The first reads every vertical fuse. The second reads 512 vertical and 512 horizontal fuses in the same half of the rows. Each classifier checks the fully observed local pairs. Accuracy is measured against physical connected-pair initiation before the median. The population median is calibrated independently at each exponent.

| Exponent | Vertical survey | Patch survey | Patch minus vertical | Simultaneous 95% interval |
|---:|---:|---:|---:|---:|
| 0.5 | 72.44% | 79.63% | +7.19 points | +1.67 to +12.50 |
| 2 | 90.88% | 76.63% | −14.25 points | −19.72 to −8.69 |

For each exponent a separate 1,200-specimen sample estimates the median; 1,600 other specimens supply the paired comparisons. Each validation specimen counts once. At a fixed cutoff the advantage equals the probability that only the patch is correct minus the probability that only the vertical survey is correct. We swept both sides of every observed decision threshold in the median band, bounded both probabilities by exact binomial intervals and took the difference. The two intervals together have at least 95% coverage under the simulation model, subject to numerical accuracy. This tests opposite sides of the transition; the numerical value of the transition comes from the proof. Global breakdown is a different observable.

[Study design](design.md) · [Raw specimens](specimens.csv) · [Analysis results](results.csv)

Run from this directory with NumPy and SciPy:

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python analyze.py
python check.py
mkdir -p rerun
python compare.py --output rerun/specimens.csv
python analyze.py --directory rerun
```
