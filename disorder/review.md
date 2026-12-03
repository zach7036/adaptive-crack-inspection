# Review of the December Gemini revision

Reviewed revision [e480dab](https://github.com/zach7036/adaptive-crack-inspection/commit/e480dabf5e1a4d0f6f14068037dc11cf4118706f). The following checks address the added pair-initiation and symmetry results and their experimental support.

| Claim | Check and disposition |
|---|---|
| Uniform-disorder pair intensity and optimal surveys | The isolated VV and VH weights sum to exactly 3. The touched-pair and fully observed-pair bounds are attained by the proposed surveys in the limit. Independent regeneration of all 8,200 torus/cylinder trajectories reproduced every reported summary to within $10^{-10}$. |
| 95% independent retention on the cylinder | Recomputed the 12 cutoff-swept intervals from the stored records. At widths 16, 24 and 32 the 95%-retention ceilings are 88.42%, 85.44% and 87.07%. They concern independent Bernoulli sampling of locations. |
| Electrical implementation and raw records | The width-5 rational replay differed by less than $9\times 10^{-16}$ in required voltage. Forty torus trajectories passed shift, energy and protected-fuse checks. Regenerating specimen 0 for both geometries at all three widths recovered every stored panel value to within $4.3\times10^{-14}$. |
| Adaptive global cost | The independent-translation argument gives the claimed orders. Using two independently seeded decision trees and the covariance inequality improves the expected-cost constants to $0.8L$ on the torus and $0.8\sqrt L$ on the cylinder. Integer ceilings apply to hard caps. The orbit sizes, rather than the order of a possibly nonfaithful group, govern the general bound. The functional-graph example establishes sharpness of the order for regular actions. |
| Scope of the summaries | The earlier finite-width pair scores used the limiting median and an uncapped count of probe calls including repeats. Eight identical weak-arm draws do not establish that the underlying arm is deterministic. The revised manuscript distinguishes sample scores from expectation inequalities. Three simulated widths do not establish an asymptotic influence exponent. |

The nonadaptive symmetry result on the torus is a genuine area-order conclusion for **global** failure with locations fixed before inspection. The adaptive area-order question remains open. The fixed-set proof is closely related to product-measure sparse reconstruction, and the stronger adaptive constant follows from a two-function covariance argument. [Galicza and Pete](https://arxiv.org/abs/2010.10483) · [O’Donnell, Saks, Schramm and Servedio, Appendix B](https://www.cs.cmu.edu/~odonnell/papers/dt-influences.pdf)

The new disorder theorem identifies an exact change in optimal survey geometry for **pair initiation**, and the finite-width experiment independently tests both directions of the change. [Proof and validation](README.md)
