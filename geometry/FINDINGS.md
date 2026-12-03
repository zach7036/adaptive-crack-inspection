# How much can a four-fuse crack change the global failure label?

The label is whether the specimen's peak failure voltage is below its population median. We changed four-fuse patterns and measured how often the label switched. The experiments complement the [proof about the geometry of a final separating crack](protected-paths.md). A criterion for transferring intervention results to an inspection lower bound appears in the [previous addendum](../propagation/FINDINGS.md).

## Bend one crack or change its surroundings?

Partition the mesh into 4-by-4 tiles, with one four-fuse pattern per tile. The straight pattern crosses four consecutive vertical fuses. The jog turns one dual step up and then resumes horizontally. The disconnected control uses exactly the same three vertical fuses as the jog and moves its sole horizontal fuse away from the joint. The straight and jogged patterns differ in both shape and fuse orientation. The jog and its control isolate the position of the horizontal fuse.

For each of the three patterns set $u^4=1-2^{-1/B}$ where $B=(L/4)^2$. With probability one half at least one tile has all four thresholds below $u$. Draw an independent exterior, a nonempty set of flagged tiles from its exact conditional law, and four voltages per shape. Arm A uses a nonweak motif with its original surroundings. Arm B changes the flagged motifs to weak. Arm C redraws the surrounding thresholds inside the flagged tiles while retaining the nonweak motifs. Arm D changes both. Outside those tiles the four arms agree exactly. The other tiles have nonweak motifs throughout. Across shapes we couple the coordinates by permutations in each tile, retaining each shape's correct marginal law. This placement has one fourth as many candidate runs as the separate every-row experiment below.

| Width | Four-fuse pattern | Motif-only flips (95% interval) | Surroundings-only flips | Both changed | Interaction |
|---:|---|---:|---:|---:|---:|
| 32 | Straight | 16.95% (12.64–21.86%) | 12.65% | 19.25% | 5.18% |
| 32 | Jog | 10.20% (7.29–14.61%) | 11.50% | 14.30% | 3.70% |
| 32 | Disconnected | 10.55% (7.32–14.23%) | 13.05% | 14.65% | 4.48% |
| 64 | Straight | 10.95% (7.32–15.47%) | 5.25% | 12.35% | 1.93% |
| 64 | Jog | 6.20% (3.80–10.44%) | 7.00% | 8.90% | 2.15% |
| 64 | Disconnected | 6.35% (3.79–9.74%) | 7.55% | 9.15% | 2.38% |

Each width has 1,000 independent panels of 12 trajectories. Changing the jog produced **6.75 percentage points fewer** motif-only flips than changing the straight run at width 32 (simultaneous interval for jog minus straight, −12.18 to −0.91 points). At width 64 the difference was −4.75 points (−9.77 to +0.59). Jog minus disconnected was −0.35 points at width 32 (−4.41 to +4.87) and −0.15 at width 64 (−3.90 to +4.74). Thus the observed jog-control differences are tiny, but differences of several points remain compatible with the data.

For binary labels $A,B,C,D$, the motif, surroundings and joint flip fractions within a panel are
$$
 F_M=(|A-B|+|C-D|)/2,\quad F_S=(|A-C|+|B-D|)/2,\quad F_J=(|A-D|+|B-C|)/2.
$$
The interaction column reports the mean of $(F_M+F_S-F_J)/2=(A-B-C+D)^2/4$. It gives zero when the motif effect is identical for both surroundings. For instance, at width 64, adding the straight pattern and surroundings flip rates would give 16.20%. The observed joint rate is 12.35%. The difference is exactly twice the estimated interaction. [Complete estimates and intervals](geometry-results.csv)

**Uncertainty.** A whole panel is the sampling unit. Independent calibration uses 7,300 unconditional peak voltages at width 32 and 1,960 at width 64. Enclose both population medians by binomial order-statistic bands, allocating total failure probability 0.025. Sweep both sides of every observed voltage within each band. At the true cutoff each parameter is the mean of independent bounded scores $X_i\in[0,1]$ after mapping signed contrasts to $(1+X)/2$. For a candidate mean $m$, each product $\prod_i(1-f+fX_i/m)$ has expectation one at that mean. Average the products over $f\in\{.025,.05,.1,.2,.4,.7,.95\}$. Markov's inequality gives a one-sided test, and applying it to $1-X_i$ gives the opposite tail. Enlarge the inverted intervals over the cutoff band. Allocate another 0.025 over the twenty tails for six motif effects and four paired contrasts. The six interaction intervals in the CSV form a separate 95% family using the same median bands and twelve tails. The shell-only and both-changed columns are descriptive.

## How much could any pairing of the same four-fuse runs achieve?

Here candidate runs tile **every row** of vertical fuses. The earlier eight-fill study left an upper confidence limit of 20.5% at width 64. A lower-bound proof based on this intervention needs disagreement above 20% to give even a positive bound on the 90%-accurate inspection budget.

Fix the flagged runs and all thresholds outside them. Write $q_0,q_1$ for the weak-specimen probabilities when the flagged runs are filled from the nonweak and weak conditional distributions, respectively. Any joint choice of those fills preserving the two conditional laws has maximal label disagreement
$$
 d^*=\min(q_0+q_1,2-q_0-q_1).
$$
This can be attained by coupling the Bernoulli labels oppositely whenever their marginals allow, then sampling fills given their labels. The target of inference is the mean of $d^*$ over the fixed law of flags and exteriors.

**Held-out upper bound.** Draw $k$ independent fills in each arm given the exterior. Omit one fill from each arm. Predict both omitted labels using the majority over the remaining $2k-2$ labels, with half loss on ties. Average the *sum* of the two omitted errors over all $k^2$ index pairs to obtain $U_k$. Conditional on the training labels, predicting zero gives expected total loss $q_0+q_1$, and predicting one gives $2-q_0-q_1$. Either choice costs at least $d^*$. A fair tie also obeys that bound. Meanwhile if $S$ counts the weak labels across all $2k$ fills, concavity yields $\mathbb E[1-|1-S/k|]\le d^*$. Both inequalities hold separately at each exterior. This produces lower and upper estimators for the same quantity. Individual realized scores need not bound it.

One can evaluate the upper estimator from the two counts $a,b$. There are $(k-a)(k-b)$ omitted pairs with zero weak labels, $a(k-b)+(k-a)b$ with one, and $ab$ with two. For a pair with $t$ weak labels the training count is $a+b-t$. Below $k-1$ charge $t$, above $k-1$ charge $2-t$, and at equality charge one. At $k=8$ the largest possible $U_8$ over the 81 count pairs is $1.5$.

**Fresh confirmation.** On 1,200 new independent exteriors, with eight fills per arm and the cutoff set to the independent calibration median, the mean matched score was **12.34%** and the mean held-out score was **12.72%**. The largest mean held-out score anywhere in the population-median confidence band was 13.30%. The prespecified **one-sided 95% upper confidence limit for optimal disagreement is 16.64%**. This clears the 20% decision threshold in the direction that excludes this method of proving a positive query lower bound at width 64. It applies to every pairing of the two fills at the specified flags and common exterior. Changing the hidden locations, enlarging the edited region or using another width changes the question.

The 1,960 independent calibration voltages give a point median of 12.09891 and a 99% order-statistic band from 12.01375 to 12.19174. Normalize the held-out score by 1.5, take the largest mean over this band and invert the upper binomial relative-entropy bound at one-sided error 0.04. The bound applies to independent scores in $[0,1]$ by the chord bound for the exponential moment. Adding the 0.01 median error gives 0.05 total. The previous near miss informed the choice of target. The fresh cohort uses new IDs, a fixed size and a single upper endpoint. All model-based confidence statements assume numerically accurate peak voltages. [Design](oracle-design.md) · [Result](oracle-results.csv) · [Reproduction instructions](README.md)

The two experiments used 43,200 full trajectories in total. Neither finite-width experiment determines whether the fraction of thresholds needed to predict global failure tends to zero. A natural next intervention would follow a growing crack as it changes direction and compare it with a location-matched control. Such a change would need a new argument for the probability that an inspector touches the chosen locations, since locations selected from a burn history can depend on the measured thresholds.
