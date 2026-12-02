# Does an early crack predict global failure?

The original manuscript proves how many initial thresholds must be inspected to predict crack initiation. For global failure, one sufficient condition for an area-order lower bound is that the first connected 16-fuse crack and the global failure voltage have median labels agreeing by more than 60% plus a fixed margin as width grows. This study follows that target at three larger widths and introduces a second test based on intervening on a specimen's initial strengths.

## Larger meshes

| Width | Study | Specimens | Agreement | 95% interval | At failure voltage | Median voltage ratio |
|---|---|---|---|---|---|---|
| 80 | Initial | 800 | 62.5% | 55.7%–70.0% | 14.6% | 0.898 |
| 96 | Initial | 800 | 63.2% | 55.9%–69.4% | 10.8% | 0.872 |
| 128 | Initial | 400 | 59.5% | 49.5%–68.1% | 5.8% | 0.854 |
| 128 | Fresh confirmation | 1,600 | 59.25% | 55.8%–63.0% | 5.6% | 0.858 |

The agreement compares the signs of each time relative to its own population median. The point estimate uses both sample medians. Terminal means that the first 16-fuse component appears at the final applied voltage, including subsequent burns at that voltage. The voltage ratio is the median of specimen-wise initiation voltage divided by failure voltage. Each width has independent simulation streams. The three initial confidence intervals have at least 95% simultaneous coverage under the model, subject to numerical accuracy of the solver.

After the initial 400 specimens at width 128, we fixed a separate 1,600-specimen confirmation, using fresh IDs and neither of the initial sample's median cuts. The fresh cohort gave **948 agreements in 1,600 specimens, or 59.25% agreement (55.8%–63.0% standalone 95% interval)**. The fresh interval spans the 60% transfer threshold. The original three-width intervals all include 60%. The earlier width-64 full-cohort estimate was 65.7%. These comparisons establish neither a limiting agreement nor a necessary measurement share for global failure. The first size-16 component reached its target before the final applied voltage in 94.4% of the fresh width-128 specimens. A median voltage ratio near 0.86 still places initiation fairly late in the loading history at this width.

![Median-label agreement at larger widths and label changes following paired interventions](inspection-results.png)

The dashed lines mark the sufficient transfers. The earlier width-64 interval, the initial larger-width family, and the independent width-128 confirmation have the separate coverage statements described in their respective studies.

## A direct lower bound from paired interventions

Let $B$ disjoint groups of independent thresholds each have the same prespecified probability $p=1-2^{-1/B}$ of meeting a weakness criterion that uses only that group. The groups can have other thresholds as well, and some thresholds may belong to no group. For any binary target $Y$ and any inspector with a worst-case cap of $m$ original-threshold readings, write $e_m$ for its error on the original input law.

1. Draw a specimen $X_0$ conditional on **no weak groups**. This event has probability $1/2$.
2. Independently of that specimen, draw the weak-group positions according to independent Bernoulli($p$) flags conditional on **at least one** flag.
3. Change only the selected groups to form $X_1$, drawing their full strengths from the correct weak-group conditional laws, independently across groups. More generally one can couple the edited and original strengths differently if both conditional specimen laws and the independence of the chosen locations from $X_0$ are preserved. Leave the exterior identical.

**Proposition.** Let $d=\Pr(Y(X_0)\ne Y(X_1))$. Then, for $0\le m\le B$,

$$
2e_m \;\ge\; d-2(1-2^{-m/B}).
$$

For a 90%-accurate inspector this gives the finite-width bound

$$
m_{90}\;\ge\; B\log_2\!\left(\frac{1}{1-(d-0.20)_+/2}\right).
$$

**Proof.** Run both inspections with the same routing seed. On $X_0$ the group indices touched are independent of the chosen edit locations. If $k$ distinct groups are touched, the probability of touching at least one edit location is $(1-(1-p)^k)/(1-(1-p)^B)=2(1-2^{-k/B})$. Reading a threshold outside the groups has no effect on this probability. Until the first edit location is touched, both inspections follow the same transcript, so their outputs coincide. Whenever the true labels disagree, at least one prediction is wrong or an edit location was touched. The two conditional error probabilities sum to $2e_m$ because their input laws form an equal mixture giving the original specimen distribution. Apply $k\le m$ and rearrange. For $m>B$ the lower bound is automatic. This proof makes no assumption about the direction in which damage changes the voltage.

For example, if $Y$ itself is the indicator of at least one weak group, then $d=1$ and the formula gives $m_{90}\ge B\log_2(5/3)$. For the global median bit the essential unknown is the actual label-flip probability. With fixed-size groups, $B$ grows proportionally to area. A limiting flip probability above 20% by a fixed margin would suffice for an area-order lower bound, even when flips in opposite directions cancel in a correlation measurement. The common-transcript argument is related to classical query lower bounds from distinguishing inputs that differ on hidden coordinates. [Ben-David and Kothari, 2016](https://arxiv.org/abs/1605.09071)

## Which interventions changed the label?

Partition the vertical bonds in each row into consecutive, disjoint four-bond runs. There are $J=L^2/4$ runs at the widths tested. Call a run weak if all four thresholds are at most $u=(1-2^{-1/J})^{1/4}$. The probability that the entire mesh contains no weak run is exactly one half. The expected number of flagged runs in the positive arm is $2J(1-2^{-1/J})$, approaching $2\log 2$ (about 1.39 runs or 5.55 vertical thresholds). This criterion uses original strengths. Whether the four bonds ultimately form a physical crack is decided by the dynamics.

For each independent pair, sample a background with no weak run and an independent pattern of run flags conditional on a nonempty pattern. For each flagged run use four fresh strengths uniform on $[0,u]$. Three interventions use the same null specimen, flagged runs and conditional replacement values:

- **Run only.** Replace the four strengths in each flagged run.
- **8 × 8 tile.** Replace all vertical and assigned horizontal strengths of the aligned tiles containing flagged runs, including fresh nonweak strengths in unflagged runs there.
- **16 × 16 tile.** Apply the same rule with the larger aligned tiles.

Each nonweak four-tuple is drawn by rejection from the independent uniform law; horizontal strengths are independent uniforms. In each intervention $X_1$ has exactly the required conditional law. For tiles the flag is the union of constituent run flags, independently across tiles before conditioning. The number of groups is $B=J$ for runs or $(L/s)^2$ for side-$s$ tiles. The cost bound changes with this denominator. A tile includes the interior horizontal row just above each vertical layer, where present. All other bonds are identical in the two copies.

| Width | Replacement | Pairs | Label flips | 95% interval | Weak only after | Weak only before |
|---|---|---|---|---|---|---|
| 32 | Four-bond run | 600 | 21.5% | 16.2%–27.4% | 13.2% | 8.3% |
| 32 | 8 × 8 tile | 600 | 24.8% | 18.9%–31.8% | 13.5% | 11.3% |
| 32 | 16 × 16 tile | 600 | 36.5% | 30.1%–42.8% | 21.3% | 15.2% |
| 64 | Four-bond run | 600 | 11.2% | 5.8%–17.6% | 6.8% | 4.3% |
| 64 | 8 × 8 tile | 600 | 16.5% | 10.4%–22.0% | 7.8% | 8.7% |
| 64 | 16 × 16 tile | 600 | 19.5% | 14.2%–26.5% | 9.7% | 9.8% |

At width 64 the independent four-bond intervention changed an average of 5.61 of the 8,128 initial strengths and flipped 67 of 600 labels, with a simultaneous upper confidence limit of 17.6%. Thus this specific intervention falls below the 20% transfer target at that width. At width 32 the same intervention produced 79 flips toward a weak failure label and 50 in the opposite direction. Counting only their difference would hide much of the response. The 16 × 16 intervention at width 32 clears the flip threshold, but with only four disjoint tiles the inferred integer lower bound is one reading. None of these finite-width estimates improves the previously established general cylinder bound. Enlarging the edit region can increase disagreement while reducing the number of candidate regions.

The paired outcome is a response to the specified joint intervention. Replacing several strengths changes both the weakest run and, for tiles, its surroundings. A flip does not establish a causal effect of one specified fuse or reproduce a physical inspection procedure. Trials across the three interventions are paired. The reported six intervals cover the six marginal flip probabilities simultaneously.

## Can a better choice of replacements make the labels disagree more often?

The independent replacement rule is one choice of how to pair specimens with a fixed exterior. We can bound the **best possible pairing**, while keeping both conditional specimen laws exactly correct. In this experiment the edit set $H$ is the specific set of flagged four-edge runs. Write $E$ for the thresholds outside $H$. Given $H,E$, let $q_0$ and $q_1$ be the global weak-specimen probabilities under the null and positive fills, respectively. Then the maximum conditional disagreement is

$$
d^*(H,E)=1-|1-q_0-q_1|.
$$

Indeed, the two Bernoulli labels can be made opposite with this probability by using opposite ends of a common uniform interval for their respective events. Given those labels, draw the remaining strengths from the correct arm-specific conditional laws. This preserves both marginals and the independence of $H$ and $X_0$, so the inspection bound holds with $d=\mathbb E d^*(H,E)$. Equivalently $d/2$ is the minimum error of an observer who sees all of $H,E$ and must predict the label of a uniformly chosen arm without knowing the arm. The optimization here is over completions at the given locations and exterior; it fixes their joint law.

**Finite-replica bound.** Draw $k$ independent fills from each arm per exterior. Let $S$ be the total number of weak-specimen labels among these $2k$ draws and put $D_k=1-|1-S/k|$. This is the fraction of opposite-label pairs in the best matching of the two lists. Conditional on $H,E$,

$$
\left(1-\binom{2k}{k}4^{-k}\right)d^*(H,E)
\;\le\; \mathbb E[D_k\mid H,E]\;\le\;d^*(H,E).
$$

For the upper bound use concavity of the tent $g(z)=2\min(z,1-z)$, since $D_k=g(S/(2k))$. For the lower bound put $p=(q_0+q_1)/2$. Replacing two independent Bernoulli trial probabilities by their common average, with their sum fixed, increases their product. Conditional on the other trials, the coefficient of that product in the expectation of $g$ is the nonpositive second difference of the discrete tent. Pair each of the $k$ trials of type 0 with a trial of type 1 and average their parameters, one pair at a time. The resulting binomial expectation $h(p)=\mathbb E[g(\mathrm{Bin}(2k,p)/(2k))]$ is a lower bound. This Bernstein polynomial is symmetric and concave: its second derivative is a positive multiple of a binomially weighted sum of the same nonpositive second differences. On $[0,1/2]$ its values therefore lie above the chord joining $0$ and $h(1/2)$, with the corresponding bound on the other half. The symmetric binomial sum gives $h(1/2)=1-\binom{2k}{k}/4^k$ (pair terms about $k$ and telescope the first absolute moment). Equality in the lower bound occurs at $q_0=q_1=1/2$. With one replica per arm this implies that the best coupling improves on independent replacement by a factor of at most two. For eight replicas per arm the multiplier is about 0.804. All inequalities survive averaging over exteriors.

| Width | Independent exteriors | Fills per arm | Mean matched disagreement | 95% bounds on optimal disagreement |
|---|---|---|---|---|
| 32 | 600 | 8 | 21.5% | 15.9%–34.3% |
| 64 | 1,000 | 8 | 11.4% | 7.8%–20.5% |

For the fresh width-64 exteriors the largest attainable disagreement, averaged over exteriors, is bounded between 7.8% and 20.5% with the stated family coverage. These bounds leave open whether optimized pairing reaches 20% at this width. This estimate uses all 16 voltages per exterior without treating them as 16 independent specimens. The result concerns the chosen four-bond weakness criterion and fixed exterior law. A different geometric criterion, for example one involving a bent crack and its surrounding damage, would require its own calculation.

For uncertainty, each independent exterior contributes one bounded statistic $D_8$, regardless of dependence of the 16 labels through that exterior. Sweep the independent global median band as before. At the true cutoff, invert the two one-sided Chernoff bounds for independent $[0,1]$ variables to get a confidence interval for the mean of $D_8$. The binomial relative-entropy form applies since $\exp(t x)\le 1-x+x\exp(t)$ on $[0,1]$ for real $t$. Divide the upper endpoint by the multiplier and cap it at one to bound $d$; its lower endpoint already bounds $d$ from below. Allocate 0.025 total error to the two median bands and 0.025 to the two bounded-mean intervals. This fresh follow-up has its own 95% family coverage.

## Numerical validation and statistical coverage

The new solver forms a fill-reducing symmetric permutation and a pristine sparse Cholesky factor. After each nonzero-current burn it downdates that factor by the deleted edge's incidence vector and solves the updated Dirichlet system. The original symbolic factor pattern suffices: the endpoints of an interior edge occur together in the pristine elimination graph, and each column's later neighbors form a clique in the filled graph. Thus the update vector's active support is contained in that clique as elimination proceeds. For an edge incident on a bus the update vector has only one nonzero entry. The two bus potentials and the horizontal period follow the original cylinder convention; the applied voltage is the running maximum of required voltages. Currents, factors and strengths are stored in double precision. This speeds up larger-width sampling without approximating the electrical interactions by a spatial cutoff.

Complete burn orders agreed with the published solver on 14 independent trajectories (8 at width 16, 4 at 32 and 2 at 64). Their maximum absolute difference in individual required voltages was below $1.8\times10^{-11}$. Separate sparse LU refactorization checks matched all 1,701, 1,782 and 3,360 burn identities on one additional specimen each at widths 80, 96 and 128; maximum absolute voltage discrepancy was below $3.8\times10^{-10}$. Ten archived width-64 outcomes also matched for both initiation and failure voltage. These checks use the published $10^{-9}$ live-current disconnection tolerance. In exact arithmetic an intact simple bar-to-bar path has at most $L(L-1)+1$ edges and total signed drop one. At least one live drop must therefore exceed $6\times 10^{-5}$ even at width 128, well above the cutoff. For the general numerical method, see [Davis and Hager on sparse Cholesky modifications](https://people.engr.tamu.edu/davis/publications_files/Modifying_a_Sparse_Cholesky_Factorization.pdf).

For the larger-width study, use binomial order-statistic intervals for six population medians with a total error allowance of 0.025. For each mesh width, sweep both median intervals, including both sides of each observed value, and take the smallest and largest possible numbers of agreements. At the unknown true cuts the number is binomial. Enlarge the exact binomial (Clopper–Pearson) interval over that count range, allocating 0.025 across the three widths. A union bound gives the stated family coverage without requiring independence between the rank bands and validation successes. For the paired study use the original project's independent peak-voltage calibration arrays, allocating 0.025 across two medians and 0.025 across six flip intervals. Each 95% coverage statement applies to its own analysis family. The fresh timing confirmation uses the same rank construction with the entire 0.05 error allowance for that single width. Across the studies we computed 34,000 trajectories: 3,600 ordinary specimens, 4,800 trajectories in paired interventions, and 25,600 conditional fills on 1,600 independent exteriors. The statistical intervals address Monte Carlo sampling under the specified model.

[Study design](design.md) · [Timing results](larger-width-results.csv) · [Paired results](paired-results.csv) · [Fresh width-128 confirmation](confirmation-128-results.csv) · [Conditional replica results](replica-results.csv) · [Reproduction instructions](README.md)
