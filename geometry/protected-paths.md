# Protected fuses force transverse excursions in the final crack

Consider the aligned square cylinder of circumference and height $L\ge 3$, with its horizontal direction periodic and independent unit-uniform thresholds. At each step the dynamics selects a surviving fuse of largest absolute unit-voltage current divided by its threshold. The applied voltage is the running maximum of the voltage needed for each selected burn. A crack path lies in the dual lattice and crosses burned primal fuses. A winding path goes around the periodic direction.

**Theorem.** Fix $0<c<1/2$. With probability tending to one as $L\to\infty$, every simple winding cycle in the burned fuses at disconnection visits more than $\lfloor c\log L/\log\log L\rfloor$ distinct dual rows. With probability at least $1-O(L^2e^{-\gamma L})$ for an absolute $\gamma>0$, every such cycle of length $n$ also makes more than $n/400$ right-angle turns. Both assertions hold simultaneously for all cycles, including ones assembled from several pre-existing cracks. Logarithms are natural.

The row count gives a lower bound on the **vertical span** of the final separating crack. A count of turns alone would allow a path to zigzag between two rows forever. The result leaves open the scale of typical transverse fluctuations, the breakdown field and the query cost of predicting global failure.

## Which thresholds can never burn?

Let $S$ be any set of interior primal vertices, and let $e$ be a fuse in its edge boundary $\partial S$. If its initial threshold satisfies
$$
 t_e>\sum_{f\in\partial S\setminus\{e\}} t_f,
$$
then $e$ survives every step. Indeed, extend each instantaneous current by zero on removed edges. Kirchhoff's current law gives $|i_e|\le\sum_{f\in\partial S\setminus\{e\}} |i_f|$. Whenever $i_e\ne0$, some other live boundary fuse has strictly larger $|i_f|/t_f$ than $|i_e|/t_e$. A zero-current edge cannot win a positive-current step. This proof covers every extremal step within an avalanche.

At one interior vertex the probability that a specified incident edge dominates the other three is $\int_0^1 t^3/6\,dt=1/24$. For an edge with two interior endpoints, condition on its threshold $t$. Its two sets of three competitors are disjoint and the conditional probability of domination at each end is $t^3/6$. Thus the probability of this local survival certificate at either endpoint is exactly $2/24-1/252=5/63$. This fraction describes a sufficient certificate. Further edges can survive for other reasons.

## A barrier crossing a horizontal strip

Number the $L$ dual rows, or equivalently primal vertical layers, from $0$ through $L-1$. Fix an interval of $w<L$ such rows and one column. The corresponding $w$ vertical fuses form a chain. Choose one additional vertical fuse immediately beyond an end of the chain, using the end that admits an extra fuse inside the mesh. The $w$ vertices between this extra fuse and successive chain fuses are all interior. Include both horizontal fuses incident to each of these vertices.

Fix $a\in(0,1)$. Require the $w$ chain thresholds to exceed $a$ and the **sum** of the extra vertical threshold and the $2w$ horizontal thresholds to be below $a$. Each chain edge is then protected by the preceding cut inequality. Take $S$ to be the intervening column vertices from the extra fuse up to that edge. The rest of its boundary uses only the extra fuse and a subset of the designated horizontal fuses. This protects the entire chain throughout loading, independently of the exterior strengths.

![A protected chain across four dual rows.](barrier.png)

The probability of this event at a specified column is exactly
$$
 p_w=(1-a)^w\frac{a^{2w+1}}{(2w+1)!}.
$$
The fraction is the volume of a simplex in the unit cube. Choose $\lfloor L/2\rfloor$ pairwise nonadjacent columns around the cylinder. Their threshold sets are disjoint, so the barrier events for this strip are independent. A winding dual cycle confined to the strip must cross each column through a vertical fuse in the strip. A single protected chain prevents this. A union bound over strip positions gives
$$
 \Pr(\text{some winding burned cycle fits in }w\text{ rows})
 \le (L-w+1)(1-p_w)^{\lfloor L/2\rfloor}.
$$
No independence between overlapping strips is needed. For fixed $a$, $\log p_w=-2w\log w+O_a(w)$. At $w=\lfloor c\log L/\log\log L\rfloor$, the number of independent chances times their success probability is $L^{1-2c+o(1)}$. This proves the row bound. The constant $1/2$ comes from this construction and need not be optimal.

## How many times must the crack turn?

Consider any fixed simple dual path or cycle of $n$ distinct edges. At each interior primal vertex $v$, mark its $s_v$ incident fuses crossed by the path. Each crossed edge has at least one interior endpoint, so $\sum_v s_v\ge n$. Domination of the other three thresholds by two different edges at the same vertex is impossible. Hence the probability of **no** marked edge dominating there is $1-s_v/24$.

Each independent threshold enters at most two of these local tests. If $A_v$ is the indicator of passing the test at $v$, iterative Cauchy–Schwarz gives $\mathbb E\prod_v A_v\le\prod_v(\mathbb E A_v^2)^{1/2}$. To see this, integrate one threshold at a time. It appears in at most two factors, which can be replaced by the square roots of their respective integrated squares. Repeating gives their full $L^2$ norms. This is the read-two case of generalized Hölder. [Read-k product inequality, Lemma 16](https://drops.dagstuhl.de/storage/00lipics/lipics-vol325-itcs2025/html/LIPIcs.ITCS.2025.47/LIPIcs.ITCS.2025.47.html)

The entire path could burn only if all its tests pass. Its probability is at most
$$
 \prod_v(1-s_v/24)^{1/2}\le (23/24)^{n/2}.
$$
For a specified starting vertex and first direction, a simple path is determined by where it turns and whether it turns left or right. At most $4L^2\sum_{j\le\alpha n}\binom{n}{j}2^j$ walks of length $n$ have at most $\alpha n$ turns. This upper bound includes cycles by choosing a starting point and forgetting the final turn back into the first edge. With $h(x)=-x\log x-(1-x)\log(1-x)$, the sum is at most $\exp(n[h(\alpha)+\alpha\log2])$ for $0<\alpha<1/2$. At $\alpha=1/400$ the exponent is $0.019209$, below $\tfrac12\log(24/23)=0.021280$. Sum the resulting geometric tail over $n\ge L$. This proves the turn bound with any $\gamma$ up to the difference of the two exact exponents.

In particular every winding cycle requires more than $L/800$ transverse dual steps with the same probability. Each such step can meet at most two turns, and winding requires at least $L$ horizontal steps. Thus at least this many **horizontal primal fuses** participate in every winding fracture on the stated event.

At disconnection a winding burned dual cycle exists. Color primal vertices by whether surviving edges connect them to the bottom bus. Every edge between colors is burned. These edges give even degree in the dual around every face, including the triangular faces at a bus. Their duals decompose into simple cycles. A vertical primal path from bottom to top changes color an odd number of times. At least one cycle therefore crosses this path with odd parity and winds around the cylinder.

These estimates address the range and number of turns of every winding cycle. The roughness exponents studied numerically in the fracture literature describe other observables, such as scale-dependent crack-width fluctuations. [Zapperi, Nukala and Šimunović, Physical Review E (2005)](https://doi.org/10.1103/PhysRevE.71.026106)

## A reachable straight crack whose tip currents vanish

For every odd $L\ge5$ and $1\le r\le L-3$, there is an open set of threshold assignments on which $r$ consecutive central-row vertical fuses burn first. After at most six additional burns, the two surviving vertical fuses immediately outside that run both carry exactly zero current at unit voltage. A path between buses still conducts.

Take the three other edges incident to the upper endpoint of each of these two tip fuses as six designated guard edges. The graph with the seed and all guards removed is connected. Each tip upper endpoint hangs from its lower endpoint, the lower half reaches the bottom bus, the other upper vertices reach the top bus, and at least one other central crossing survives.

Before any guard burns, reflection across the central row sends the potential to one minus itself. In the upper half the potential measured relative to $1/2$ solves a network with the top at $1/2$ and a shunt of conductance two at each surviving central crossing. The strong maximum principle gives a positive value at every upper vertex. Thus every live central fuse carries strictly positive current for **each** possible subset of seed deletions. Their minimum positive unit current over these finitely many states is $m>0$.

Take cutoff voltage $v_0=1/2$ and every exterior threshold, including the tips, above $v_0$. Unit-voltage currents have magnitude at most one by the maximum principle. Over all subsets of seed and guard deletions let $g$ be the minimum of the positive unit-current magnitudes on guards (or one if there are none). Choose $0<\eta<\min(v_0,v_0g)$, all guard thresholds strictly between $\eta/2$ and $\eta$, and all seed thresholds strictly below $m\eta/2$. The seeds go first. By cutoff $v_0$, any remaining guard must have zero current, since a positive-current guard would have been eligible to burn. Deleting the remaining zero-current guards preserves the potentials by Kirchhoff's law and uniqueness. In that graph both tip currents vanish. These strict inequalities define a positive-probability set under iid uniform thresholds; the proof makes no frequency claim uniform in $L$ or $r$.

An exact rational replay at $L=7$, $r=3$ gives each tip current $1360/6027$ immediately after the seed burns and exactly zero after the six guards burn. All nine burns occur before the chosen cutoff. The next required voltage is $111803475/34995808>3$. Thus seed length and small total damage alone cannot give a positive deterministic lower bound for both collinear tip currents. A propagation argument can still use other growing directions or probabilistic control of where shielding occurs. [Exact replay](check_shield.py)
