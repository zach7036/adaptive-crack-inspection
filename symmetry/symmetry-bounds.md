# Symmetry and single-fuse influence bounds for global electrical failure

Consider a product probability space $\Omega^E$ with independent coordinates $X=(X_e)_{e\in E}$ and a balanced target $Y=Y(X)\in\{0,1\}$ with $\Pr(Y=1)=1/2$. Let a finite group $G$ act on the index set $E$ preserving the product law of $X$ and leaving $Y$ invariant: $Y(g\cdot X)=Y(X)$ for every $g\in G$, where $(g\cdot X)_e=X_{g^{-1}\cdot e}$. Partition $E$ into its $G$-orbits $\mathcal O$.

An inspector has unlimited computation and an independent internal random seed $R$, and queries a (possibly adaptive, random) set $Q\subseteq E$ of coordinates with expected query count $\bar m=\mathbb E|Q|$ and expected orbit loads $q_{\mathcal O}=\mathbb E|Q\cap\mathcal O|$. Write $\mathrm{Acc}=\Pr(\hat Y=Y)=\tfrac12+\alpha$ with $\alpha>0$ for its prediction accuracy.

## Group-symmetry lower bounds

**Theorem 1 (Nonadaptive and adaptive symmetry bounds).** Under the setup above:

1. *(Nonadaptive).* If $Q$ is chosen independently of $X$ (possibly randomly via $R$), then
$$
 \max_{\mathcal O}\frac{q_{\mathcal O}}{|\mathcal O|}
 \;\ge\; 4\alpha^2,
 \qquad\text{so}\qquad
 \bar m \;\ge\; 4\alpha^2 \min_{\mathcal O}|\mathcal O|.
$$
2. *(Adaptive).* For any randomized adaptive inspector,
$$
 \sum_{\mathcal O}\frac{q_{\mathcal O}^2}{|\mathcal O|}
 \;\ge\; 2\alpha^2 - \frac{1}{2|G|},
 \qquad\text{so}\qquad
 \bar m \;\ge\; \sqrt{\left(2\alpha^2 - \frac{1}{2|G|}\right)\min_{\mathcal O}|\mathcal O|}.
$$

### Proof of Part 1 (nonadaptive)

Condition first on the internal seed $R$, fixing a deterministic query set $S=Q(R)\subseteq E$. Expand $Y-\tfrac12=\sum_{\emptyset\ne A\subseteq E}Y_A(X_A)$ in its exact orthogonal Efron–Stein (ANOVA) decomposition, where $Y_A$ depends only on $X_A$, satisfies $\mathbb E[Y_A\mid X_{A\setminus\{e\}}]=0$ for every $e\in A$, and satisfies $\sum_{\emptyset\ne A\subseteq E}\mathbb E[Y_A^2]=\mathrm{Var}(Y)=1/4$. By $G$-invariance of $Y$ and the product measure, $\mathbb E[Y_{g\cdot A}^2]=\mathbb E[Y_A^2]$ for every $g\in G$ and $A\subseteq E$.

For any deterministic $S$, $\mathbb E[Y\mid X_S]-\tfrac12=\sum_{\emptyset\ne A\subseteq S}Y_A(X_A)$, so
$$
 \mathrm{Var}(\mathbb E[Y\mid X_S])
 = \sum_{\emptyset\ne A\subseteq S}\mathbb E[Y_A^2]
 = \frac{1}{|G|}\sum_{g\in G}\sum_{\emptyset\ne A\subseteq g\cdot S}\mathbb E[Y_A^2]
 = \sum_{\emptyset\ne A\subseteq E}\mathbb E[Y_A^2]\,\frac{1}{|G|}\sum_{g\in G}\mathbf 1_{A\subseteq g\cdot S}.
$$
Fix any nonempty $A\subseteq E$ and select any single coordinate $e_0\in A$. Whenever $A\subseteq g\cdot S$ we have $g^{-1}\cdot e_0\in S$. As $g$ ranges over $G$, $g^{-1}\cdot e_0$ visits every element of its orbit $\mathcal O(e_0)$ exactly $|G|/|\mathcal O(e_0)|$ times. Hence
$$
 \frac{1}{|G|}\sum_{g\in G}\mathbf 1_{A\subseteq g\cdot S}
 \le \frac{1}{|G|}\sum_{g\in G}\mathbf 1_{g^{-1}\cdot e_0\in S}
 = \frac{|S\cap\mathcal O(e_0)|}{|\mathcal O(e_0)|}
 \le \max_{\mathcal O}\frac{|S\cap\mathcal O|}{|\mathcal O|}.
$$
Summing over $A$ yields $\mathrm{Var}(\mathbb E[Y\mid X_S])\le \frac14\max_{\mathcal O}|S\cap\mathcal O|/|\mathcal O|$. For a randomized nonadaptive choice $Q(R)$, taking expectation over $R$ inside the sum before taking the maximum over orbits retains exact linearity:
$$
 \mathbb E_R\big[\mathrm{Var}(\mathbb E[Y\mid X_{Q(R)}])\big]
 = \sum_{\emptyset\ne A\subseteq E}\mathbb E[Y_A^2]\,\frac{1}{|G|}\sum_{g\in G}\Pr_R(A\subseteq g\cdot Q(R))
 \le \sum_{\emptyset\ne A\subseteq E}\mathbb E[Y_A^2]\,\frac{q_{\mathcal O(e_0)}}{|\mathcal O(e_0)|}
 \le \frac14\max_{\mathcal O}\frac{q_{\mathcal O}}{|\mathcal O|}.
$$
On the other hand, the Bayes-optimal accuracy satisfies $\alpha\le \mathbb E|\mathbb E[Y\mid R,X_{Q(R)}]-\tfrac12|\le \sqrt{\mathbb E_R[\mathrm{Var}(\mathbb E[Y\mid X_{Q(R)}])]}$ by Cauchy–Schwarz. Squaring gives $4\alpha^2\le \max_{\mathcal O} q_{\mathcal O}/|\mathcal O|\le \bar m/\min_{\mathcal O}|\mathcal O|$.

### Proof of Part 2 (adaptive)

Let $h(X,R)=2\hat Y(X,R)-1\in\{-1,+1\}$ be the signed prediction of the inspector, with mean $\mu=\mathbb E[h(X,R)]$. Draw independent copies $(R_g)_{g\in G}$ of the internal seed, independent of $X$. For each $g\in G$, run the shifted inspector on $X$:
$$
 h_g := h(g^{-1}\cdot X, R_g), \qquad Q_g := g\cdot Q(g^{-1}\cdot X, R_g), \qquad \bar h_g := h_g - \mu.
$$
By $G$-invariance of $Y$ and $X$, $\mathbb E[(2Y-1)\bar h_g]=\mathbb E[(2Y-1)h_g]=2\alpha$ (since $\mathbb E[2Y-1]=0$) and $\mathbb E[\bar h_g^2]=1-\mu^2\le 1$.

Fix distinct $g,g'\in G$, and let $X'$ be an independent copy of $X$ (independent of $X$ and all seeds). Form the hybrid configuration $X^{(g)}$ by setting $X^{(g)}_e=X'_e$ for $e\in Q_g$ and $X^{(g)}_e=X_e$ for $e\notin Q_g$. Define $\widetilde h_{g'}:=h((g')^{-1}\cdot X^{(g)},R_{g'})$ and $\widetilde Q_{g'}:=g'\cdot Q((g')^{-1}\cdot X^{(g)},R_{g'})$.

Conditional on the entire transcript $\mathcal T_g$ of the $g$-shifted inspector (which determines $h_g$ and $Q_g$), every coordinate in $Q_g$ is overwritten in $X^{(g)}$ by fresh $X'$ and every coordinate outside $Q_g$ was never read by $\mathcal T_g$. Hence $(X^{(g)},R_{g'})$ is independent of $\mathcal T_g$ and has the exact original product law. Consequently:

1. $\mathbb E[h_g \widetilde h_{g'}]=\mathbb E[h_g]\mathbb E[\widetilde h_{g'}]=\mu^2$, so
$$
 \mathbb E[\bar h_g \bar h_{g'}]
 = \mathbb E[h_g h_{g'}] - \mu^2
 = \mathbb E[h_g(h_{g'}-\widetilde h_{g'})].
$$
2. Because $X$ and $X^{(g)}$ agree outside $Q_g$ and both runs of the $g'$-shifted inspector share seed $R_{g'}$, their transcripts coincide whenever $\widetilde Q_{g'}\cap Q_g=\emptyset$. Since $|h_g|=1$ and $|h_{g'}-\widetilde h_{g'}|\le 2$,
$$
 |\mathbb E[\bar h_g \bar h_{g'}]| \le 2\Pr(Q_g \cap \widetilde Q_{g'}\ne\emptyset).
$$
3. For each fixed $g'\in G$, the pair $(Q_g,\widetilde Q_{g'})$ has the same joint law as $(Q_g, g'\cdot Q(X',R'))$ with $Q(X',R')$ independent of $Q_g$. By linearity of expectation over $g'\in G$,
$$
 \sum_{g'\ne g}\Pr(Q_g\cap \widetilde Q_{g'}\ne\emptyset)
 \le \sum_{g'\in G}\mathbb E\big|Q_g\cap (g'\cdot Q(X',R'))\big|
 = \mathbb E\left[\sum_{e\in Q_g}\sum_{e'\in Q(X',R')}\sum_{g'\in G}\mathbf 1_{g'\cdot e'=e}\right]
 = \sum_{\mathcal O}\frac{|G|}{|\mathcal O|}\,q_{\mathcal O}^2,
$$
because each pair $(e,e')$ in the same orbit $\mathcal O$ has exactly $|G|/|\mathcal O|$ group elements mapping $e'$ to $e$, and pairs in different orbits have none.

Now set $S=\sum_{g\in G}\bar h_g$. By Cauchy–Schwarz against $2Y-1$ (which has unit second moment),
$$
 (2\alpha|G|)^2
 = \big(\mathbb E[(2Y-1)S]\big)^2
 \le \mathbb E[S^2]
 = \sum_{g\in G}\mathbb E[\bar h_g^2] + \sum_{g\ne g'}\mathbb E[\bar h_g\bar h_{g'}]
 \le |G| + 2|G|^2\sum_{\mathcal O}\frac{q_{\mathcal O}^2}{|\mathcal O|}.
$$
Dividing by $2|G|^2$ yields $\sum_{\mathcal O} q_{\mathcal O}^2/|\mathcal O|\ge 2\alpha^2 - \frac{1}{2|G|}$. Using $\sum_{\mathcal O} q_{\mathcal O}^2\le (\sum_{\mathcal O}q_{\mathcal O})^2=\bar m^2$ gives the stated bound on $\bar m$. $\square$

## Consequences for global electrical failure

Apply Theorem 1 to the global breakdown median bit $Y=\mathbf 1_{V_L<\mathrm{med}(V_L)}$ (which has no atoms and hence satisfies $\Pr(Y=1)=1/2$ exactly). At 90% accuracy ($\alpha=0.40$):

* **Aligned square cylinder** (width and height $L\ge 3$, $2L^2-L$ fuses): under horizontal cyclic shifts and top–bottom reflection ($G=(\mathbb Z/L\mathbb Z)\times\langle\tau\rangle$, $|G|=2L$), every edge orbit has size $2L$ except the single central symmetry row (vertical layer $(L-1)/2$ for odd $L$, horizontal row $L/2$ for even $L$), which has size $L$. Hence
  $$
   \bar m_{90,\mathrm{fixed}}(L) \;\ge\; 0.64\,L,
   \qquad
   \frac{q_{\mathrm{mid}}^2}{L} + \sum_{\mathcal O\ne\mathrm{mid}}\frac{q_{\mathcal O}^2}{2L} \;\ge\; 0.32 - \frac{1}{4L},
   \qquad
   \bar m_{90}(L) \;\ge\; \sqrt{0.32\,L - \tfrac14}.
  $$
  Any nonadaptive inspector avoiding the single central symmetry row (e.g., reading only vertical fuses on even $L$) requires $\bar m_{90,\mathrm{fixed}}(L)\ge 1.28\,L$, and any row-balanced adaptive policy ($\max_{\mathcal O} q_{\mathcal O}\le C\bar m/L$) satisfies $\bar m_{90}(L)=\Omega(L)$.
* **Bi-periodic $L\times L$ torus** (twisted unit vertical cohomology drop $\omega^0=1/L$ on vertical edges and $0$ on horizontal edges, $2L^2$ fuses, full translation group $G=(\mathbb Z/L\mathbb Z)^2$ acting freely with two orbits of size $L^2$):
  $$
   \bar m_{90,\mathrm{fixed}}^{\mathrm{torus}}(L) \;\ge\; 0.64\,L^2,
   \qquad
   \bar m_{90}^{\mathrm{torus}}(L) \;\ge\; \sqrt{0.32\,L^2 - \tfrac12} \approx 0.5657\,L.
  $$
  In particular, **nonadaptive global failure prediction on the bi-periodic torus requires area-order $\Theta(L^2)$ measurements** (and $(1-2\varepsilon)^2 L^2$ at accuracy $1-\varepsilon$).

## Sharpness of both symmetry bounds

**Theorem 2 (Exact sharpness via random functional graphs).** For every finite group $G$ of order $N\ge 2$ acting freely on itself by left multiplication and every $\varepsilon\in(0,1/2)$, there exists an explicit $G$-invariant balanced function $Y_{\mathrm{cyc}}:[0,1]^G\to\{0,1\}$ that:

1. requires at least $(1-2\varepsilon)^2 N$ nonadaptive queries to achieve accuracy $1-\varepsilon$ (by Theorem 1), yet
2. is predicted with accuracy at least $1-\varepsilon$ by a randomized adaptive algorithm with worst-case query budget $O_\varepsilon(\sqrt{N})$ (and expected queries $O(\varepsilon^{-3}\sqrt{N})$).

### Proof

From each $X_g\sim\mathrm{Unif}[0,1)$ decode three mutually independent variables $(U_g,b_g,W_g)\sim\mathrm{Unif}(G)\times\mathrm{Bern}(1/2)\times\mathrm{Unif}[0,1)$ by partitioning $[0,1)$ into $2N$ equal subintervals. Define the functional graph $F(X)$ with outgoing edge $g\mapsto f(g):=g\cdot U_g$, let $C_{\mathrm{all}}\subseteq G$ be the (nonempty) set of all directed-cycle vertices of $F(X)$, let $u^*=\arg\max_{u\in C_{\mathrm{all}}} W_u$ (unique a.s.), and put $Y_{\mathrm{cyc}}(X):=b_{u^*}$. Left multiplication by $h\in G$ induces an isomorphism $F(X)\to F(h\cdot X)$ preserving $(W,b)$, so $Y_{\mathrm{cyc}}$ is $G$-invariant; conditioning on $(U,W)$ shows $\Pr(Y_{\mathrm{cyc}}=1)=1/2$.

**Adaptive algorithm.** Sample $K$ independent uniform starting vertices $v_1,\dots,v_K\in G$. Follow each directed path $v_j\mapsto f(v_j)\mapsto\cdots$ until it hits an already-queried vertex or closes a cycle, adding newly discovered cycle vertices to $C_{\mathrm{seen}}$. Abort and output $0$ if total queries reach a cap $B$; otherwise output $b_{\hat u}$ where $\hat u=\arg\max_{u\in C_{\mathrm{seen}}} W_u$.

1. *Query count.* Each walk visits $T_j$ distinct newly queried vertices with $\Pr(T_j>t)\le\prod_{i=1}^{t}(1-i/N)\le e^{-t^2/(2N)}$ for $t\ge 0$, so $\mathbb E[T_j]\le 1+\int_0^\infty e^{-x^2/(2N)}dx=1+\sqrt{\pi N/2}$. Thus the uncapped total satisfies $\mathbb E[Q_{\mathrm{unc}}]\le K(1+\sqrt{\pi N/2})$. Setting $B=\lceil \frac{3K}{\varepsilon}(1+\sqrt{\pi N/2})\rceil$ gives $\Pr(Q_{\mathrm{unc}}>B)\le \varepsilon/3$ by Markov's inequality.
2. *Lower tail of $|C_{\mathrm{all}}|$.* Choosing $k$ cycle vertices, a permutation on them, and a rooted forest on $G$ rooted at them (counted by Cayley's formula $k N^{N-k-1}$) gives
$$
 \Pr(|C_{\mathrm{all}}|=k)
 = \binom{N}{k}\,k!\,\frac{k N^{N-k-1}}{N^N}
 = \frac{k}{N}\prod_{i=0}^{k-1}\left(1-\frac{i}{N}\right)
 \le \frac{k}{N}.
$$
Hence $\Pr(|C_{\mathrm{all}}|\le \lfloor\eta\sqrt{N}\rfloor)\le \frac{\eta^2}{2}+\frac{\eta}{2\sqrt{N}}$ for every $\eta>0$.
3. *Unseen cycle vertices.* Fix $u\in G$ and component size $m\in\{1,\dots,N\}$. For $u$ to lie on a cycle of a component $T(u)$ of size $m$, choose the other $m-1$ vertices in $\binom{N-1}{m-1}$ ways, an arbitrary mapping on the remaining $N-m$ vertices in $(N-m)^{N-m}$ ways, and a connected functional graph on $m$ vertices with $u$ on a cycle of length $k\in\{1,\dots,m\}$ in $\sum_{k=1}^m\binom{m-1}{k-1}(k-1)!\,k m^{m-k-1}$ ways. Observe the exact telescoping identity
$$
 \sum_{k=1}^m\frac{(m-1)!}{(m-k)!}\,\frac{k}{m^k}
 = \sum_{k=1}^m\left(\frac{(m-1)!}{(m-k)!m^{k-1}}-\frac{(m-1)!}{(m-k-1)!m^k}\right)
 = 1.
$$
Therefore,
$$
 \Pr\big(u\in C_{\mathrm{all}},\;|T(u)|=m\big)
 = \binom{N-1}{m-1}\frac{m^{m-1}(N-m)^{N-m}}{N^N}.
$$
A vertex $u\in C_{\mathrm{all}}$ is missed by all $K$ walks with probability $(1-m/N)^K\le e^{-Km/N}$ (zero for $m=N$). By Robbins' Stirling bounds $n!=\sqrt{2\pi n}(n/e)^n e^{\theta_n}$ with $\frac{1}{12n+1}<\theta_n<\frac{1}{12n}$, for every $1\le m\le N-1$ we have $\theta_N-\theta_m-\theta_{N-m}<0$ (since $12(N-1)+1<12N$) and therefore
$$
 N\binom{N-1}{m-1}\frac{m^{m-1}(N-m)^{N-m}}{N^N}
 = \frac{N!\,m^m(N-m)^{N-m}}{m!(N-m)!\,N^N}
 < \frac{1}{\sqrt{2\pi}}\sqrt{\frac{N}{m(N-m)}}.
$$
Splitting the sum at $m\le N/2$ (bounded by $\sqrt{2}\int_0^\infty x^{-1/2}e^{-Kx/N}dx=\sqrt{2\pi N/K}$) and $m>N/2$ (bounded by $e^{-K/2}\sqrt{2}\sum_{j=1}^{\lceil N/2\rceil}j^{-1/2}\le 2\sqrt{2}\,e^{-K/2}\sqrt{N}$) yields $\mathbb E[|C_{\mathrm{all}}\setminus C_{\mathrm{seen}}|]\le (\frac{1}{\sqrt{K}}+\frac{2}{\sqrt{\pi}}e^{-K/2})\sqrt{N}\le 2\sqrt{N/K}$ for every $N\ge 2$ and $K\ge 1$.

Because the priorities $W$ are independent of $F(X)$ and $v_1,\dots,v_K$, we have $\Pr(\hat u\ne u^*\mid F,v)=|C_{\mathrm{all}}\setminus C_{\mathrm{seen}}|/|C_{\mathrm{all}}|$. Splitting on $|C_{\mathrm{all}}|\ge\eta\sqrt{N}$ gives
$$
 \Pr(\hat Y\ne Y_{\mathrm{cyc}})
 \le \frac{\varepsilon}{3} + \frac{\eta^2}{2} + \frac{\eta}{2\sqrt{N}} + \frac{2}{\eta\sqrt{K}}.
$$
Choosing $\eta=\sqrt{\varepsilon/2}$ and $K=\lceil 72/\varepsilon^3\rceil$ bounds the error by $\varepsilon$ for all $N\ge 36/\varepsilon$ (and for smaller $N$ reading all $N$ coordinates costs $N=O_\varepsilon(\sqrt{N})$). $\square$

## Cliff-free single-fuse influence bound

For any coordinate $e\in E$, define its resampling influence $\mathrm{Inf}_e(Y)=\Pr(Y(X)\ne Y(X^{\oplus e}))$, where $X^{\oplus e}$ replaces only $X_e$ by an independent copy $X'_e$.

**Proposition 3 (Adaptive influence lower bound).** For any balanced target $Y$ on $\Omega^E$ and any randomized adaptive inspector with expected orbit loads $q_{\mathcal O}$ achieving accuracy $\tfrac12+\alpha$,
$$
 \alpha \;\le\; \sum_{e\in E}\Pr(e\in Q)\,\mathrm{Inf}_e(Y)
 \;=\; \sum_{\mathcal O} q_{\mathcal O}\,\mathrm{Inf}_{\mathcal O}(Y)
 \;\le\; \bar m\max_{e\in E}\mathrm{Inf}_e(Y).
$$
In particular, $\bar m_{90}\ge 0.40/\max_e\mathrm{Inf}_e(Y)$ with no 20% threshold cliff.

*Proof.* Run the inspector on $X$ with seed $R$, querying distinct coordinates $e_1,\dots,e_\tau$ ($\tau=|Q|\le |E|$). Define hybrids $X^{(0)}=X$ and let $X^{(t)}$ overwrite $e_1,\dots,e_{\min(t,\tau)}$ with an independent copy $X'$. Conditional on the transcript $\mathcal T_{t-1}$ prior to step $t$, whether $t\le\tau$ and the edge $e_t$ are determined, while $X^{(t-1)}$ retains the exact unconditional product law independent of $\mathcal T_{t-1}$. Thus $\Pr(Y(X^{(t-1)})\ne Y(X^{(t)})\mid \mathcal T_{t-1})=\mathbf 1_{t\le\tau}\,\mathrm{Inf}_{e_t}(Y)$. Since $X^{(\tau)}$ is independent of the full transcript, $\Pr(\hat Y=Y(X^{(\tau)}))=1/2$, so $\alpha\le \Pr(Y(X^{(0)})\ne Y(X^{(\tau)}))\le \sum_{t=1}^{|E|}\mathbb E[\mathbf 1_{t\le\tau}\mathrm{Inf}_{e_t}(Y)]=\sum_e\Pr(e\in Q)\mathrm{Inf}_e(Y)$. $\square$

## Toroidal dynamics and sharpened crack geometry

On the bi-periodic $L\times L$ torus $T_L=(\mathbb Z/L\mathbb Z)^2$ ($L\ge 3$) with unit vertical cohomology 1-form $\omega^0$, the edge currents $i_e=\omega^0_e+\psi(a_e)-\psi(b_e)$ minimize Dirichlet energy $\sum_{e\in H}i_e^2$ over periodic potentials $\psi:T_L\to\mathbb R$, uniquely determining $i_e$ on every live edge. Every bridge of a connected surviving graph $H$ separates $T_L$ into two vertex sets with a single connecting edge, so Kirchhoff's current law forces zero current on every bridge. By induction, **every positive-current deletion preserves global connectivity of $H$ up to disconnection** (when no vertically winding loop survives and $i_e\equiv 0$).

Because Kirchhoff's current law holds at all $L^2$ vertices with no bus boundary, the cut-protection lemma applies at every vertex. At disconnection, lifting the surviving subgraph $H$ to the vertical universal cover $\mathbb Z\times(\mathbb Z/L\mathbb Z)$ yields only finite connected components (any component containing vertices differing by a nonzero vertical shift $(kL,0)$ would project to a vertically winding loop, forcing nonzero Dirichlet energy). Coloring vertices reachable from $\{y\le 0\}$ in the lifted surviving graph produces a burned dual cut separating $\{y\le 0\}$ from large $y$; projecting a horizontally winding dual cycle of that cut to $T_L$, reducing edges modulo $2$, and decomposing the resulting Eulerian dual subgraph into edge-disjoint simple cycles yields at least one simple burned dual cycle in $T_L^*$ that crosses the vertical meridian $\{((y,0),(y+1,0)):0\le y<L\}$ an odd number of times. Consequently, on $T_L$:

1. *Vertical span.* For every fixed $0<c<1/2$, every simple horizontally winding burned dual cycle at disconnection visits more than $\lfloor c\log L/\log\log L\rfloor$ distinct dual rows with failure probability at most $L(1-p_w)^{\lfloor L/2\rfloor}\le L\exp(-L^{1-2c+o(1)})$.
2. *Turns and length.* Every crossed fuse now has two interior endpoints, so $\sum_v s_v=2n$ for every simple dual cycle of length $n$. Read-two Cauchy–Schwarz gives survival probability at most $\prod_v(1-s_v/24)^{1/2}\le (23/24)^n$, doubling the decay exponent from $\tfrac12\log(24/23)=0.021280$ to $\log(24/23)=0.042560$. At $\alpha=1/160$, $h(\alpha)+\alpha\log 2=0.042282<\log(24/23)$, so with probability $1-O(L^2 e^{-\gamma L})$ every simple winding cycle of length $n$ makes more than **$n/160$** right-angle turns, crosses more than **$L/320$** horizontal primal fuses, and has total length exceeding **$(1+1/320)L$**.
