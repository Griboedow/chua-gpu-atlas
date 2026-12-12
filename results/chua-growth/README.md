# How many layers can share one voltage word?

**Arbitrarily many.** Choose any positive integer $m$. For a suitable $N$, at least $m$ different global layers have representatives with $5N$ voltage maxima, $8N$ diode switches and exactly the same cyclic word $(LLRR)^N$. Their knots are distinct even up to reflection. Only $\beta$ needs to vary between the representatives.

The key is to write $N=dn$. A return pattern lasting $n$ turns can be followed $d$ times, on separate strands, before the trajectory closes. The integer $d$ survives as a winding number around a knotted saddle orbit. Different feasible factorizations give provably different layers.

[Counting formula](#how-the-logarithm-arises) · [Typical and exceptional counts](#how-many-divisors-contribute) · [Precision and width](#how-much-precision-is-enough) · [Arithmetic checks](#check-the-calculation)

**Stronger count.** [The exponential construction](EXPONENTIAL.md) keeps even the same factorization and still gives exponentially many knots. The argument below explains the simpler arithmetic mechanism and proves the companion and covering lemmas used there.

## Growth theorem

Use the [lossless three-segment model and atlas box](../chua-global/CLASSIFICATION.md#1-the-objects). A global layer is a connected component of parameters together with a primitive strictly attracting periodic orbit up to phase. Count centrally inverted partners once. The outward crossings of the two outer equilibrium levels give a cyclic word in $L,R$ of length $J$. Let $L(Q)$ count all such layers with $J\le Q$. Counting just one satellite per eligible factorization gives, with natural logarithms,

$$
\boxed{L(Q)\ \ge\ \tfrac18 Q\log Q-O(Q).}
$$

The lower bound is realized by representatives on the classical line

$$
\alpha=9,\quad m_0=-8/7,\quad m_1=-5/7,\quad \gamma=0,
\quad 14\le\beta\le14.7.
$$

It still holds on any fixed neighborhood along this line of the [asymmetric saddle tangency](../chua-torus-saddle/README.md) at $\beta_*\approx14.30791557170643$. The settings of different representatives may differ. The [infinite coexistence theorem](../chua-torus-coexistence/README.md) concerns a different question.

Write $N$ for the number of upward returns to $x=0$ in a least period. Let $A_N$ count global layers with a representative on the classical line having this $N$, the word $(LLRR)^N$, $5N$ maxima of $x$ and $8N$ switches. For some fixed integer $C\ge2$,

$$
\boxed{A_N\ge B_C(N):=\#\{d\mid N:\ 2\le d,\ Cd^2\le N\}.}
$$

The result is asymptotic. The proof gives existence of $C$ without a numerical value. The [finite graph theorem](../chua-global/CLASSIFICATION.md#2-a-discrete-invariant-that-makes-the-problem-finite) ensures finiteness at each $J$. In particular unbounded multiplicity requires unbounded word length.

Two invariants let us count globally. The [outward count and word](../chua-infinite-components/WORD.md) persist along a layer. The knot type is locally constant because each primitive orbit continues as a regular embedded circle in the $C^1$ topology, including at a [grazing contact](../chua-contact/README.md). Nearby such loops are isotopic in a thin tube. The resulting invariants on connected components still distinguish different $J$ and different knot types up to reflection after the inversion quotient.

## From a tangency to a uniform family of cycles

Let $P$ denote the physical upward first return. A block comprises a fixed excursion lasting $\ell$ returns followed by $j$ local turns near the saddle. Thus $n=j+\ell$, where $\ell$ is the constant called $L$ in the [localization proof](../chua-torus-coexistence/LOCALIZATION.md). We will realize a strict sink of least period $d$ blocks for **every** $d\ge2$ and $n\ge Cd$. A persistence result with an unspecified threshold for each fixed $d$ would not suffice for the logarithmic factor in the theorem.

### Rate of convergence of the block map

Use the affine coordinates and parameter $a$ of [the rescaling calculation](../chua-torus-coexistence/LOCALIZATION.md). Write $B_{j,a}$ for the scaled $P^{j+\ell}$ on the specified branch and

$$
F_a(X,Y)=(X^2+a+Y,0).
$$

On $[-4,4]^2$ and uniformly for $-5/2\le a\le-1/2$, there are constants $H_0>0$ and $0<\theta<1$ giving, for all sufficiently large $j$,

$$
\|B_{j,a}-F_a\|_{C^1}\le H_0\theta^j .
$$

Here the norm bounds both the function and its state derivative, using the sup norm on vectors and the induced matrix norm. We record the rate explicitly because $d$ will also grow.

In [Sections 2–4 of the localization proof](../chua-torus-coexistence/LOCALIZATION.md#2-a-long-local-passage) let $\lambda,\nu$ be the unstable and stable multipliers, $q(\mu)=\lambda(\mu)^{-j}$ and $r(\mu)=\nu(\mu)^j$. Their values at the center $\bar\mu$ are $q,r$. The local passage functions satisfy $U_j(u,v,\mu)=u+O(|q(\mu)|)$ and $V_j(u,v,\mu)=v+O(|q(\mu)|)$ on fixed complex neighborhoods by the geometric sums in the contraction proof. The center displacement from contact is $O(|\lambda(0)|^{-j})$ and $q/\lambda(0)^{-j}\to1$.

Write $G,H$ for the transition, $A=G_{xx}/2$, $B=G_y$, $D=G_\mu$ at contact. All three constants are nonzero. The residual is
$$
R_j(x,y,\mu,u)=G(x,y,\mu)-q(\mu)U_j(u,H(x,y,\mu),\mu).
$$
Set $x=\bar x+qX/A$, $u=\bar x+qX'/A$, $y=\bar y+q^2Y/(AB)$ and $\mu=\bar\mu+q^2a/(AD)$. In $A R_j/q^2$ the constant and the term linear in $X$ vanish by centering with $u$ held fixed during differentiation. The remaining terms give
$$
A R_j/q^2=X^2+Y+a-X'+O((1+j)^k |q|)
$$
for a fixed $k$ on bounded complex boxes. Indeed on a complex parameter disk of radius $c_0/j$ about $\bar\mu$ for fixed small $c_0$, the ratios $q(\mu)/q,r(\mu)/r$ stay bounded. Cauchy estimates there cost at most a factor $O(j)$ per parameter derivative. The coefficients $R_{j,xx}/2,R_{j,y},R_{j,\mu},R_{j,u}/q$ at the center differ from $A,B,D,-1$ by $O((1+j)^k|q|)$. Second derivatives involving $u$ have this same small bound. The other quadratic terms with $y$ or $\mu$ and all higher terms carry at least one extra power of $q$ after scaling, with uniformly bounded third derivatives on smaller fixed unscaled neighborhoods. Solving for $X'$ by the contraction in the localization proof preserves this error.

For the other coordinate, subtract the equation for the center. The variation in $V_j$ is $O(|q|)$ and $r(\mu)/r=1+O(j|q|^2)$, so $Y'=O(|r/q|)$. Both $|\lambda|^{-1}$ and $|\lambda\nu|$ are uniformly below one. Increasing the geometric base slightly absorbs the polynomial in $j$. Cauchy estimates on slightly smaller scaled boxes give the asserted derivative estimate.

### An explicit choice for every block period

Put $f_c(x)=x^2-c$, $h_c(x)=\sqrt{c+x}$. Choose $c\in[1,2]$ satisfying

$$
c^2-c=h_c^{\,d-2}(0).
$$

The superscript denotes iteration. At $c=1$ the left side is at most the right side. At $c=2$ every finite inverse iterate is strictly below two. Thus a solution exists. Starting at $0$, the scalar orbit visits $-c$ and then the successive positive preimages of $0$ until it returns to $0$. For $d=2$ it goes directly back to $0$. Its least period is $d$.

Start the planar orbit of $F_{-c}$ at $z=(-c,0)$. Its last point before return is $(0,0)$. The product of the final two derivatives vanishes because
$$
\begin{pmatrix}0&1\\0&0\end{pmatrix}
\begin{pmatrix}2x&1\\0&0\end{pmatrix}=0 .
$$
Consequently $DF_{-c}^d(z)=0$.

### A contraction with a uniform safety margin

Put $R=400$, $\rho=R^{-2d}$. For $j\ge C_0d$ with $C_0$ large enough, $H_0\theta^j\le R^{-4d}/2$ for all $d\ge2$. Allow $|a+c|\le R^{-4d}/2$. Write $\epsilon=R^{-4d}$. Then $B_{j,a}$ and $F_{-c}$ are within $\epsilon$ in $C^1$.

On the square both derivative norms and the Lipschitz constant of $DF_{-c}$ are bounded by $M=10$. For a start in the closed ball of radius $\rho$ about $z$, at step $i$ the distance from the reference orbit is at most $M^i(\rho+\epsilon)$ by the geometric sum. Through step $d$ this is less than $1/100$. Since all reference points lie in $[-2,2]^2$, induction keeps the comparisons inside the square. For the start $z$ itself omit $\rho$ in the distance estimate.


For the derivative of the iterate, telescope the difference of products along these two trajectories. Each of the $d$ terms has norm at most $M^{d-1}(\epsilon+M^d(\rho+\epsilon))$. Since $d M^{d-1}(1+M^d)\le R^d$, we have

$$
\|B_{j,a}^d(z)-z\|\le R^d\epsilon,\qquad
\sup_{\|w-z\|\le\rho}\|D B_{j,a}^d(w)\|\le R^d(\rho+\epsilon).
$$

The displacement is at most $R^{-d}\rho$ and the derivative bound is below $2R^{-d}$. Hence the iterate contracts the ball strictly into itself. The intervening reference abscissae are nonnegative and the starting abscissa is at most $-1$, so no earlier return is possible. The fixed point varies continuously with $a$ by uniform contraction. The proof also applies to any reference critical cycle in $[-2,2]$ with $1\le c\le2$ and all intermediate abscissae at distance at least $1/20$ from $-c$.

Increase the integer $C$ so that $n\ge Cd$ guarantees $j=n-\ell\ge C_0d$ and meets all fixed thresholds in the local construction. This accounts for both parities of $n$ and for every $d\ge2$. The [confinement argument](../chua-torus-coexistence/LOCALIZATION.md#5-confinement-and-return-to-the-physical-flow) keeps the entire orbit in the specified branches. It visits the outgoing section neighborhood once per block. Its least physical return count is therefore $N=dn$ and the two transverse multipliers have modulus less than one.


## The physical knot and the voltage word

The [satellite construction](../chua-torus-coexistence/SATELLITES.md) works for every least period $d>1$ in the scaled map. There is a one-block saddle at that same setting. It forms the core of a solid torus containing the chosen cycle as a closed $d$-strand braid. Its [knot type](../chua-torus-order/README.md) is

$$
T\!\left(\lfloor n/2\rfloor,-(2\lceil n/2\rceil-1)\right).
$$

It is nontrivial for the chosen lower threshold on $n$. The blocks remain on the branches with [simple extrema and one outward crossing per exterior flight](../chua-torus-saddle/README.md#from-22-returns-to-any-number-of-local-turns). These strict conditions persist on a neighborhood of the compact homoclinic trajectory including its limiting saddle. They apply separately to every block. Each upward return contributes five maxima, eight switches and two outward marks on each side in the same cyclic order. This gives the counts in the theorem and $J=4N$.

## Uniqueness of the companion torus

**Lemma.** Let a knot $K$ in the three-sphere be a closed braid of absolute winding greater than one in a solid torus with nontrivial torus knot core. Among all such presentations the boundary torus is unique up to isotopy in the exterior of $K$. In particular the absolute winding number is determined even up to mirror image.

Use a small open tubular neighborhood of $K$ to define its exterior. A companion torus $T_i=\partial V_i$ as in the lemma is essential there. The [compression argument](../chua-torus-coexistence/SATELLITES.md#why-the-satellites-are-genuine) uses nontriviality of the core on the outside and nonzero winding on the inside. Parallelism to the boundary of the knot exterior would force winding one. Write $E_i$ for the exterior of $V_i$ in the three-sphere.

Apply [Schubert's theorem on companion tori](https://web.math.ucsb.edu/~bigelow/books/encyclopedia.pdf#page=163) as stated in *Encyclopedia of Knot Theory*, Chapter 18, Theorem 1, pp. 151–152. Up to isotopy in the knot complement the solid tori can be nested in either order, have exteriors with disjoint interiors, or meet along their boundaries in two circles that are meridians for both. In the disjoint case one may shrink the exteriors slightly using collars. We use the [classification of essential surfaces in torus knot exteriors](https://marc-culler.info/static/home/papers/TwoSlopes.pdf) recalled by Culler and Shalen, p. 335. Such an exterior is atoroidal, and its essential annulus has finite slope equal to the product of the two torus indices.


**Nested tori.** If $V_1\subset\operatorname{int}V_2$, then $T_2$ is incompressible in $E_1$. A compression there would also be a compression in the exterior of $K$. Atoroidality makes $T_2$ parallel to $T_1$. The argument in the other order exchanges the indices.

**Two common meridians.** The part of $T_2$ in $E_1$ is a single annulus. Its core is essential on $T_2$, hence the annulus is incompressible. If it were not boundary parallel it would be essential by [Hatcher, Lemma 1.11](https://pi.math.cornell.edu/~hatcher/3M/3Mfds.pdf#page=21), since $E_1$ is irreducible with torus boundary. But its boundary slope on $T_1$ is meridional. It must therefore be parallel to an annulus on $T_1$. Push it through the product region and just inside $V_1$ to remove both intersection circles. No other piece of $T_2$ lies in the product interior. This reduces to disjoint tori.

**Disjoint exteriors.** Suppose $E_2$ lies inside $V_1$ and misses $K$. In the portion $P_1$ of $V_1$ outside a small tube about $K$, the closed braid gives a fibration over the circle. A fiber is a meridional disk with $d_1$ holes, where $d_1$ is the absolute winding in $V_1$. The map $\chi:\pi_1(P_1)\to\mathbb Z$ of the fibration has free kernel, the fundamental group of the fiber. Its restriction to $\pi_1(T_2)$ cannot vanish. Otherwise a copy of $\mathbb Z^2$ would lie in a free group, since $T_2$ is incompressible in the knot exterior and hence also in $P_1$.

The preferred longitude on $T_2$ bounds a surface in $E_2\subset P_1$. It is primitive, so it generates the kernel of this nonzero restriction. Choose a smooth braid presentation and a fiber transverse to $T_2$. The oriented intersection in $T_2$ represents the Poincaré dual of the restriction of $\chi$, so at least one intersection circle is essential there. As a simple curve in the kernel it is a preferred longitude. Its linking number with $K$ vanishes because it bounds in $E_2$. Yet it must also be essential in the punctured disk by incompressibility of $T_2$. In the full disk it encloses at least one puncture and every puncture has the same sign. This gives nonzero linking, a contradiction.

Thus only isotopic companion tori are possible. An isotopy in the exterior extends across the small tube fixing $K$. It identifies the solid torus sides containing $K$ and preserves the absolute homology class of $K$ there. Reflecting the ambient space also preserves this absolute winding.


## Linking in the cyclic cover

The lemma gives more than a count of strands. It lets us distinguish some braids with the same winding without fixing their solid torus framing.

Orient $K$ and take the connected cyclic cover $\widehat V\to V$ corresponding to $d\mathbb Z\subset\pi_1(V)=\mathbb Z$, where $d$ is the absolute winding. The cover is another solid torus. Denote by $\tau$ the deck transformation from a generator of $\pi_1(V)$. The preimage of $K$ consists of $d$ circles, each mapping homeomorphically to $K$. With the lifted orientations they all represent the same generator of $H_1(\widehat V;\mathbb Z)$, since the covering multiplies winding by $d$. Number them $K_i=\tau^i K_0$ with $i$ taken modulo $d$.

Embed the oriented $\widehat V$ in the oriented three-sphere as an unknotted solid torus by an orientation-preserving embedding $e$. For $1\le k<d$ set

$$
\ell_k=\operatorname{lk}\big(e(K_0),e(K_k)\big).
$$

**Claim.** Changing the embedding or the first component changes the vector at most by adding the same integer to every entry. The index is the cyclic offset, with $\ell_{d-k}=\ell_k$. Reflecting the physical knot additionally allows simultaneous negation. In particular $(\ell_k-\ell_1)_{1\le k<d}$ up to an overall sign is an invariant of the knot up to reflection for these presentations.

To prove this, consider two orientation-preserving embeddings $e,f$ of the solid torus. For disjoint oriented cycles $U,W$ the difference

$$
\operatorname{lk}(e(U),e(W))-\operatorname{lk}(f(U),f(W))
$$

depends only on their homology classes in the solid torus. Indeed if $U'-U$ bounds a two-chain inside it, the change in each linking number is the algebraic intersection of that chain with $W$, identical for both embeddings. Apply the same argument to the other cycle, using disjoint representatives in general position for intermediate comparisons. Thus the difference is a bilinear form on $\mathbb Z\times\mathbb Z$ and is a common integer for every pair of distinct lifts.

Take $f=e\circ\tau$. Each simultaneous shift of a pair of components adds the same integer. After $d$ shifts the pair returns, so this integer is zero. This proves independence of the first component, and symmetry of linking gives $\ell_{d-k}=\ell_k$.

By uniqueness of the companion torus a homeomorphism of knots can be adjusted by isotopy to carry one solid torus to the other. It preserves the subgroup defining the cover and lifts. It acts by $+1$ or $-1$ on the fundamental group of the base solid torus, so it takes the distinguished deck transformation to the corresponding one or its inverse. Either choice gives the same offsets up to $k\mapsto d-k$. Reversing the orientation of $K$ reverses all lifts together and preserves pairwise linking. For a homeomorphism reversing the ambient orientation, compose the comparison embedding with a reflection of the three-sphere. This accounts for the simultaneous sign in the claim.


## How the logarithm arises

For a fixed $N$, each factorization $N=dn$ with $d\ge2$ and $n\ge Cd$ now contributes a different knot, even up to mirror image, by the winding lemma. Different $N$ are separated by $J$. This proves $A_N\ge B_C(N)$. To realize multiplicity at least $m$, take $N$ divisible by every integer from $2$ through $m+1$ and at least $C(m+1)^2$.

Put $X=\lfloor Q/4\rfloor$ and $D_0=\lfloor\sqrt{X/C}\rfloor$. For a given $d$ the admissible block lengths run through **all** integers from $Cd$ through $\lfloor X/d\rfloor$. Hence

$$
\begin{aligned}
L(Q)&\ge\sum_{N\le X} B_C(N)\\
&=\sum_{d=2}^{D_0}\left(\lfloor X/d\rfloor-Cd+1\right)\\
&=X\log D_0+O_C(X)\\
&=\tfrac18 Q\log Q+O_C(Q).
\end{aligned}
$$

The harmonic sum gives the logarithm. The subtracted terms cost $O_C(D_0^2)$ and the floors cost $O(D_0)$. This proves

$$
\liminf_{Q\to\infty}\frac{L(Q)}{Q\log Q}\ge\frac18 .
$$

Since $\beta-\beta_*=O(|\lambda(0)|^{-j})$ uniformly in the chosen scaled parameters, all the witnesses eventually lie in any prescribed neighborhood of the tangency. Increasing $C$ for that neighborhood leaves the leading coefficient unchanged. Counting layers having a representative with at most $k$ voltage maxima instead gives the lower bound $\tfrac1{10} k\log k-O(k)$ by taking $X=\lfloor k/5\rfloor$.

## How many divisors contribute?

Let $\tau(N)$ be the number of positive divisors. Along **every** sequence with $\tau(N)\to\infty$ the selected factorizations alone give

$$
B_C(N)=(\tfrac12+o(1))\tau(N).
$$

To see this, pair a divisor $d$ with $N/d$. Apart from the excluded divisor $1$, exactly half of the divisors outside the open interval $(\sqrt{N/C},\sqrt{CN})$ count for all large $N$. The ratio of endpoints is the fixed number $C$. We show that the fraction in this interval tends to zero.

Choose a divisor uniformly at random, so its exponents at the prime powers $p^e$ exactly dividing $N$ are independent and uniform on $\{0,\ldots,e\}$. Put $h=1+\lfloor\log_2 C\rfloor$. Conditioning on all exponents but one bounds the probability by $h/(e+1)$, since each step at least doubles the divisor. This suffices if the largest exponent tends to infinity.

For many distinct primes, split each exponent range into consecutive pairs and at most one singleton. Condition on the choice of pairs or singletons. Among $s$ distinct primes the number $r$ of chosen pairs tends to infinity in probability as $s$ grows. Indeed the pair indicators are independent with expectations at least $2/3$, and their sum has variance at most $s/4$. Given these choices the $r$ binary decisions are fair and independent. Regard them as a uniformly random subset of $r$ elements. Each increasing chain from the empty set to the full set, adding one element at a time, hits the interval at most $h$ times, again by doubling. A chain given by a random permutation contains each particular subset of size $i$ with probability $1/\binom{r}{i}$. Taking expectations bounds the conditional fraction by

$$
\min\!\left(1,\frac{h\binom{r}{\lfloor r/2\rfloor}}{2^r}\right),
$$

which tends to zero. The two estimates suffice since bounded prime count and bounded exponents would bound $\tau(N)$.


Two consequences put the size of the lower bound in perspective.

- **Typical indices.** For every $\delta>0$, the fraction of $N\le X$ with $A_N\ge(\log N)^{\log 2-\delta}$ tends to one as $X\to\infty$. Indeed the number of distinct prime factors has normal order $\log\log N$ by [Hardy and Ramanujan's theorem, Vaughan, Theorem 9.27](https://personal.science.psu.edu/rcv4/FACPRIM.pdf#page=160). An integer with $s$ distinct prime factors has at least $2^s$ divisors.
- **Highly composite indices.** By [Wigert's theorem, as stated by Buttkewitz et al., p. 1](https://ford126.web.illinois.edu/wwwpapers/ddn.pdf), the maximum of $\log\tau(N)$ over $N\le X$ is asymptotic to $(\log 2)\log X/\log\log X$. Thus
$$
\log\left(\max_{N\le X}B_C(N)\right)
\sim(\log 2)\frac{\log X}{\log\log X}.
$$
The upper estimate uses $B_C(N)\le\tau(N)$ and the lower one uses the half-divisor result at a maximizer of $\tau$. The same logarithmic asymptotic holds for $B_C(N)$ along successive strict record holders of $\tau(N)$, with $X=N$.

These are lower bounds on the full multiplicity $A_N$. Only the count $B_C(N)$ selects exactly one representative per eligible factorization. It can miss every example at a prime index, where even the [one-block construction](../chua-torus/README.md) already supplies a pair for $N\ge4$.

## How much precision is enough?

The proof supplies a width guarantee for each chosen sink. In the coordinates above $\mu=\beta-\beta_*$ and $\mu=\bar\mu+q^2a/(AD)$. The interval $|a+c|\le R^{-4d}/2$ stays in the strict branch. Thus the containing stability window in $\beta$ has width

$$
W_{n,d}\ge\frac{|q|^2}{|AD|}R^{-4d}
\ge c_1|\lambda(0)|^{-2n}R^{-4d}
\ge c_1 e^{-b n},
\qquad b=2\log|\lambda(0)|+\frac4C\log R ,
$$

where $c_1>0$ is fixed. Here $j=n-\ell$, $q/\lambda(0)^{-j}\to1$ and $d\le n/C$. This is an existence estimate for a subinterval. It need not locate either true stability boundary.

Consequently, for some $c_2>0$ and all sufficiently small $w>0$, **at least $c_2\log^2(1/w)$ distinct global layers have a classical window wider than $w$**. Indeed take $n\le\lfloor\log(c_1/(2w))/b\rfloor$ and all $2\le d\le\lfloor n/C\rfloor$. The number of pairs grows quadratically with that upper bound on $n$. Every pair gives a different global layer by the previous argument.

In particular, for all sufficiently large $s$, a grid of $\beta$ values with $s$ decimal places reaches at least a constant times $s^2$ layers. Set $w=10^{-s}$ and use the fact that any open interval longer than the mesh contains a grid point. A layer counts if at least one grid point works for it. Different layers may share a grid point. No lower bound on basin size, numerical integration accuracy or tolerance to changes in the other controls follows from this argument.


## Check the calculation

These [Python checks](../../research/chua_growth/growth.py) use only integer arithmetic and the standard library. Run from the repository root.

~~~sh
python research/chua_growth/growth.py --period 5 --bits 16
python research/chua_growth/growth.py --returns 120 --threshold 2
python research/chua_growth/growth.py --crossings 480 --threshold 2
python -m unittest discover -s research/chua_growth
~~~

The first command brackets the scalar model parameter $c$ of the period-five critical cycle between $130116/65536$ and $130117/65536$. This parameter belongs to $x\mapsto x^2-c$. To recover a physical $\beta$ one would also need the center and scaling of the chosen block.

The bracket uses interval bisection. At an interior dyadic test value of $c$, outward integer square roots with increasing precision decide the sign of $c^2-c-h_c^{\,d-2}(0)$. An exact zero there would make $c$ a nonintegral rational root of the monic integer polynomial $f_c^d(0)$, which is impossible for $d\ge2$. The positive square root arguments give convergence of these bounds for each fixed $d$.

The two count examples use **hypothetical** $C=2$ solely to exercise the formulas. They give the divisors $2,3,4,5,6$ at $N=120$ and a total of 143 factorizations for $4N\le480$. The [tests](../../research/chua_growth/test_growth.py) compare the summation with direct enumeration and the inverse branches with exact rational forward iterates. These examples supply no numerical threshold for the physical circuit. The growth proof is an analytic deduction from the linked tangency, geometry and satellite results, which include interval computations.
