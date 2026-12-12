# Can we compute one parameter with infinitely many attracting knots?

**Yes, in the sense of computable analysis.** Fix $\alpha=9,\ m_0=-8/7,\ m_1=-5/7,\ \gamma=0$. There is a single algorithm which, given a binary sequence as an oracle, produces nested rational intervals for $\beta$ of arbitrarily small prescribed diameter. For every path, at the limiting **one** circuit setting there are infinitely many strict attracting cycles. Their knot types are distinct even up to mirror and smooth concordance. Every two of the selected cycles have nonzero linking number. Each stage also certifies the next cycle's least number of upward returns.

One can use the all-zero sequence. All paths in the construction below start with the following 100 places after the decimal point.

```text
14.3079155717064312484765349537415015574119387217860360241682430940291610107209213498919493416824438321…
```

The prefix comes from placing the entire construction inside a decimal interval containing the [second homoclinic contact](../chua-torus-width/README.md#3-certifying-the-reference-decimals). It does not resolve a single subsequent bifurcation. No finite precision setting is guaranteed to realize the infinite collection. There is no claim of infinite coexistence at the contact itself, at the printed truncation or at a rounded floating-point input.

[How to check the prefix and the finite tests](#replay) · [Why the search terminates](#why-a-certificate-exists-at-each-stage) · [What the knots must satisfy](#a-finite-test-that-separates-all-future-knots)

## The algorithm

Write $H$ for the [normalized half return](../chua-torus-geometry/README.md) to $x=0$ and $P=H^2$ for the physical upward first return. Use rational boxes with strict inequalities throughout. A **contact** below means a quadratic homoclinic tangency of a dissipative periodic saddle with nonzero splitting speed in $\beta$. A certificate locates such a parameter in the interior of a specified interval. It does **not** require a tangency at every parameter of that interval.

1. Inside the printed decimal interval search for a closed rational interval $J$ with nonempty interior, a block map $B=P^n$ satisfying the geometric conditions below, and a certified contact of $B$ confined to those branches. Keep $n$ and all the branch conditions fixed thereafter.
2. At depth $k\ge1$ search inside the current interval's interior for **two disjoint closed intervals**. Each must contain a certified contact in its interior and carry throughout it a certified sink of $B$ of least period $d>2d_{\rm previous}$. Use $d_{\rm previous}=0$ at the root. Both the sink and contact must satisfy the branch conditions. The two values of $d$ can differ.
3. Require each child to lie strictly in one decimal cell of length $10^{-100-k}$ and, for some integers $p,q$ with $q\ge k+2$, in $(p/q,\ p/q+q^{-(k+2)})$. Take the left or right interval according to bit $k$ and repeat. For a finite accuracy request, stop when the current cell suffices.

The [reference algorithm](../../research/chua_computable/search.py) enumerates fixed-length tuples of natural numbers by sum, then lexicographically. Encode a rational by a signed numerator and positive denominator, a matrix in row-major order. Include dyadic precision and the graph iteration budget in the tuple. Run **bounded** inclusion tests on the candidates. Alternatively dovetail individual searches. These choices can change the limiting real. Each fixed deterministic implementation yields a single computable real for the all-zero path, without an unspecified initial interval or advice on when asymptotic estimates start to hold.

Hyperbolicity and all strict geometric bounds on each chosen closed interval persist at its limit point. The rational approximation condition makes every limit a Liouville number. Indeed a rational of denominator $b$ distinct from $p/q$ is at least $1/(bq)$ away. The strict lower endpoint rules out equality. Thus the limits are irrational and have approximations of unbounded exponent, hence are transcendental by Liouville's inequality. The additional condition costs nothing because at each finite stage the union of those open intervals is dense. The rational approximations imply that this particular Cantor set has Hausdorff dimension zero. Indeed, for fixed $s>0$ take $r>2/s$. A bounded interval contains $O(q)$ relevant numerators per denominator. The sum $\sum_{q\ge Q}O(q)q^{-rs}$ tends to zero and the corresponding intervals cover all limits. The [positive dimension theorem](../chua-torus-coexistence/LOCALIZATION.md) concerns a larger parameter set.

The map from paths is injective by strict separation and continuous by the diameter bound. It has a computable inverse on its image. Given a real on the image, compute the two child intervals and approximate the real until the gap decides the next bit. Consequently the image represents every Turing degree. In particular there are infinitely many distinct computable settings.

## Why a certificate exists at each stage

An existence or dimension theorem for infinitely many sinks by itself would be insufficient. Even a dense countable intersection of open sets can omit every computable real. The search uses the following **repeatable** local implication.

> Given a confined contact and any open parameter neighborhood of it, there is an open subinterval with a dense set of confined contacts. On some smaller open interval a new confined sink of arbitrarily large least period persists, and confined contacts are still dense there.

Here confinement means strict open conditions along **all** marked iterates of the homoclinic orbit and its limiting saddle orbit. Their union is compact. In particular, intermediate iterates in a return cannot be dropped.

### From one contact to dense contacts

Take a local return $f=B^m$ fixing the marked saddle point and an excursion $g=B^\ell$ taking a point of its local unstable branch to its local stable branch. Both are analytic diffeomorphisms on the required neighborhoods. The local argument in [Sections 1–5 of the rescaling proof](../chua-torus-coexistence/LOCALIZATION.md#1-local-coordinates) applies verbatim to $f^j g$. It uses the two analytic maps, the strict dissipative saddle inequalities and the two nonvanishing contact derivatives. It does not use a prescribed value of the excursion length. Extend the two ends of the excursion along the saddle tails first, if needed. All intermediate $B$ iterates lie in the prescribed open sets by compactness, finite-time continuity and the local passage bounds.

For sufficiently large $j$ the cutoff gives a small Hénon-like family in the sense of Berger and De Simoi, [On the Hausdorff Dimension of Newhouse Phenomena](https://doi.org/10.1007/s00023-015-0404-2), Definition 1.1 and Theorem 2.3. We use the interval of wild basic sets and the periodic approximation argument on [manuscript p. 8](https://arxiv.org/pdf/1404.2308#page=8). In that interval, parameters of nondegenerately unfolding quadratic homoclinic tangencies of periodic saddles are dense. In brief, periodic points approximate the marked point in the basic set. The finite extensions of the local stable and unstable plaques and their parameter derivatives vary continuously. The equations for zero separation and zero first spatial derivative have invertible Jacobian by normal speed and curvature. Thus a nearby periodic plaque pair gives a tangency after a small change of parameter. The small Jacobian gives dissipation. This uses the result for small Hénon-like families directly.

For the cutoff argument it is important to include nonperiodic connecting orbits. For **any bounded full orbit** of the cutoff map put $M=\sup |X|$. In the notation of the rescaling proof, $|Y|\le |b_j|(M+1)$ and $M^2\le M+4+|b_j|(M+1)$ by taking a supremum in the first component. For $|b_j|<1/2$ this gives $M<4$ and $|Y|<5$. Hence every such orbit uses only the unchanged part of the map, including the periodic saddle and the entire homoclinic orbit. Local plaques and their finite extensions near the tangency agree there as well. The affine parameter change has nonzero derivative. A contact for the iterate is therefore a contact for $B$, allowing a nonminimal $m$ in the certificate. No effective threshold on $j$ is needed.

### Putting a sink and another contact in the same interval

Inside the dense-contact interval pick one such contact. Apply the same rescaling again at that contact. At scaled parameter zero the limiting map $(X^2+Y,0)$ has a regular attracting fixed point, which persists for every sufficiently long passage. Its representative converges in unscaled coordinates to the nonperiodic departure point on the homoclinic orbit. If the least $B$ periods remained bounded along a subsequence, some fixed positive iterate would fix that departure point by continuity, a contradiction. This argument avoids assuming that an arbitrarily chosen return is primitive.

Take a sink of sufficiently large period inside the dense-contact interval. It persists on an open subinterval by hyperbolicity, strict separation of its finitely many points and openness of confinement. Contacts remain dense there. Choose two disjoint open portions satisfying the finite decimal and approximation requirements, a contact in each, then small closed rational neighborhoods inside those portions. The recursion needs only a contact in each child. The reference search keeps the accepted interval with least upper endpoint and the one with greatest lower endpoint until the two are disjoint.

### Starting on the Chua line

Apply the first rescaling to $P$ at the [certified contact](../chua-torus-saddle/README.md), inside the printed decimal interval. Use a fixed excursion of $e$ steps, including the extra tails, followed by $j$ local steps, so $n=e+j$. Choose a small rational departure box $D$ about the outgoing point. All intermediate upward iterates miss its closure by the [first-return argument](../chua-torus-coexistence/LOCALIZATION.md#5-confinement-and-return-to-the-physical-flow). All normalized half hits lie strictly in the common disk by the [block estimates](../chua-torus-coexistence/SATELLITES.md#identifying-the-companion). These estimates are local to each block between two departures and apply to the bounded full orbits above. Take the local passage inside an arbitrarily small box $E$ at the original saddle. The finite tests below hold for all sufficiently large $j$. Thus the first rescaled family supplies the initial confined contact **for the block map itself**. Every later rescaling is performed inside these same restrictions on individual $B$ steps.

## A finite test that separates all future knots

A permitted $B$ step starts in the interior of $D$. Require that $P^i$ miss closed $D$ for $0<i<n$, that the starts of the last $n-e$ upward laps lie in the interior of the convex box $E$, and that all $2n$ half-lap starts lie strictly in the [common signed disk](../chua-torus-geometry/README.md#read-the-braid-on-a-single-plane). The next step checks its own start. We require $1\le e<n$. A least $B$ period $d$ now gives exactly $N=nd$ upward returns, because every return to the initial point must occur at a block boundary.

Write $a(y,z)=-.664y-.2z$. Choose a rational invertible $V$ and $0<\eta<1$. On $E$ throughout the root interval require the following strict inequalities. Use $w=(1,r)$ and $(r,1)$, $|r|\le\eta$, and $M=V^{-1}DP\,V$, indexed from one.

$$
a(Vw)a(DH\,Vw)>0,\qquad a(Vw)a(DP\,Vw)<0,
$$

$$
\inf |M_{11}|-\sup |M_{12}|/\eta >
2\left(\sup |M_{22}|+\sup |M_{21}|/\eta\right).
$$

The first diagonal entry must have constant sign. Such boxes and rational bases exist by the [strict signs on both saddle eigenlines](../chua-torus-coexistence/README.md#a-shorter-braid-calculation-on-the-classical-parameter-line) and $|\lambda|>2|\nu|$. First choose a sufficiently small $\eta$ in the exact eigenbasis, then approximate the basis and shrink the box. Take an integer $t$ with $2^t>\eta^{-2}$ and require

$$
\delta=\frac{4+4e(1+t)}{n}<\frac1{16}.
$$

The box $E$ and $t$ can be fixed before choosing the extra tails and finally $j$.

Consider the difference of two local hits in this basis. If the absolute first-to-second coordinate ratio is between $\eta$ and $1/\eta$, it more than doubles on the next lap, by the last matrix inequality applied to the averaged derivative along the segment. The upper cone is forward invariant by the same inequality. Zero second coordinate counts as infinite ratio. Outside this middle range the two signs give one negative crossing per pair by the two permutation braids, also after a sufficiently small generic shear. Along a maximal run of simultaneous local laps at most $t$ pairs fail this crossing rule.

For one cycle at most $eN^2/n$ unordered pairs contain an exceptional lap. Each run of local pairs follows such a pair since $e>0$. Thus at most $(1+t)eN^2/n$ pairs can violate the rule. For two cycles at most $2(1+t)eN_1N_2/n$ mixed pairs can violate it. Each violating pair gives at most two crossings and changes signed writhe relative to $-1$ by at most three. Mixed writhe equals twice linking. For one knot $K$ with diagram writhe $w$ the closed braid has $N$ smoothing circles. Apply the [knot inequalities](../chua-torus-coexistence/README.md#from-turns-to-knot-invariants) $|s-w|\le N-1$ and $|s|\le2g_4\le2g\le c\le$ diagram crossing count. With $N\ge n$ this gives

$$
\left|\frac{s(K)}{N^2}+\frac12\right|<\delta,\qquad
\left|\frac{2g(K)}{N^2}-\frac12\right|<\delta,\qquad
\left|\frac{\operatorname{lk}(K_1,K_2)}{N_1N_2}+\frac12\right|<\delta.
$$

The same positive estimate as for $2g$ holds for $2g_4$ and $c$. The factor of two in the period search now separates even $|s|$ strictly between stages. In particular these cycles cannot belong to a single connected continuation of regular embedded cycles. A smaller prescribed positive tolerance can replace $1/16$.

## How to recognize a contact by finite inequalities

The following details make the search effective. A formal test for exact equality of manifolds would not suffice.

**Local graphs.** Choose positive integers $m,\ell$, a rational affine chart centered near a saddle of $f=B^m$, and a square $Q=[-R,R]^2$ in chart coordinates $(u,v)$. Write $f=(F,G)$ and $g=B^\ell$ in these coordinates. For the local map certify confinement of each of the $m$ steps starting from the whole square and $0<|\det Df|<1$ throughout. For a rational $h$ close to the reciprocal unstable multiplier verify, uniformly on the square and parameter interval,

$$
q=\max\left(\sup|1-hF_u|+|h|+\sup|hF_v|,
             \sup|G_u|+\sup|G_v|\right)<1,\quad
\max(|h F(0,0)|,|G(0,0)|)<(1-q)R.
$$

Use the simultaneous fixed point iteration

$$
u_i^+=u_i+h(u_{i+1}-F(u_i,v_i)),\qquad v_{i+1}^+=G(u_i,v_i).
$$

On the entire integer line this contracts the closed sup ball into itself. Its unique fixed sequence is constant by shift invariance. The derivative at the fixed point has no unit-circle eigenvalue, since a bounded full solution of the linear recurrence would contradict contraction. More directly $|F_u|>1+|F_v|$ and $|G_v|+|G_u|<1$ separate the two Gershgorin disks. Hence the point is a saddle.

On $i\ge0$ fix $v_0=v$ and obtain the stable graph $u_0=S(v,\beta)$. On $i<0$ impose the updates at those indices and fix $u_0=u$ to obtain $v_0=U(u,\beta)$. Both tails converge to the saddle since any limit of shifts, by diagonal extraction, is a bounded full solution. The tests hold on sufficiently small charts close to the eigenbasis of every strict dissipative saddle. The center can approximate the saddle to arbitrarily small error relative to $R$.

**Finite derivative bounds.** Differentiate the contraction in its endpoint and parameter, including the prescribed boundary value. This is justified by the implicit function theorem on bounded sequences, with inverse norm at most $1/(1-q)$. If $T$ is the update, use upper bounds

$$
C_1=\max(1,\|\partial_\beta T\|_\infty/(1-q)),\quad
C_2=\max(1,9\max(1,|h|)\|D^2f\|_{\max}C_1^2/(1-q)).
$$

The second derivative includes $\beta$ as the third input. The factor nine covers the nine Hessian terms. Start with unknown states in $Q$ and unknown derivatives within $\pm C_i$. Use the exact boundary values and their derivatives. Enclose the next state by the centered mean-value form of $T$, grouping $1-hF_u$ before taking absolute values. Propagate derivative bounds by the chain rule, intersecting with previous bounds. After $b$ sweeps the endpoint depends only on the first $b$ neighbors, so this is finite. At fixed inputs and exact arithmetic, state radii tend to zero by contraction. First derivative radii satisfy the same contraction bound plus an error tending to zero from the state enclosures. Second derivatives then follow in the same manner. For any requested strict tolerance a finite number of sweeps suffices, followed by sufficiently small input boxes and rounding errors.

**Excursion and contact.** For $(A,C)=g(x,U(x,\beta),\beta)$ check confinement of the intermediate steps, $|x|,|C|<R$ and set

$$
L(x,\beta)=A-S(C,\beta).
$$

Use an interval rectangle centered at $(x_0,b_0)$ with radii $r,\rho>0$ strictly inside the chart and parameter interval. Check that $L_{xx}$ and $L_\beta$ each have strict constant sign on it. Put $D_0=\sup_\beta|L_x(x_0,\beta)|$ there. Require

$$
D_0<r\inf|L_{xx}|,\qquad
|L(x_0,b_0)|+r(D_0+r\sup|L_{xx}|)<\rho\inf|L_\beta|.
$$

The first test gives exactly one interior critical point in $x$ for every $\beta$. The second gives opposite signs at the two parameter ends for the critical value. Thus a quadratic contact exists and unfolds with nonzero speed. It is off the periodic orbit since stable and unstable slopes at a saddle are transverse. Conversely at a true nondegenerate contact choose $r$ small, $\rho$ of order $r^{3/2}$ and center errors $o(\rho)$. Then $D_0=O(\rho)$, and both tests are strict. For direct evaluation of $D_0$, the finite maps on sufficiently small boxes have interval widths bounded by a constant times input width plus arithmetic error. The centered graph updates give state errors bounded by $q$ times the previous error plus $O(\rho)$ and arithmetic error, then the same estimate with an additional state error term for the first derivatives. This suffices for $D_0=O(\rho)$ after sufficiently many sweeps and enough precision.

**Sinks.** For $B^d(z)-z=0$ certify a strict interval Newton or Krawczyk inclusion uniformly over the child interval. Enclose all $d$ points in disjoint boxes and check confinement. For the return derivative of trace $T$ and determinant $\Delta$ use $1-\Delta>0$ and $1+\Delta\pm T>0$. The fixed point equation at a strict sink is regular, so boxes and parameter intervals satisfying these strict tests always exist after shrinking.

**Arithmetic.** Each finite iterate and its derivatives through order two are computably enclosable on the open branches. For each of the five affine flights per half return, use rational Taylor intervals for the exponential, with remainder at order $k$ at most $2\|At\|^{k+1}/(k+1)!$ once $k+2>2\|At\|$. The same estimate applies to the [augmented matrices for derivatives](../../research/chua_flights/chua_interval_map.py). Enumerate rational time brackets with opposite endpoint signs and speed bounded away from zero. Certify the open flight by time subdivisions, using velocity collars at both ends. Refine the time bracket and differentiate the event equation implicitly. At any transverse itinerary these computations reach arbitrary accuracy on sufficiently small boxes. For a fixed larger compact test box, subdivide it as well. This gives an unbounded-precision algorithm without relying on a double-precision trajectory guess, a fixed smallness threshold in the Newhouse theorem or an oracle for detecting exact zeros.


## Replay

From the repository root with Python 3.10 or later, using only the standard library, run

```bash
python research/chua_computable/search.py
python -m unittest research.chua_computable.test_search -v
```

The first command checks the common prefix by rational arithmetic **assuming the published error bound** on the [reference decimal](../../research/chua_torus_width/bounds.py). The [separate width replay](../chua-torus-width/README.md#reproduce) establishes that bound. The tests also check a five-flight Chua return and its derivatives against decimal enclosures, local cone signs near the saddle on the prefix interval, nonlinear graph jets against exact solutions, positive and negative examples of contact and sink tests on elementary maps, and selection of disjoint intervals.

[The search](../../research/chua_computable/search.py) includes the root, both child searches and the bit rule. Passing `--path 0` requests a full root and the first left child. **This exhaustive enumeration is computationally prohibitive.** No root certificate, first child, later decimal or long periodic orbit has been computed by this enumeration. The termination argument is mathematical, in an unbounded-resource model. Neither the tests nor the prefix replace that argument.

### Details of the reference implementation

- [Flow arithmetic](../../research/chua_computable/flow.py) uses integers with a common dyadic scale and outward rounding. A jet stores $(v,v_x,v_b,v_{xx})$. The sum of the absolute entries with weight $1/2$ on the last entry is submultiplicative by the product rule. In the Taylor series for a flight the first derivative in time includes affine forcing. Subsequent terms multiply by the homogeneous matrix and divide by the next index. Once the norm ratio is below $1/2$, four times the first omitted jet norm bounds every component of the whole remainder. Two factors of two cover the geometric sum and the second derivative. At increasing precision the rounding and truncation errors for fixed bounded inputs go to zero.
- The [disk certificate](../chua-torus-geometry/README.md) provides the five-flight itinerary. The code checks disk membership and locates the first positive hit of each target. A launch collar handles departure from the same plane. It subdivides time on a dyadic mesh, evaluating each cell first at the midpoint and then over the small time difference. At a simple hit the resulting scalar enclosure on a cell of width $h$ has midpoint slope contribution $|x'|h/2$ and excess $O(h^2)$ at exact input. Hence the first ambiguous cell, enlarged by one cell at each end, eventually brackets the crossing strictly. Away from the crossing and the launch collar compactness excludes false hits as the mesh shrinks. The speed ratio test makes interval Newton contract the time width up to input and arithmetic errors. The search budgets for mesh refinement, time horizon and Newton steps all increase with precision.
- [Certificate checks](../../research/chua_computable/certificates.py) use two derivative directions at once for spatial Jacobians. For graph jets the second direction is the parameter, and only the spatial second derivative is needed. The bound for its inhomogeneous term evaluates the Hessian on all pairs of equal directions with both entries in $[-1,1]$. This permits the sharper directional bound in place of nine times the largest Hessian entry. With a composed endpoint $C$ the initial derivative bounds also include those of $C$. All finite boxes used in the search can be taken arbitrarily small. The only cone input spanning a fixed range is the linear direction variable. The two linear forms have strict signs on its whole range for sufficiently small $\eta$.

These are interval algorithms plus analytic arguments. The repository has no proof-assistant verification of this construction.
