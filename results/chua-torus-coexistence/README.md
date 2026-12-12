# Infinitely many attracting knot types at one Chua setting

**One fixed circuit can have infinitely many attracting periodic orbits whose knots are pairwise different, even after identifying mirror images.** They can be chosen so every two have nonzero linking number. Their smooth concordance classes can also be chosen pairwise distinct. These are simultaneous attractors of one vector field. Which one is reached depends on initial conditions. The collection can consist entirely of [satellites of a single explicit torus knot](SATELLITES.md), with unbounded winding numbers. The companion itself is a saddle orbit at the same parameters.

Use the three-segment model with $\gamma=0$, $\alpha=9$, $m_0=-8/7$, $m_1=-5/7$. Let $\beta_*$ denote the [asymmetric saddle tangency](../chua-torus-saddle/README.md),

$$
14.30791557170638 < \beta_* < 14.30791557170649 .
$$

In **every** neighborhood of $\beta_*$ the set of $\beta$ with the above property has **Hausdorff dimension at least $1/2$**. In the [four-parameter atlas box](../chua-global/README.md), every neighborhood of this tangency contains such settings of dimension at least $7/2$. This gives no positive-volume assertion. The proof does not single out a decimal value exhibiting infinite coexistence, and makes no such assertion at $\beta_*$ itself.

[Contact certificate](../chua-torus-saddle/certificate.json) · [Knot and twist certificate](core.json) · [How to confine the sinks](LOCALIZATION.md) · [Satellite companions](SATELLITES.md) · [Diagram estimates](../chua-torus-twist/README.md) · [Verification code](../../research/chua_torus_coexistence/core.py)

[A nested construction](../chua-computable/README.md) also gives a computable parameter with infinitely many such knots. For exponential growth with retuning in any small interval around a set of dimension one, see [accumulation of windows](../chua-growth/LIMITS.md).

## What survives a change of controls?

For **every finite $m$**, arbitrarily close to $\beta_*$ there is an **open interval** of settings supporting at least $m$ attracting knots with pairwise distinct genera and nonzero mutual linking. In particular a finite decimal setting exists for any prescribed finite count. One can choose a separate open set of initial conditions for each knot. All these conclusions persist on some common relative neighborhood in the four controls.

Indeed choose $m$ of the simultaneous sinks below at one common setting. Each continues by hyperbolicity, and the intersection of their finitely many parameter neighborhoods is open. The disjoint regular trajectories vary continuously in $C^1$ after rescaling each period to one. In sufficiently small disjoint tubes they remain isotopic as a link. A small attracting section disk for a suitable iterate of each return persists by strict inclusion and contraction. Flowing these disks for a short time and shrinking gives open sets of initial conditions that work throughout a smaller common parameter neighborhood. The neighborhood can shrink as $m$ grows.

The distinct genera also separate [global layers](../chua-global/CLASSIFICATION.md). Indeed the knot of a primitive strict cycle is locally constant along its continuation, including through diode grazing by the [flow estimates](../chua-contact/README.md). Hence its genus is constant on a connected component and is unchanged by central inversion. In particular infinitely many distinct global layers pass through each setting supplied by the infinite coexistence theorem, even after pairing mirror partners.

## How complicated are the knots?

Let $N$ count upward crossings of $x=0$ in the least physical period of one of these orbits, and let $K$ denote its knot, oriented by time. There are exactly $5N$ voltage maxima and $8N$ diode switches. Write $c$ for minimum crossing number, $g$ for Seifert genus, $g_4$ for smooth slice genus, $u$ for unknotting number and $s$ for Rasmussen's invariant. For every prescribed tolerance $\varepsilon>0$ the coexistence set in the one-dimensional statement can be chosen so that the following bounds hold simultaneously for infinitely many orbits there.

| Quantity | Absolute difference less than $\varepsilon$ from |
|---|---:|
| $c(K)/N^2$ | $1/2$ |
| $g(K)/N^2$, $g_4(K)/N^2$, $u(K)/N^2$ | $1/4$ |
| $s(K)/N^2$ | $-1/2$ |
| $\operatorname{lk}(K_i,K_j)/(N_i N_j)$ for distinct chosen cycles | $-1/2$ |

Signs use the member on the saddle side specified by the [upward section coordinates](../chua-torus-saddle/README.md). Inverting all three state coordinates gives a separate, mirrored collection with the opposite signs for $s$ and linking. There is no claim about linking between opposite collections. The tolerance fixes how closely the cycles follow the saddle and can change the set of parameters. It is not a limit assertion at one fixed parameter as $\varepsilon$ decreases.

A consequence in terms of just a peak count $k$ is $c\approx k^2/50$ and $g\approx k^2/100$ for the selected orbits, with arbitrarily small relative errors obtained by the same construction. This concerns a particular family. The [finite atlas](../chua-peak-knots/README.md) shows why peak count alone cannot identify arbitrary knots.

## The dynamical input

Let $P$ be the physical upward first return. The [tangency proof](../chua-torus-saddle/README.md) gives an analytic family near the complete connecting orbit and the saddle, with a quadratic contact, nonzero normal splitting speed, and two negative saddle multipliers close to $-1.72521$ and $-1.694\cdot10^{-9}$. Transverse, ordered switching and first hits make each branch analytic by the implicit function theorem. A compact neighborhood of this return itinerary has a uniform bound on the number, duration and state range of its analytic flights.

Use the [localization and rescaling proof](LOCALIZATION.md). For all sufficiently large $j$, the infinite collection at one parameter comes from a common block of $L$ excursion laps and $j$ local laps near the saddle, where $L$ is fixed. Here $L$ may include more tail steps than the 22 used in the contact certificate, since the local box can be taken arbitrarily small. For a sink of least block period $r$ the numbers of local, exceptional and total upward returns are respectively

$$
m=rj,\qquad e=rL,\qquad N=m+e=r(j+L).
$$

All intermediate steps are on the physical branches. Each half-lap has the five simple extrema in the [section checks](../chua-torus-saddle/README.md#from-22-returns-to-any-number-of-local-turns). The same checks separate the upward points from the inverted downward points. These strict statements persist in a neighborhood of the compact connection. Thus all repeated blocks retain the counts and asymmetry. The parameter sets taken together over any tail of $j$ have dimension at least $1/2$. At each parameter supplied by this construction the infinitely many sinks have unbounded periods. Indeed at any bounded period the return equations use finitely many compact analytic charts, and strict sinks are isolated roots because 1 is absent from the spectrum. Restricted analytic cell decomposition gives only finitely many isolated roots in this domain. Equivalently, on the classical scan apply the [fixed-peak finiteness theorem](../../docs/chua-finite-census.md).

## The saddle contributes one negative half-turn per lap

Let $C$ denote the saddle orbit in three-space. Its unstable eigendirection, transported once around $C$ modulo the flow tangent, gives a path returning to a **negative** multiple of its starting vector. Thus it turns an odd number $\kappa$ of half-turns in a zero-linking transverse frame. This orientation convention uses the flow tangent followed by the two disk axes in positive ambient order. A zero-linking frame is one for which a small constant disk displacement gives a parallel curve of linking zero with $C$. All such oriented frames differ through maps of degree zero, so $\kappa$ is well defined.

The [interval check](../../research/chua_torus_coexistence/core.py) gives

$$
\boxed{C\text{ is an unknot},\qquad \kappa=-1.}
$$

The verifier works at the [decimal center](../chua-torus-saddle/center.json) of the validated saddle family. The saddle persists throughout the tangency interval with simple separated negative multipliers. Its first-return period remains primitive. The periodic embedding and the transported eigenline therefore vary continuously, and both discrete conclusions pass to the tangency and sufficiently nearby controls.

More explicitly, for the section matrix $M$ and unstable multiplier $\lambda$, start with $(0,M_{12},\lambda-M_{11})$ and check $0\notin M_{12}$. For a flight with matrix $A$, endpoint velocity $T$ and initial variation $Y$, set $U=e^{At}Y$ and restart at the next section with $U-T U_x/T_x$. This subtracts the tangential component required by the hitting-time equation. On the second half of the physical lap undo the central inversion in the saved state. The physical variation continues across the half-lap without a sign reset. Section corrections preserve its transverse class. The seam follows from $M$ and the eigenvector identity.

Apply the [blackboard framing calculation](../chua-doubled/README.md#computing-the-sign-in-a-fixed-framing). There its multiplier is $-1$. Here only the magnitude at the seam changes, which leaves the half-turn count unchanged. Interval propagation of the transverse angle gives $-1$ half-turn in the blackboard frame. The [polygon isotopy](../../research/chua_layer_atlas/ISOTOPY.md) preserves regular projection of the tangent. The integer diagram has eight crossings and writhe zero, so the blackboard correction is zero. It simplifies to a single circle by Reidemeister moves in Regina.

## Counting turns of arbitrarily close strands

The signed diagram calculation requires a uniform estimate for pairs of close laps, even when their separation is extremely small. Use the [diagram lemma](../chua-torus-twist/README.md) and its simple projection of the unknotted core. Each nearby lap is a graph in the common phase, with two transverse coordinates in a zero-linking frame. One can move the cuts slightly along the flow to avoid crossings and use a nearby generic view. The following constants hold uniformly for these small changes.

**Claim.** For two distinct strands that both make $h$ consecutive local laps, their transverse difference makes $\kappa h+O(1)$ signed half-turns. The error is independent of $h$ and of their minimum separation.

To prove this choose an oriented eigenbasis at the cut, placing the unstable vector first. A constant orientation-preserving coordinate change alters the total angle by a bounded endpoint error, since the lift of its direction map differs from the identity by a bounded periodic function. It preserves the half-turn count on the core eigenvector. The return derivative there in the new coordinates is $-D$ with $D=\operatorname{diag}(d_1,d_2)$, $d_1>1>d_2>0$. The one-lap derivative path to the phase disks is continuous and invertible, including through the switches. This follows by transverse matching and the cancellation of switching-time terms for a continuous vector field.

For any pair, its difference throughout a lap is the averaged derivative path applied to the initial difference. Use the segment between their two initial coordinates in a small convex disk. The averaged path is uniformly close to the derivative path of the core and thus everywhere invertible, with endpoint $-D_i$ where $D_i$ is arbitrarily close to $D$. The exact angle change for this lap is
$$
\kappa\pi+\arg(D_i v)-\arg(v)
$$
where $v$ is the initial difference and the last difference is taken strictly between $-\pi/2$ and $\pi/2$. Indeed $v\cdot D_i v>0$ uniformly on the unit circle, after shrinking the disk. The ambiguity by a multiple of $2\pi$ is constant by continuity in the direction and by straight interpolation to the limiting matrix path. At the unstable eigenvector of that path the formula is exact.

After taking out the alternating signs, the residual directions are iterates of $v\mapsto D_i v$. The cone $|v_2|\le |v_1|$ is strictly forward invariant, with each of its two halves mapped into itself. Before entering this cone, directions stay in the complementary half-cone with the same sign of $v_2$ whenever consecutive directions are both outside. These assertions follow by the strict diagonal inequalities and small perturbation. Thus during each of the two runs the acute angles telescope within one sector of width $\pi/2$. The single possible transition also costs at most $\pi/2$. This proves the claim without any separation factor.

## From turns to knot invariants

For each diagram follow every unordered pair of local laps forward by simultaneously advancing both indices by one, until one becomes exceptional. This partitions the $\binom m2$ pairs into paths. A path begins after an exceptional predecessor in at least one index, so there are at most $Ne$ paths. There is no closed path since some lap is exceptional. Keep the two strands ordered within a path. By the claim and the signed crossing formula of the [diagram lemma](../chua-torus-twist/README.md), the path contributes $\kappa$ times its length up to a bounded error. In the simple projection of $C$ all the local crossings have the same sign. The exceptional pieces account for $O(Ne)$ crossings, and the number $S$ of oriented smoothing circles is $O(N+Ne)$. Consequently the diagram writhe $w$ and crossing count $d$ satisfy
$$
w=-N^2/2+O(N+Ne),\qquad
d=N^2/2+O(N+Ne).
$$
For two different orbits use all $m_1m_2$ ordered pairs with one strand on each, and at most $N_1e_2+N_2e_1$ paths. Mixed writhe equals twice their linking number. Hence
$$
\operatorname{lk}(K_1,K_2)=-N_1N_2/2+O(N_1e_2+N_2e_1).
$$

For a knot diagram use [Shumakovitch, Theorem 1.A, Corollary 1.B and Lemma 1.C](https://arxiv.org/abs/math/0411643), applied also to the mirror. With the convention $s=2$ on the positive trefoil,
$$
|s(K)-w|\le S-1,\qquad
|s(K)|\le 2g_4(K)\le 2g(K)\le c(K)\le d.
$$
The third inequality follows by Seifert's algorithm on a minimal diagram. A single crossing change alters $s$ by at most two, giving $|s|/2\le u$. Also $u\le d/2$ by changing crossings to make the diagram descending or ascending, choosing the smaller of the two complementary sets. All statements apply to a small smoothing of a regular projected $C^1$ knot preserving its signed diagram.

The normalized errors above are $O(1/j)$ since $1/N\le1/(j+L)$ and $e/N=L/(j+L)$. They hold **uniformly in the block period**. Take $j$ large enough for the stated tolerance, and if necessary increase it so the normalized signed quantities stay strictly negative. At a single parameter with infinitely many such sinks one can extract a sequence with strictly increasing $|s|$. The Rasmussen invariant is a smooth concordance invariant and changes sign under reflection. This separates even the mirror classes. Linking is nonzero between every two members of the sequence. Since every sufficiently large $j$ meets the same tolerance, the tail-union dimension estimate applies.

## A shorter braid calculation on the classical parameter line

The same estimates follow directly from the [two permutation braids](../chua-torus-geometry/README.md#read-the-braid-on-a-single-plane), independently of the projection of the saddle. The [block bounds](SATELLITES.md#identifying-the-companion) put all normalized hits in the common disk. Let $a(y,z)=-.664y-.2z$ and let $H$ be the signed half return. The [interval calculation](core.json) encloses the following ratios on the two eigenlines of $DP$ at the saddle $p$ over the whole contact interval.

| Direction $v$ | $a(DH(p)v)/a(v)$ |
|---|---:|
| Unstable | $(.6629,.6630)$ |
| Stable | $(.0000462,.0000463)$ |

Both are positive and $a(DP(p)v)/a(v)$ is negative in both directions. Thus for two local upward hits whose difference is sufficiently close in direction to either eigenline, their order is preserved under the first half return and reversed under the second. This follows by averaging the derivative on their segment, shrinking the local box and using strictness. It survives the small shear used to break ties. Each such pair gives exactly one negative crossing.

To bound the other pairs use the same paths of simultaneous local laps as above. Write the difference in the eigenbasis as $(u,v)$ with $u$ unstable. Choose $\eta\in(0,1)$ small enough that the order conclusion holds when $|u/v|\le\eta$ or $|u/v|\ge 1/\eta$, including $v=0$. On the intervening compact range the limiting diagonal matrix multiplies this ratio by $|\lambda/\nu|>1$. By continuity the ratio grows by at least a fixed factor greater than one there for all sufficiently close averaged derivatives. The upper cone remains strictly forward invariant. Thus each path has only a bounded number of steps outside the two cones. At those steps and for any exceptional pair the two permutation braids together give at most two crossings. This proves the same estimates for $w,d$ and mixed linking. Oriented smoothing gives exactly $N$ circles in this closed braid diagram, so the genus and concordance argument also applies unchanged.

## Varying the other controls

Write $u=(\alpha,h_0,h_1)$ with $h_i=\alpha(1+m_i)$. A nondegenerate quadratic contact persists at a nearby $\beta_*(u)$ for each sufficiently close $u$. In the [localization coordinates](LOCALIZATION.md), solve $G(x,0,\mu,u)=G_x(x,0,\mu,u)=0$ for the contact position and the splitting parameter. The Jacobian has determinant $-2AD\ne0$. All itinerary, saddle and twist conditions persist by strictness and continuation. For the companion identification the [order argument](../chua-torus-order/README.md) uses finitely many strict bounds on compact sets, including the two coefficients of its sign recurrence. They persist as well. This supplies a common control neighborhood independent of the number of local steps, even when individual projected orders approach ties. Thus within any neighborhood of the original tangency in the atlas box there is an open set of triples of positive three-dimensional volume where every $\beta$ fiber contains a coexistence set of dimension at least $1/2$. At $\alpha=9$ use the allowed side of the parameter box.

For clarity, if the full set had vanishing Hausdorff measure in dimension $3+t$ for some $0<t<1/2$, cover it at each scale $1/k$ by balls of diameters $d_i\le1/k$ with $\sum_i d_i^{3+t}<2^{-k}$. Integrate the sum of $d_i^t$ over the triples hit by each ball, counting overlaps. The integral is at most a constant times $2^{-k}$. Summing in $k$ shows that almost every triple has fiber covers of $t$-cost tending to zero. This contradicts the fiber bound on the open set and proves the dimension assertion. The smooth coordinate change to $(\alpha,\beta,m_0,m_1)$ preserves it locally.

## Replay

From the repository root, first [check the contact and the section bounds](../chua-torus-saddle/README.md#replay). For the additional knot calculation use Python 3.12 with assertions enabled.

~~~sh
python -m pip install -r research/chua_word_prediction/requirements.txt
python research/chua_torus_coexistence/core.py | diff -u results/chua-torus-coexistence/core.json -
python research/chua_torus_coexistence/core.py --digits 100 --samples 256
~~~

The second run increases the 90-digit calculation to 100 digits and doubles the 128 subdivisions per flight. Both give the same oriented diagram signature, unknot and signed half-turn. The angle and knot verifications are computer-assisted. The passage to all large $j$, the dimension estimate and the conclusions for infinite collections use mathematical proofs and the cited theorems.
