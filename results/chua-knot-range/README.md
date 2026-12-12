# How complicated can a Chua knot be?

A periodic orbit comes with a short description of its knot. **Sort points on the boundaries of strips.** Two arcs in the same strip cross exactly when their ends alternate. The direction of a single real eigenmode determines the crossing sign. The construction works for any number of turns, including arbitrarily close strands. It also recovers the link of several cycles at the same circuit setting.

Two [strictly attracting examples](#two-tests-of-the-range) settle basic questions about the range. With **nine peaks** the circuit already traces a hyperbolic pretzel knot, $12n242$ up to mirror. With **21 peaks** it can trace a nonfibered knot. In particular no construction restricted to homogeneous braid closures can generate all the attracting knots.

For example, the [175-peak torus orbit](../chua-torus-diagrams/README.md) gives 1,050 pieces. From their end orders the [calculation](torus35.json) finds 23,694 diagram crossings, knot determinant 1 and Jones coefficient $c_3=8\,739\,360$. The [invariants agree](#replay) with those of the predicted $T(17,-35)$. The drawing can have far more crossings than a minimum diagram.

## Predictive bounds

Take the continuous [three-segment circuit](../chua-contact/README.md) in the closed box

$$
\gamma=0,\quad 9\le\alpha\le9.015,\quad 14\le\beta\le14.7,\quad
-1.30\le h_0\le-1.27,\quad 2.57\le h_1\le2.58.
$$

Use a nonconstant periodic orbit $\Gamma$ with its full least period $T$. Count strict maxima $K$ of $x$ and $K_z$ of $z$. Let $M$ be the number of exterior visits, half the number of diode switches. Count cyclic changes of side between consecutive visits as $b_{\rm ch}$. A touch stays inside its flight.

**Theorem, using computer-assisted bounds on the flow.** The following restrictions hold even for unstable periodic orbits.

| Quantity | Upper bound |
|---|---:|
| Period $T$ | $<10K$ |
| Bridge number, the least possible number of height maxima | $\le M-b_{\rm ch}/2$ |
| Braid index, the fewest strands in a closed braid | $\le\min(K,K_z)$ |
| Stick number, the fewest edges of a spatial polygon | $\le 10M+3T<40K$ |
| Minimum crossing number | $<8K^2$ |
| Seifert genus | $<4K^2$ |
| Absolute linking number with another cycle at the same settings | $<8K_1K_2$ |

If **both transverse multipliers have modulus at most one**, let $J$ count outward passages through $|x|=1-h_0/h_1$. Each visit contributes at least one, so changes of side in the passage word give the same $b_{\rm ch}$. The [passage bounds](../chua-stopping/README.md) give $M\le J\le K$ and $T<59J$. Thus

$$
\operatorname{br}(\Gamma)\le J-b_{\rm ch}/2,\qquad
\operatorname{stick}(\Gamma)<187J,\qquad
\operatorname{cr}(\Gamma)<\tfrac{65}{2}J^2,\qquad
|\operatorname{lk}(\Gamma_1,\Gamma_2)|<\tfrac{65}{2}J_1J_2 .
$$

For a pair, require the multiplier condition on both orbits for the last bound. Across the **entire box** at most $\exp(O(Q\log Q))$ different knot types occur with $K\le Q$, or with $J\le Q$ under that condition. This counts knot types. Different stability regions may have the same knot.

The powers of $K$ and $J$ in the geometric bounds are sharp. In the [torus family](../chua-torus/README.md), $K=5n$, $M=4n$, $4n\le J\le5n$, and the bridge number is $\lfloor n/2\rfloor$ by [Schubert's theorem](https://www.math.ucdavis.edu/~jcs/pubs/tknots.pdf#page=1). Both braid index and half the number of sticks dominate bridge number, by putting a closed braid in thin circular position or counting maxima of a generic polygon height. Genus is $\lfloor(n-2)^2/4\rfloor$, forcing at least twice as many crossings by Seifert's construction. The [coexistence theorem](../chua-torus-coexistence/README.md#how-complicated-are-the-knots) supplies links of order $K_1K_2$. The numerical constants above can leave considerable room.

These tests can rule out a proposed shape at low complexity. A knot with bridge number $p$ needs at least $p+b_{\rm ch}/2$ visits. A cycle with two visits alternating sides must be unknotted. The tests alone give no existence theorem for a proposed knot at a larger count. Whether the unrestricted attracting knots exhaust all knot types remains open.

## Two tests of the range

These examples use the [archived exact diagrams](../chua-peak-knots/diagrams.json) of attracting cycles at $\alpha=9$, $h_0=-9/7$, $h_1=18/7$, $\gamma=0$. Read the full decimal controls from the [input records](../chua-peak-search/peaks.jsonl). The [checks](../../research/chua_knot_range/test_mode_diagrams.py) use the pinned versions of Regina and Spherogram. Simplifying a diagram by Reidemeister moves preserves the knot even if the simplification stops above the minimum crossing number.

### A hyperbolic knot at K9

At $\beta\approx14.30582347$ the complement of the K9 knot has ideal triangulation signature `dLQacccjnbs`. The complement of Spherogram's `12n242` diagram has **the same combinatorial triangulation**, with orientation ignored. By the [Gordon–Luecke theorem](https://math.utexas.edu/directory/john-luecke) this identifies the knot up to reflection and reversal of traversal. The full Jones polynomials differ and agree on reflecting the table diagram. Thus **K9 is the mirror of Spherogram's representative**, and its opposite orbit realizes that representative. This is the [pretzel knot $P(-2,3,7)$](https://knotinfo.org/descriptions/pretzel_notation.html) up to mirror.

**Another way to recognize K9.** Apply the sign change $t=-x$ to its Alexander polynomial normalized with constant coefficient $+1$. The exact diagram gives
$$
\Delta_{K9}(-x)=x^{10}+x^9-x^7-x^6-x^5-x^4-x^3+x+1 .
$$
This is the [Lehmer polynomial](https://www.math.fsu.edu/~hironaka/papers/pretzel.pdf). The connection with the pretzel knot is classical. Here it supplies a second check on the diagram of an attracting circuit trajectory. The polynomial alone would not identify the knot, and its roots are unrelated to the two transverse multipliers in the stability test.

Here is an exact geometric check. The three ideal tetrahedra have shapes $z,z,w$, with

$$
z^3-2z^2+z-1=0,\qquad \Im z>0,\qquad w=2z-z^2 .
$$

Indeed the real cubic has just one real root in $(1,2)$, as both stationary values are negative. Thus $0<\Re z<1/2$ and $\Im w=2(1-\Re z)\Im z>0$. The verified rectangular equations use columns for the powers of the three shapes and then of one minus each shape, with right hand sides all 1. Substituting these shapes into the **three edge** and **two cusp** products gives

$$
\frac{z^2w^2}{(1-z)^2},\qquad
\frac{1-w}{z^2w^2},\qquad
\frac{(1-z)^2}{1-w},\qquad
\frac{1-w}{(1-z)^2},\qquad
\frac{z(1-w)}{z(1-z)^2}.
$$

All are exactly 1 since $zw=z-1$ and $1-w=(1-z)^2$. Around each edge the angle sum is a positive multiple of $2\pi$, and the three sums total $6\pi$, so each is exactly $2\pi$. The two cusp products give trivial linear holonomy along generators of the torus. Thus the cusp section inherits a Euclidean metric, complete by compactness. This proves hyperbolicity by the [ideal tetrahedron gluing criterion](https://arxiv.org/abs/1310.3410), independently of any floating-point shape or volume returned by the library. Here hyperbolicity describes the geometry of the knot complement. It is separate from the stability of the orbit.

### A nonfibered knot at K21

At $\beta\approx14.32738112$ the normalized Alexander polynomial of K21 has degree 20 and **both end coefficients equal to 2**. The test checks all 21 coefficients over the integers. For a fibered knot the infinite cyclic cover of its exterior is homotopy equivalent to the compact fiber, with deck action given by the monodromy. Its Alexander polynomial is therefore the characteristic polynomial of an integral automorphism up to a unit. The end coefficients must have absolute value one. This excludes fibering for K21 and its mirror. In particular neither is a homogeneous braid closure, by [Stallings' theorem](https://research-information.bris.ac.uk/ws/portalfiles/portal/172921010/Final_Copy_2018_09_25_Bode_B_PhD.pdf#page=43). A homogeneous braid uses each generator with only one sign and includes positive braids as a special case.

## Why one coordinate is monotone on every flight

Write $M_\sigma$ for visits to sign $\sigma=\pm1$ and $T_\sigma$ for their durations **including the middle flights immediately preceding them**. Use $r,-a\pm i\omega$ in the middle and $-R,A\pm i\Omega$ outside. The [spectral bounds](../../docs/chua-orbit-bounds.md#spectrum) and the trace and determinant give

$$
2.16<r<2.27,\quad 3.9<R<4,\quad .93<a<1,\quad
0<A<.22,\quad 2.61<\omega<\pi,\quad 2.97<\Omega<\pi .
$$

For the coordinate along the real eigenvalue $\lambda$ put

$$
H=\frac{\lambda^2+\lambda+\beta}{\alpha}(x-E_x)+\lambda y+z-E_z,
\qquad \dot H=\lambda H .
$$

Here $E$ is the equilibrium of the affine piece. This is the [real modal amplitude](../chua-alternation/README.md#one-pair-with-three-free-variables) multiplied by $\Delta/\alpha>0$, with $\Delta=(\lambda-\mu)^2+\nu^2$ if the complex pair is $\mu\pm i\nu$. In the positive exterior, $H<0$. Indeed the uncentered amplitude $u=\ell_o X$ is $\rho$ times the convolution of the clipped voltage with $R e^{-Rt}$ on the past, where $\rho=\ell_o E_+>0$. Thus $|u|<\rho$ since the cycle visits the middle. By inversion the negative exterior has $H>0$. In either case the sign of $\dot H$ is the exterior side.

The [three exclusions](../chua-rotation/README.md#three-exclusions) give a useful dichotomy **before imposing stability**. Normalize each inward switch to $x=1$ by odd symmetry, and let $w=-\dot x$, $c=\rho-u$ there. Exclusion 0 applies to every periodic orbit, so $0\le c<1/16$.

- If all inputs have $w+9c/2<39/16$, exclusion 2 gives transverse switches, no middle touches and a passage through the equilibrium level on each visit. In particular $M\le K$.
- Otherwise exclusion 1 propagates the large input backward all around the cycle. Every middle flight is strictly decreasing to $-1$ with strictly negative endpoint velocity. Its duration is at most $.7$, and the following exterior duration is less than $1.2$, as checked by [`monotone` and `detect`](../../research/chua_rotation/rotation.cpp). Each exterior has exactly one strict extremum. Thus $M=2K$, $M_+=M_-=K$ and $T<3.8K$. The [alternation theorem](../chua-alternation/README.md) rules this case out under the multiplier condition.

Consequently every actual switch is transverse and every grazing is exterior. For the middle flight starting at the normalized input, put $U=\ell_i X=k-bw-mc$ with [the section constants](../chua-alternation/README.md#one-pair-with-three-free-variables). Write $C=e^{-at}\cos(\omega t)$, $S=e^{-at}\sin(\omega t)/\omega$. The voltage is

$$
x(t)=x_0(t)+U\big[e^{rt}-C-(a+r-1/b)S\big],\qquad
x_0(t)=C+\big(a-(k-mc)/b\big)S .
$$

The bracket is positive for $t>0$. Indeed $0<1/b=\Delta_i/(r+R)<3.4<2(a+r)$, so after multiplying by $e^{at}$ the subtracted terms are at most $1+|a+r-1/b|t<e^{(a+r)t}$. Also $1.95<k/b=-h_0\beta/(rR)<2.27$ and $0<m/b=\Delta_o/(r+R)<5$. Hence $x_0=e^{-at}(\cos\omega t-D\sin\omega t)$ with $0<D<1$. Before the first quarter turn this lies strictly between $-1$ and $1$ for positive time. Subsequently its modulus is at most $\sqrt2 e^{-.93/2}<1$. So $U$ is nonzero and **its sign is exactly the exit side**. Undoing normalization, the sign of $\dot H$ is again the destination side. This remains true however long the flight stays near the stable plane.

For the period estimate, apply the [single-flight bound](../../docs/chua-orbit-bounds.md) before its final rounding. A flight with $k$ strict extrema has duration below $1.8(k+2)+.5$ in the middle and $1.125(k+2)+.35$ outside. These follow by substituting the displayed spectral bounds in $(1+|\mu/\lambda|)\pi/\nu$ and $|\lambda|^{-1}\log(1+2|\lambda|/\sqrt{\mu^2+\nu^2})$. In the middle use $\sqrt{a^2+\omega^2}=\sqrt{-h_0\beta/r}>2.79$. Every exterior visit contributes at least one extremum. Summing and charging the smaller exterior coefficient at least $M$ times gives $T<3.6K+6.025M$. In the first case above this is below $10K$. The second case already has a stronger bound.

## From a flow to a knot diagram

Use the construction on one cycle or a finite union of disjoint cycles of the same field. View the three slabs from left to right in $x$. Insert narrow collars at the two switches by translating the outer slabs and extending each transverse strand straight across the gap, keeping $y,z$ fixed. This preserves the link. Indeed in a small neighborhood of a switch the strand is a graph over $x$. Stretch its domain and insert a constant piece. The different graphs lie in disjoint neighborhoods. A grazing on the same wall stays in the corresponding outer slab. Equivalently, let the gap grow continuously from zero, using monotone parametrizations on the switch neighborhoods.

On each slab change coordinates to $(x,H,-y)$, using the original $x$ for computing $H$. This is an orientation-preserving rotation and shear, with $y,z$ recovered uniquely. Add constants to $H$ placing all the right-hand exterior points above the middle and all left-hand ones below. Interpolate the formulas linearly between the two walls of each collar. This gives one global change of coordinates, isotopic to the identity. The projected collar strands are line segments.

Read height in the second coordinate. From exterior $\sigma$ to the next exterior $\tau$ the successive directions are

$$
\sigma,\quad -\sigma,\quad \tau,\quad \tau,\quad \tau
$$

for the first exterior, inward collar, middle, outward collar and second exterior. Each same-side transition contributes two turns, each change of side one turn. Round each corner monotonically or with just one extremum according to these signs. Half the turns are maxima. This proves $\operatorname{br}\le M-b_{\rm ch}/2$.

### Avoiding degeneracies

For the diagram we can assume strict slab interiors and distinct heights of the endpoints on each wall viewed from each side. Here is why the reduction preserves the link and the affine equations used in each slab.

1. For a grazing exterior flight first contract the state toward its exterior equilibrium by a factor $1-\varepsilon$. This is still an affine solution. The grazings move strictly inside the exterior and the two ends extend slightly in time to transverse switches.
2. Now vary the initial conditions of the individual flights independently on their starting walls. Strict interiors persist. Each terminal point varies by a local diffeomorphism of sections, by transversality at both ends. The height is a submersion on each wall, so arbitrarily small choices break any ties between distinct flights. The two ends of the same flight already have different heights by monotonicity.
3. Keep joining corresponding ends by linear interpolation across the collars in $(x,H,-y)$. There are finitely many compact embedded pieces. Each has changed by an arbitrarily small $C^1$ perturbation after rescaling its domain, with the same incidence and with $x$ still monotone across every join. Disjointness persists away from the joins by compactness, and at the joins by this monotonicity. The same applies during the perturbation, giving an isotopy. The signs of $H$ on each original flight also persist, using its unshifted formula.

No perturbation is needed for the strictly separated interval data in the replay. In the proof, bounds involving duration can be taken in the limit of arbitrarily small perturbations.

### The two crossing rules

In each slab separate the signs of the **unshifted** $H$. Within one such part put

$$
u=\frac{\log|H|}{\lambda},\qquad \dot u=1,\qquad d=\operatorname{sign}(\dot H).
$$

At the same $u$ the real modes agree. The difference of any two voltages is $e^{\mu u}(B\cos\nu u+C\sin\nu u)$. It cannot vanish identically, since equal $x,\dot x,H$ recover the same full state. Consequently every pair meets in projection at most once per unit interval, and always transversely. Slice at $u=j+\theta$ for integer $j$ and generic $0\le\theta<1$. Avoid endpoint heights and crossings on the cuts, a finite set of forbidden phases.

| Cell | Which arcs meet? | Sign of the ordered determinant of projected tangents (over, under) |
|---|---|---:|
| Strip of one slab and one sign | Endpoints alternate on its boundary | $-d$ |
| Collar at wall $\sigma$ | Endpoints alternate on its boundary | $-\sigma\,d_i d_j$ |

Here $d_i,d_j$ in a collar are the individual signs of motion in $x$. Larger $-y$ means over. At a strip crossing this is the smaller $\dot x$, giving the first sign. More precisely, with $v$ measured from the strip midpoint, subtract the common real-mode voltage and divide by $e^{\mu v}\cos\nu v>0$. Each strand becomes $B_i+C_i\tan\nu v$. The overpass always has smaller $C_i$, providing a consistent height order even at a multiple crossing.

For two collar pieces write $D$ for their difference in projected heights, in the order $i,j$. Before any perturbation,

$$
D_{\rm right}-D_{\rm left}=-\sigma(r+R)(y_i-y_j).
$$

If the original $y$ values agree, the $z$ values differ and both wall differences have the same strict sign. Such a pair cannot cross after sufficiently small perturbations. Otherwise the smaller original $y$ is over and the sign of this slope difference persists. This proves the second rule and gives a consistent ordering in each collar. In either kind of cell a pair meets at most once. Alternation on the boundary is therefore necessary and sufficient.

### Why the orders suffice

Regard each occupied rectangle as a disk, cutting off unbounded parts beyond the compact strands. Number pieces consecutively in time along each component. Record the signed endpoints, positive for start and negative for finish, counterclockwise around each cell. Retain the cell type, the indicated signs and the component divisions. No distances or intersection coordinates are needed.

Assign all pieces distinct constant levels of the hidden coordinate, respecting each cell's overpass order. To see the isotopy, first change the hidden heights by convex interpolation, keeping the projection fixed. At projected crossings every strict overpass inequality persists. At the ends join the two new heights by a vertical segment, possible since each endpoint projects to a separate point untouched by other pieces. These little joins can equivalently start in disjoint endpoint neighborhoods. Inside a disk at its own level, a piece can now follow any simple arc with the same ends and interior in the open disk. Such arcs are isotopic relative to the boundary. This also resolves multiple crossings.

One choice uses straight segments in a convex polygon with the recorded cyclic order, assigning overpasses by the signed determinant rule. Map that disk back to its cell with the prescribed boundary points. Different choices give the same tangle by the preceding argument. Following the numbered pieces in order produces a planar diagram of the knot. For a link, keeping the order of cells in each slab and the components also specifies the placement, including crossing-free parts. Empty strips can be omitted. For the stick count, use the actual rectangles instead. One segment suffices for ends on different edges and two via an interior point for ends on the same edge. Collar pieces use one. The vertical joins cost at most one further stick per piece.

## Counting pieces and crossings

Average over the cut phase. A flight of length $l$ meets on average $l$ cuts, so some generic phase gives at most $T$ cuts in total. Thus there are at most $S=2M+T$ strip pieces and $2M$ collar pieces. This yields at most $3S+4M=10M+3T$ sticks, below $40K$ in either case of the dichotomy. The bound holds without a perturbation term because counts are integers. The code uses $O(K)$ symbols with indices of $O(\log K)$ bits, and likewise with $J$ under the multiplier hypothesis. Use consecutive ranks for the occupied strips in each slab even if their actual clock levels are very large.
An explicit ceiling for the number of knot types is

$$
\sum_{p=1}^{n-1} (2p)!\,2^{5p},
\qquad
n=\begin{cases}
14Q & K\le Q,\\
63Q & J\le Q\text{ with both transverse moduli at most one}.
\end{cases}
$$

Indeed $p\le4M+T<n$ pieces suffice for integer $Q\ge1$. Permute the $2p$ distinct signed endpoints, insert cell separators in the gaps, then spend two bits per cell (strip or collar and the base crossing sign) and one bit per piece (the direction in a collar). This recovers the oriented crossing diagram by the two rules. A single component with crossings has a connected projection, so its planar diagram determines its knot on the projection sphere. A crossing-free component by itself is unknotted. The count deliberately includes many unrealizable strings.

Two flights of lengths $l_i,l_j$ in the same part of a slab cross in projection at most $1+\min(l_i,l_j)$ times, by the spacing $\pi/\nu>1$. For each destination $\sigma$ there are $M_\sigma$ middle flights, $M_\sigma$ exterior flights and $2M_\sigma$ collar strands. Using $\min(u,v)\le(u+v)/2$ gives the following diagram bound.

$$
\operatorname{cr}(\Gamma)\le
\sum_{\sigma=\pm1}\left[
2\binom{M_\sigma}2+\binom{2M_\sigma}2+
\frac{M_\sigma-1}{2}T_\sigma\right]
\le 3M^2-2M+\tfrac12(M-1)T .
$$

When $M\le K$ this is below $8K^2$. When $M=2K$, use the first sum and $M_\sigma=K$, $T<3.8K$ to get less than $7.9K^2$. Seifert's construction gives the genus bound. For two orbits count only crossings between them. The absolute linking number is at most half the mixed crossing count, so

$$
2|\operatorname{lk}|\le\sum_\sigma
\left[6M_{1,\sigma}M_{2,\sigma}+
\tfrac12(M_{2,\sigma}T_{1,\sigma}+M_{1,\sigma}T_{2,\sigma})\right].
$$

Each $M_{i,\sigma}\le K_i$. If either orbit has $M_i\le K_i$, the sum of products is at most $K_1K_2$ and the duration terms total less than $10K_1K_2$. Otherwise the sum of products is $2K_1K_2$ and the duration terms total less than $3.8K_1K_2$. Inserting $M_i\le J_i$ and $T_i<59J_i$ for nonexpanding transverse multipliers proves the claimed passage bounds.

## A second obstruction from derivatives

For a smooth periodic scalar $f$ with nondegenerate critical points, an embedded curve $(f,f',f'')$ is a framed holonomic knot. Its projected tangent $(f',f'')$ winds once clockwise per maximum, as seen by counting crossings of the downward ray. [Ekholm and Wolff, Theorem 1.2](https://arxiv.org/pdf/math/0206190) bound the braid index by the negative of that winding. Holonomicity on its own imposes no knot-type restriction, by [Vassiliev's theorem](https://arxiv.org/abs/math/9810026). Here the useful quantity is the **number of maxima**.

For $f=z$, the three entries $(z,-\beta y,-\beta(x-y+z))$ are an invertible linear change of coordinates, possibly reflecting the knot. Reflection preserves braid index. The signal $z$ is $C^3$ since $x$ is $C^1$ and $y$ is $C^2$. If $z'=z''=0$, then $z'''\ne0$ by nonstationarity. Such a point is a stationary inflection. On each affine flight the signal is analytic and nonconstant, so there are only finitely many critical points. One can remove each stationary inflection by adding a small multiple of $t-t_0$ with the sign of the third derivative and a smooth cutoff equal to one near $t_0$. This introduces no extrema, since the velocity has that sign locally except at the point itself and stays away from zero in the cutoff transition. Smooth approximation in $C^3$ now preserves the number of maxima and the knot, by $C^1$ openness of regular embeddings up to isotopy.

For $f=x$ an extra step is necessary because $\ddot x$ can jump at a switch. Write $\dot x=\alpha y-g(x)$ and replace $g$ by a smooth $g_\varepsilon$ agreeing outside strips of width $\varepsilon$ **inside the middle** at both thresholds. Use a uniformly bounded first derivative and uniform convergence. Exterior grazing arcs are then unaffected. Around each transverse switch choose a small interval with $|\dot x|$ bounded below. Solve

$$
f'=\alpha y(t)-g_\varepsilon(f)
$$

on this interval with the old starting voltage. The solution converges to $x$ in $C^1$ by the uniform Lipschitz bound, and stays strictly monotone. Near the end of the interval, away from thresholds, it converges in $C^3$ because both right sides use the same affine piece. Blend it back to $x$ there by a fixed smooth cutoff. At the start it already agrees locally. Do this at all switches.

Under the global triangular change of variables

$$
(f,v,a)\longmapsto
\left(f,\ Y=\frac{v+g_\varepsilon(f)}{\alpha},\
\frac{a+g_\varepsilon'(f)v}{\alpha}-f+Y\right)
$$

the curve $(f,f',f'')$ converges in $C^1$ to the physical orbit. On the modified inner intervals its image is exactly $(f,y,z+x-f)$, which avoids any estimate on $g_\varepsilon''$. The change of variables is an orientation-preserving diffeomorphism isotopic to the identity by interpolating its triangular coordinates. The remaining stationary inflections are inside affine pieces, where $x'=x''=0$ implies $x'''\ne0$ by the field equations. Remove them and smooth as before. This gives a holonomic representative with exactly $K$ maxima, completing the braid bound.

## What inversion forbids

If $\Gamma$ equals its central inverse, inversion acts by half a period. Indeed it commutes with the flow, is an involution, and fixes no point on a nonconstant orbit. It reverses ambient orientation and preserves the orientation of the knot. Thus the knot is **strongly positive amphicheiral**. The symmetry also holds in the piecewise-linear category by taking a sufficiently fine inscribed polygon with matching half-period subdivisions.

[Hartley and Kawauchi, Theorems 2 and 3](https://gdz.sub.uni-goettingen.de/download/pdf/PPN235181684_0243/PPN235181684_0243.pdf#page=70) give concrete exclusions.

- The Alexander polynomial is a square up to a unit. In particular both $|\Delta(-1)|$ and the odd part of $|\Delta(2)|$ are squares.
- No nontrivial two-bridge knot can be such an orbit. This even excludes the amphicheiral figure-eight knot on the symmetric branch.

If $\Gamma$ and $-\Gamma$ are distinct, then $\operatorname{lk}(\Gamma,-\Gamma)=0$. Inversion changes the sign of linking while exchanging the two components, and exchange preserves linking. These restrictions do not exclude an asymmetric pair of a particular knot and its mirror.

## Replay

The [verifier](../../research/chua_knot_range/mode_diagrams.py) recertifies the [peak-search roots](../chua-peak-search/peaks.jsonl) with interval arithmetic. At phase $\theta=1/3$ it certifies all boundary inequalities without a grazing perturbation. Arcs are numbered from one, beginning with a collar. A cell record gives the region, direction $d$, strip index and cyclic list of signed endpoints. Direction zero denotes a collar, with individual directions listed separately. The stored SHA-256 digests use Python's default `json.dumps` on the code. The optional single-peak command prints the same object with indentation.

For **all 115** [records](peaks.json), the odd part of $|\Delta(2)|$ and the coefficient $c_3$ of $h^3$ in $V(e^h)$ agree with the [independently obtained classes](../chua-peak-knots/classes.json). All 106 determinants in the [polygon data](../chua-peak-knots/diagrams.json) also agree. The codes contain 41,701 pieces over 11,204 flights and produce 475,835 crossings. All 38 symmetric records pass the two square tests.

| Record | Pieces | Diagram crossings | Determinant | $c_3$ |
|---|---:|---:|---:|---:|
| K8 | 50 | 60 | 5 | $-30$ |
| K11 | 64 | 70 | 25 | 0 |
| K35 | 215 | 1,065 | 157 | 846 |
| K201 | 1,170 | 31,250 | 292,581,025 | 0 |
| [35 upward returns](torus35.json) | 1,050 | 23,694 | 1 | 8,739,360 |

The last row uses the separate [torus construction](../chua-torus-diagrams/README.md), where a previous polygon simplification was inconclusive. The three invariants agree with the torus formulas for $p=17,q=-35$. For these odd coprime indices the determinant is 1, the odd part is $(2^{|pq|}-1)/((2^p-1)(2^{|q|}-1))$ and $c_3=-pq(p^2-1)(q^2-1)/24$, from the usual torus polynomials. These are independent consistency checks. Identification still uses the braid proof.

From the repository root with Python 3.12 and assertions enabled, run

~~~sh
python -m pip install -r research/chua_word_prediction/requirements.txt
D=research/chua_knot_range
R=results/chua-knot-range
python "$D/test_mode_diagrams.py"
python "$D/mode_diagrams.py" --peak 8
python "$D/mode_diagrams.py" --jobs 3 | cmp - "$R/peaks.json"
python research/chua_torus_windows/seeds.py --orbits /tmp/torus-orbits --jobs 3
python "$D/mode_diagrams.py" --orbits /tmp/torus-orbits | cmp - "$R/torus35.json"
~~~

### Computing the invariants without a large matrix

The code places endpoints on an integer parabola in cyclic order and joins them by chords. It checks for multiple crossings and retries with another spacing if necessary. Crossing parameters and their order are rational. Each signed crossing gives the [Alexander relation](../../research/chua_peak_knots/alexander.py)

$$
U_{\rm out}=t^s U_{\rm in}+(1-t^s)O
$$

for underpass colors $U$ and overpass color $O$, with $s=\pm1$. Work over $\mathbb Z$ for $t=-1$ and $\mathbb Z[1/2]$ for $t=2$. Keep only the $2M$ colors on the exits from collars. Within each strip process entire pieces in topological order from over to under. At each crossing the needed overpass color is already known. Process strips by increasing clock, then collars. All intermediate eliminations use unit pivots. Indeed one can subdivide every arc at the cell ends and overpasses by inserting equality relations, then eliminate the outgoing variables by the displayed rule. Deleting the first collar-exit color and its incoming relation before elimination gives a cofactor of this subdivided presentation. It has the same absolute determinant up to units as the usual Alexander minor, since each equality subdivision can be undone by a unit pivot, choosing the redundant relation and base color on that arc. Clearing powers of two preserves the odd part. Thus K201 needs a final determinant of order 315.

For $c_3$ the [descending-diagram skein calculation](../chua-peak-knots/README.md) needs the sum of quadratic coefficients of the two components at each smoothing. The verifier counts interleaved pairs in two sweeps, with integer arithmetic. Order chords by first endpoint. At the smoothing of an under-first chord $i$, a contributing pair belongs to one of three classes.

1. Both chords lie strictly inside $i$. Sweep backwards and accumulate each interleaved pair at the later chord. Query entries whose second endpoint is before the end of $i$.
2. Both start after the end of $i$. Use a suffix sum by earlier chord.
3. The earlier chord starts before $i$, the later one after the end of $i$. They interleave, so the earlier one also ends after $i$. Sweep forwards with the earlier chord already over-first, reversing its sign if it was flipped.

Only pairs with exactly one under-first chord contribute. Two earlier chords are both over-first by this step. This exhausts the two component diagrams, and the sum of sign products times $-3/2$ gives the required quadratic sum. On diagrams of at most 150 crossings the command also checks both reduced calculations against the original Alexander and Jones routines.
