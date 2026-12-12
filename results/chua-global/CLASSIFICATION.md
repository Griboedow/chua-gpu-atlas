# A finite graph for each crossing count

What is a label for a whole Chua layer, even when the switching sequence changes? Count the outward crossings of the two planes through the outer equilibria, then use a **finite graph at that count**. Two orbits are in the same component exactly when their graph labels agree. There is also a convergent algorithm using exact rational Euler steps and outward-rounded bounds. It can certify a connection or bound how close to loss of stability every connecting path would have to come.

[Examples and data](README.md) · [Crossing theorem](../chua-rotation/README.md) · [Flow estimates](../chua-contact/README.md) · [Width](../chua-global-width/README.md)

## 1. The objects

Use the [lossless equations](../chua-contact/README.md#equations-and-scope) with $p=(\alpha,\beta,h_0,h_1)$, $h_i=\alpha(1+m_i)$, in

$$
B=[9,9.015]\times[14,14.7]\times[-1.30,-1.27]\times[2.57,2.58].
$$

Keep both $p$ and a primitive periodic sink. Changing the phase is allowed. A **global layer** here means one connected component of this space. We may then identify a component with its centrally inverted image. The topology is relative to the closed box. Loss of strict attraction ends a path. Touching a diode threshold, changing the number of extrema or crossing a parameter face within the box need not end one.

For $z=(X,p,T)$ use the uncut time map and the full period. Put

$$
F(z)=\Phi_T(X,p)-X,\quad M=D_X\Phi_T,\quad
\tau=\operatorname{tr}M-1,\quad D=\det M,
$$

$$
s(z)=\min\{1/T,\ 1-D,\ 1+\tau+D,\ 1-\tau+D\}.
$$

With $T>0$ the equations $F=0,\ \det(M-I)=0,\ s>0$ give precisely the strict periodic sinks, **including repeated traversals**. The second determinant is a necessary test at a nonconstant orbit. It excludes every equilibrium since their [linear spectra](../../docs/chua-orbit-bounds.md#spectrum) have no imaginary-axis eigenvalue. The remaining eigenvalues pass the two-dimensional Schur test. Liouville's formula gives $0<D<1$ on this set. Thus $s\le1$. This score measures stability with a period cutoff and is independent of phase.

The [contact estimates](../chua-contact/README.md) give $C^1$ dependence even through a grazing. At a root choose an axis $i$ with field component $f_i(X,p)\ne0$. Let $w=(X_i,p)$ be the free variables and $v$ the two remaining state coordinates and $T$. Then $F_v$ is invertible. Indeed $M-I$ has a simple zero eigenvalue with eigenvector $f$. Its range excludes the time column $f$. The coordinate plane omitting $i$ complements the kernel. This gives a local graph over $w$ with a convex relative base, including at a corner of $B$.

The number of traversals is locally constant. If the orbit is repeated $k$ times, the primitive return is itself a sink by taking powers. Continue it in the same phase section. Repeating the result gives the unique local continuation at the longer time. Primitivity cannot fail by a sequence approaching a primitive orbit. The uniform bound $T_{\min}>2/15$ for each nonconstant period bounds the possible divisors locally, so a subsequence would give an earlier return at the limit. We can therefore keep whole primitive components and discard all others.

Phase acts continuously by flowing for a fraction of $T$, with compact connected circle fibers. The quotient is Hausdorff and the projection open. The components just found are open, path connected and saturated by phase. Hence their images are precisely the components after removing phase. The same proof applies to a fixed scan, with the free parameter restricted to the scan. Projection of the phase quotient to parameters is a local homeomorphism by the transverse section argument. Over a line its connected sheets are graphs over intervals, as in the [width proof](../chua-global-width/README.md).

## 2. A discrete invariant that makes the problem finite

Let $e=1-h_0/h_1$. Count the times in one least period at which $x=e$ with $\dot x>0$ or $x=-e$ with $\dot x<0$. Call this integer $J$. The [crossing proof and interval exclusions](../chua-rotation/README.md) give three facts on all of $B$.

- Every encounter with either plane is transverse.
- $J\ge1$.
- $T<64J$.

The [stronger subsequent estimates](../chua-stopping/README.md) give $J\ge3$, $T<59J$ and $2K<63J$. We keep the original looser cutoff $64j$ in the construction. The [word test](ITINERARY.md) can also exclude grazing on a whole component.

In particular $J$ and the cyclic order of the sides are locally constant, even at a diode contact. The two planes move with the parameters and differ from the diode thresholds. A path cannot go through higher and higher periods to connect two roots with the same $J$.

**Finite classification.** For each positive integer $j$ perform the following construction.

1. Form the set $S_j$ of roots in Section 1 with $2/15<T<64j$, $\|X\|_\infty<103$, least period $T$ and exactly $j$ outward encounters. Include every phase. Add the coordinate $s$ **first**, recording its actual value at each root.
2. Take a cylindrical cell decomposition compatible with this set. Keep one vertex per cell contained in the set. Join two vertices when one cell meets the closure of the other, in either direction. A common limit outside both cells is insufficient.
3. Label a point by $j$ and the connected group of its vertex in this finite graph. For instance, for a fixed choice and ordering of the decomposition use the least vertex index in the group. In the inversion quotient take the smaller label for $X$ and $-X$.

**Proof.** This is a bounded restricted analytic problem. The [contact count](../chua-contact/README.md#a-uniform-bound-on-contacts-and-extrema) allows at most $6\lceil 384j\rceil+1$ pieces. Starting at a region change, the stronger crossing bound gives at most $2j$ actual flights. Use closed region membership, allowing touches. The affine flow and variational matrices are analytic functions on a neighborhood of each compact time and parameter box. Quantifying over intermediate times enforces the regions, absence of an earlier return, and exactly $j$ crossing times in $[0,T)$. A subdivision at a touch gives the same state and derivative. The state and period bounds include every desired root. This gives a definable set in the o-minimal structure of restricted analytic functions. See [the underlying finiteness argument](../../docs/chua-finite-census.md#2-why-the-number-of-windows-and-types-is-finite) and [Loi, *Some properties of o-minimal structures*, on cell decomposition](https://maths.anu.edu.au/files/CMAProc43_Loi1.pdf).

Cells are connected. Each incidence in step 2 gives a connected union. The union over a graph group is relatively closed in $S_j$, since a limit lies in the closure of one of finitely many cells. Its complement is relatively closed for the same reason. This proves both directions of the test. Section 1 handles phase. Inversion acts as an involution of the groups, and taking its orbits gives the components of the quotient. Since $J$ is locally constant this classifies the entire space without joins between different $j$.

One immediate consequence is **finite complexity throughout each layer**. On a fixed affine parameter line there are finitely many windows of this layer, with multiplicity bounded uniformly over all settings. There are finitely many possible peak counts and switching patterns there and on the whole layer. The stronger flight estimate gives $j\le K<34j$ for the number of maxima, with at most $2j$ actual switches and only exterior quadratic grazings possible. At fixed parameters the phase quotient is discrete. One can select one phase definably, for example the lexicographically least outward state. Uniform finiteness of definable fibers then gives the multiplicity bound. Apply the same definability to line cuts, separating their finitely many connected sheets. The [global infinity theorem](../chua-infinite-components/README.md) now implies that arbitrarily large $J$ occur.

**Stabilization.** For each fixed $j$ there exists $d_j>0$ such that for every $0<t<d_j$, restriction to $s\ge t$ preserves the entire component classification. Indeed choose a point in every cell and a witness in the meeting cell for every incidence. Take $d_j$ smaller than all their scores, or 1 for the empty set. Cutting a cylindrical cell in the **first** coordinate by $s\ge t$ leaves it connected when nonempty, by the recursive graph or interval description of a cell. Every incidence persists because the witness has score strictly greater than $t$. This proves stabilization simultaneously for all components at this $j$.

This construction uses exact restricted analytic sets. Cell decomposition is a mathematical finite representation. The [neutral boundary test](../chua-stopping/DECISION.md) supplies a stopping threshold under a checkable rank hypothesis. The exact decision route there has a conditional termination guarantee. There is no unconditional general termination proof here. The following second construction does not call an exact analytic decision oracle.

## 3. Finite interval graphs at specified precision

For rational $0<a<b\le1$ write $S_{\ge b}$ for the space of all strict roots of Section 1 with $s\ge b$, temporarily retaining repetitions. We construct a finite graph $G(a,b)$ with the following guarantees.

- Every root of $S_{\ge b}$ is covered. Every path in $S_{\ge b}$ maps to one graph group.
- Every group is realized by a connected union of certified root charts with $s>a$. A graph connection proves actual connection.

Here is a deliberately expensive reference construction. Use the closed region

$$
[-104,104]^3\times B\times[1/8,1/b].
$$

It includes all required roots by the [orbit bounds including contacts](../chua-contact/README.md#fixed-period-and-fixed-peak-count). At refinement level $k\ge4$ take $R=2^{-k}$, $r=R^2$, $h=R^3/16$. Use closed cubes of side $h$, clipping the last interval on each axis. Test every cube of center $c$.

**Discard** if interval evaluation excludes zero from any component of $F$ or from $\det(M-I)$, or gives an upper bound below $b$ for a term of $s$.

**Otherwise certify a chart.** Choose an axis as in Section 1. On a box of radius $R$ in $v$ and $r$ in $w$ around $c$, verify $f_i\ne0$, $s>a$, and, for a constant approximate inverse $C$ of $F_v(c)$,

$$
\|I-CF_v\|_\infty<1/2,\qquad
\|CF(c)\|_\infty<r/16,\qquad
\|CF(c)\|_\infty+r\|CF_w\|_\infty<R/2 .
$$

The implementation may check a larger outer box. Keep the free parameter base clipped to $B$. For each free point the map $v\mapsto v-CF$ contracts the closed dependent box into itself by these inequalities. It gives one solution there. The root at the free center, called the anchor, is within $r/8$ of $c$. The chart contains every actual root of its small cube. An accepted cube need not itself contain its anchor.

If any cube is neither discarded nor certified, refine and start again. On a successful level, join certified cubes whenever their closures touch, including corners. Each anchor lies in its neighbors' chart boxes since $h+r/8<r$. Uniqueness puts it on their root graphs. Conversely a path of score at least $b$ is covered by the finitely many certified closed cubes it meets. Their adjacency graph is connected by connectedness of the path. This proves the guarantees. A sweep on a **tile** gives the covering guarantee only for paths staying in the tile. The certified connecting charts can extend outside the tile within $B$.

### Why some level succeeds

Use the [rational Euler enclosures](../../research/chua_global/flow.py) from the [uniform first derivative bounds](../chua-contact/README.md#a-computable-first-derivative-through-every-contact) with $2^{4k}$ steps at the rational center. Add the input and final time errors. On this fixed compact time range the width of the residual enclosure on a small cube is $O(h+2^{-4k})=o(r)$. Indeed the state perturbation bound is linear in input radius and step size. The derivative enclosures on the outer boxes need only converge to zero in width, which follows from the cube-root modulus. The discrete states and variations can be propagated exactly as rationals. Outward rounding for the finitely many error expressions and matrix operations can use increasing precision, for example $12k+80$ bits. Exponential constants here depend on $b$.

If arbitrarily fine levels failed, a subsequence of failed centers would converge to a root with $s\ge b$ by the exclusion tests. It would have a usable axis and an invertible dependent Jacobian. Along that subsequence the approximate inverses for this axis stay bounded and converge to the true inverse. The residual at the center is $o(r)$ because the small cube survived exclusion. All chart tests must therefore pass, a contradiction. This is a termination proof with unbounded resources. It is not a feasible cost estimate for a full eight-dimensional sweep.

An anchor is computable by contraction. To decide its multiplicity only finitely many earlier times $T/m$, $2\le m\le15T/2$, need testing, with a rational upper bound for $T$ sufficient. A nonreturn has a strict residual test. For a return, isolate the shorter strict root at the same rational free coordinates of the anchor and put its $m$-fold traversal strictly inside the original chart by refinement. Uniqueness proves equality. Run both searches concurrently. This works even if the shorter root is itself a repetition. The largest successful $m$, or 1, gives the multiplicity. Likewise $J$ is computable on primitive anchors by transverse root isolation on the time circle, choosing a starting point off both planes. Discarding whole groups by multiplicity and $J$ is thus legitimate.

## 4. Recovering exact labels from successive graphs

Let $b_n=2^{-n}$ and $G_n=G(b_{n+1},b_n)$. Pass from a group in $G_n$ to the group in $G_{n+1}$ containing one of its anchors. This is well defined because the **entire** connected chart union of the first group has $s>b_{n+1}$. Refine an enclosure of the anchor until every grid cell meeting it is certified and these cells touch one another. This terminates since finitely many closed discarded cells miss the point. Ties on grid faces are harmless.

Every strict primitive root eventually enters. Two labels represent the same global layer **if and only if** their images agree at some common finite stage. One direction is chart gluing. In the other direction a connecting path has compact image with a strictly positive minimum score. At a sufficiently late stage it lies in the covered set. Phase circles have constant score. Equivalently, the global labels form the direct limit of these finite sets of groups.

For fixed $j$ even the **images** of the maps $G_n\to G_{n+1}$, restricted to primitive groups with $J=j$, eventually give precisely the finite classification of Section 2. Once $b_n<d_j$, each component meets $s\ge b_n$. Any two anchors in that component at stage $n$ lie in $s\ge b_{n+1}$ and are connected there by stabilization and definable path connectedness. Hence they map to one group. Taking images avoids counting stray low-score charts. There is no certified stopping rule from seeing a few consecutive equal counts.

### A quantitative answer for two computable roots

Define the best attainable minimum score

$$
B(A,C)=\sup_{\gamma:A\leadsto C}\ \min_{z\in\gamma}s(z),
$$

with value zero when no path exists. Use paths of strict primitive sinks. For the inversion quotient take the maximum for $C$ and $-C$. This is a **computable real number**, and the two roots are in the same layer exactly when it is positive.

To see computability, given $0<a<b\le1$ choose $a<c<b$. Refine endpoint scores until one is below $b$ or both are above $c$. The first case gives $B\le b$. In the second, locate both in $G(a,c)$ as above. Agreement gives $B>a$. Disagreement gives $B\le c$. Trisecting a current enclosure starting at $[0,1]$ therefore gives arbitrarily small error. Distinguishing exact zero from an arbitrarily small positive real is a separate issue. The [topological tests](../chua-separation/README.md) give many finite zero certificates.

### Width from the same construction

Restrict the parameter base to a fixed β scan and apply the graphs there, restricting the charts themselves to the scan throughout gluing. A tile with unrestricted charts would not suffice. For a specified primitive root take the lengths of the unions of the projected free β intervals in its successive groups. These are inner bounds for its window, increasing to its width. Indeed each old chart union is covered by the next group. Every compact subinterval of the window lifts to a compact connected family up to phase with positive minimum score. Hence the projections eventually contain that subinterval. This argument needs no monotone multiplier. In four parameters the same construction gives the lengths of projections of a whole component onto β, allowing the other parameters to move. These can be much larger than the individual scan widths. For a direct integral and the handling of overlaps see [the width formulas](../chua-global-width/README.md).

## 5. What was executed

[levels.py](../../research/chua_global/levels.py) implements the finite grid tests and graph construction. Its `solve` function describes the unbudgeted rational search. The command line runs a single level with a cell budget. A faster backend uses certified matrix exponentials and mixed slabs. A failed or budget-limited attempt makes no separation claim. The proofs above describe the interlevel maps and limiting algorithm, which are not part of this single-level driver.

[The example](../../research/chua_global/tile_demo.py) uses a very small tile around the K3 seed. At $k=94$ it glues three anchors, checks strict stability on their charts and excludes earlier returns for divisors 2 through 66. It does not supply an itinerary. The grid scale is intentionally tiny to demonstrate the proof with uncut flow enclosures. No full-box grid was run.

~~~sh
python research/chua_global/tile_demo.py > tile.json
python -m unittest discover -s research/chua_global
~~~

Compare [tile.json](tile.json) using Python 3.12 and python-flint 0.9.0. For a wider and faster analytic continuation of a specific orbit, use [flight equations](../../research/chua_layer_atlas/README.md).
