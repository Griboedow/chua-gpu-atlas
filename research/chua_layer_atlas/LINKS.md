# A diagram directly from the Chua flow

The exact attracting daughter pairs in the [link search](../../docs/chua-link-search.md) have a common description. Each pair consists of **two zero-framed parallels of one knot**. For S01 the knot is the square knot. For S02 it is the connected sum of the two mirror torus knots of type (2,5). Each pair bounds an embedded annulus. This is a topological statement at the recorded parameter point. It does not assert a particular normal projection onto a parent orbit or continuation of an annulus along a parameter path.

## Reproduction

Run from the repository root with assertions enabled. The tested packages include python-flint 0.9.0, Regina 7.4.1 and Spherogram 2.4.1.

```sh
python -m pip install python-flint==0.9.0 regina==7.4.1 spherogram==2.4.1
python research/chua_layer_atlas/links.py --output /tmp/links.json
python research/chua_layer_atlas/links.py --all --output /tmp/links-all.json
```

The first run uses four configurations. The extended run adds 13 controls. The input files are the repository's existing shooting guesses. No polygon samples, polynomials, diagram files or knot names are used to construct a projection. The old format starts at x = 0. The converter rotates to the first outward switch and merges consecutive central flights. Floating-point guesses are refined and checked afresh.

| Configuration | Raw crossings | Joint Jones span in A | Split span | Result |
|---|---:|---:|---:|---|
| S02/S08 | 88 | 60 | 44 | Non-split |
| S01 daughters, amplitude 0.001 | 126 | 76 | 52 | Zero-framed parallels |
| S02 daughters, amplitude 0.001 | 182 | 124 | 84 | Zero-framed parallels |
| F1a, F1b, F2a, F2b | 132 | | | Four-component unlink |

The pairwise linking numbers vanish. For a split pair the Jones span must equal the sum of the two individual spans plus four, since the extra factor is $-A^2-A^{-2}$. The discrepancy proves non-splitness independently of the parallel test. The additional controls include S08 with S09, S10, S11 and both A06 partners, plus the nine asymmetric references with their inverses. A04 and A05 give split pairs of knotted components. The other controls reduce to unlinks. A diagram reduced to disjoint crossing-free circles also resolves all of its sublinks.

## Applying the method to new rows

With the atlas directory on the Python path, the following example reads one root.

```python
import json
from link_diagram import project, ribbon
from links import reduce_link

with open("/tmp/roots.json") as f:
    seeds = json.load(f)
r = next(row for row in seeds if row["id"] == "S01")
d = project([r])
print(d["pd"], reduce_link(d).jones())
```

Use `project([r1, r2], params, tilt=0)` for a joint diagram. Any positive number of distinct components is allowed. All must have the same beta string. Supply common parameters as a dictionary with alpha, m0, m1 and gamma, or the three entries alpha, m0, m1 in that order. Gamma must be zero. If parameters are omitted the function takes the rows' shared `params` field, defaulting to the classical transect. Prefer strings for exact parameters. Each row has alternating outer and central regions, states, positive flight times `t` and closure sign `inv`. The output contains 1-based PD labels, the number of isolated circles, an oriented linking matrix, component diagrams and the orbit verification records. Labels on each component increase cyclically in physical time. `ribbon(d)` checks for the specific doubled diagram below. Failure to find it is inconclusive.

## Why the crossing count works

The solver [enclose.py](../chua_word_prediction/enclose.py) checks existence, attraction, primitive period, section hits and validity of each affine flight. All outward hits at a given switch must be pairwise disjoint, including across components and across the inversion seam. Uniqueness for the Lipschitz flow then excludes a spatial coincidence of distinct points in the comparison. A single orbit returning to the same point early would repeat an outward hit.

Choose a real tilt $t$ and set $Z=z+t y$, $Y=-\dot Z/\beta$, keeping $x$ for depth. Write $B$ for the transformation to $(x,Y,Z)$ and $F,G,-\beta Y$ for the transformed velocities. We require positive determinant of $B$ and a positive lower bound on $J_{Gx}$ for the secant matrices

$$
J=B\begin{pmatrix}
-\alpha H&\alpha&0\\
1&-1&1\\
0&-\beta&0
\end{pmatrix} B^{-1}.
$$

Here $H$ ranges over the slopes of secants of the piecewise-linear voltage characteristic including the linear term. Bounding its absolute value by the larger of $|1+m_0|$ and $|1+m_1|$ suffices even across different regions. The default projection has $t=0$. S02 daughters use $t=1$ for the ribbon test.

Subdivide into cells where at least one projected coordinate is strictly monotone. Adjacent cells must share a monotone coordinate with matching direction. For each remaining pair, discard disjoint projected boxes or choose a common monotone coordinate $s$ on the two cells, subdividing further if needed. Let $w$ be the difference of the other projected coordinate at equal $s$. The continuous nonzero vector $D=(\Delta x,w)$ satisfies $D'=MD$ by subtraction and the chain rule. In the case $s=Y$, the first and second rows of $M$ are

$$
\frac{J_{F,(x,Z)}}{G_1}-\frac{F_2 J_{G,(x,Z)}}{G_1G_2},
\qquad
\frac{\beta Y J_{G,(x,Z)}}{G_1G_2}.
$$

For $s=Z$, each row indexed by $U=F,G$ is

$$
\left(-\frac{J_{Ux}}{\beta Y_1},
\frac{U_2-J_{UY}Y_2}{\beta Y_1Y_2}\right).
$$

The angle of $D$ has absolute derivative bounded by
$\max(|M_{21}|,|M_{12}|)+|M_{22}-M_{11}|/2$.
Multiply an interval upper bound by the common coordinate range and require a product below $3<\pi$. At any zero of $w$ the angular derivative equals $M_{21}$. Its sign is fixed on each open comparison interval after splitting at $Y=0$ when using $s=Y$. All endpoint residuals must exclude zero. Consequently two zeros are impossible. They would either differ in angle by at least $\pi$ or cross the same angle twice in the same direction with an opposite crossing in between.

A sign change thus detects exactly one intersection. The sign of $w$ at the upper endpoint and the sign of $M_{21}$ give the sign of $\Delta x$ at the crossing. In the oriented $(Y,Z)$ plane the determinant of the over and under tangents has sign $-\operatorname{sgn}Y$ since $J_{Gx}>0$. This fixes the PD crossing and contributes that sign to twice the linking number for distinct components.

All inverse times are bracketed by interval Newton contraction. A degree-26 polynomial around a cell midpoint uses the explicit remainder bound $\|v\|_\infty e^a a^{27}/27!$ with $v$ the centered state and $a=\|A\|_\infty/16$, used only within time distance $1/16$. Bisection separates all crossing visits along every flight before assembling the diagram. A failed bound, unresolved order, tangency or exhausted subdivision budget yields no certificate. Changing the tilt can help. The tests are sufficient and have no guarantee of termination with a diagram on every input.

## Checking the parallel description

The verifier aligns the two cyclic lists of visits and keeps a left and right lane relative to the flow. A half twist consumes one visit on each component at the same crossing. The left lane passes over exactly for positive sign. Then the lanes exchange sides. An ordinary doubled crossing consumes two visits on each lane, all over or all under and with a common sign. The four crossing identities are put into a two-by-two array with over lanes indexing rows and under lanes indexing columns, both in left-to-right order. For a positive crossing the over path sees left then right, and the under path sees right then left. Both orders reverse at a negative crossing.

The lists of ordered arrays reconstructed independently from above and below must agree exactly. Every visit is consumed and the lanes return to their starting assignment. Deleting the second component gives a planar core diagram with one crossing per array. Doubling that diagram and inserting the recorded half twists reconstructs the full oriented PD up to relabeling, including the cyclic orders at the crossings. This constructs an embedded ribbon with the given boundary. The even twist parity makes it an annulus. Its framing is the linking number of the two copies oriented along the core.

| Pair | Initial lane offsets, zero-based | Grids | Half twists at visit offsets |
|---|---|---:|---|
| S01 | 1, 64 | 30 | 28, 49, 60, 91, 112, 123 |
| S02 | 1, 92 | 44 | 28, 41, 78, 119, 132, 169 |

Both start with component one on the left. The trusted computation includes the interval arithmetic and the verification code, plus Regina for diagram moves and Jones arithmetic and the [knot recognizer](../chua_word_prediction/knots.py) for the individual names. This is a computer-assisted argument. A polynomial match alone does not classify an arbitrary link.
