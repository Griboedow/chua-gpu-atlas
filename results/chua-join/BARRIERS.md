# Separating layers throughout the four-parameter box

**E09 and E12 belong to different layers.** Both cycles are symmetric. Each has three upward zero crossings, the same linking word $L^5R^5$ and the same knot polynomial. Nevertheless every strict sink reached from E12 in the [atlas box](../chua-global/README.md) has exactly eight outer visits per period. E09 has ten. Counting outer visits is useful here because the proof rules out every route from E12 to a switching tangency within its layer.

The [nine certificates](barriers.json) give **19 distinct separations** among the four groups below. Each pair of names in a row belongs to different layers, with the single exception of E05 and K7, which are [connected](README.md#close-decimal-settings).

| Same word and symmetry | Charts used | Distinct layers represented |
|---|---|---:|
| E08, E09, E12, K11, S01 | E08, E12, K11, S01 | 5 |
| E11, E13, K15, S02 | E11, E13, S02 | 4 |
| E01, K13 | E01 | 2 |
| E05, E10, K7 | E10 | 2 |

These counts describe the listed representatives. Other cycles with the same word may exist.

## An isolating chart

Work with a symmetric periodic orbit. In one signed half return record a list of outer signs, alternating outer and central flights. The unknowns $X$ consist of the two section coordinates and duration for each flight, followed by β. Impose three matching equations per flight, using central inversion at the seam. Fix a flight duration $T$ as the final equation.

For each chart take $s\in[-1,1]^4$ and set

$$
\begin{aligned}
\alpha&=9.0075+0.0075s_1,\\
h_0&=-1.285+0.015s_2,\qquad h_1=2.575+0.005s_3,\\
T&=c_0+c_1s_1+c_2s_2+c_3s_3+c_4s_4 .
\end{aligned}
$$

The one-based flight number and five exact decimal coefficients are in [barriers.json](barriers.json). For E12 use flight six with $T=1.45478-0.000455s_1+0.011565s_2+0.000325s_3+0.002s_4$. This moving interval follows the location of the narrow window as the three controls change.

The [verification](../../research/chua_join/barriers.py) proves the following statements.

1. There is a continuous solution $X(s)$ on the **entire closed cube**, with $14<\beta<14.7$. At each $s$ the solution is isolated and regular in the duration chart. Every flight is a transverse first exit.
2. On the faces $s_4=-1$ and $s_4=1$ the corresponding Schur margins $M_-$ and $M_+$ of the signed half return are strictly negative.
3. The starting design orbit lies on this graph. Every other orbit in its `separate` list is absent, including all cyclic starts.

**Why this excludes all paths.** The image of the graph in parameter, orbit and period space modulo time shift is compact. Its intersection with the space of primitive strict sinks is relatively closed. It is also relatively open. At any such point symmetry persists by local uniqueness of the attracting orbit and invariance under inversion. Its transverse switching hits continue in the same order. The duration of the selected hit pair varies continuously and $c_4\ne0$, so $s_4$ is recovered continuously. It lies strictly between −1 and 1 by the face test. The other three coordinates already cover their whole allowed ranges. Thus every nearby sink in the atlas has nearby chart coordinates and the matching equations force it onto the graph by local uniqueness. It follows that the entire connected component of the start lies in the graph.

The [width proof](WIDTHS.md) determines the entire stable subset of these nine charts. The separation test permits unstable orbits elsewhere in the graph. It does not require connectedness of its whole stable subset or monotone variation of the multiplier.

## How to verify a cell

Split each of the four normalized axes into the indicated number of equal parts. Within one cell let $\xi\in[-1,1]^4$ denote the local coordinates. Write $G(X,\xi)=0$ for the matching and duration equations. Use [modal matching](../chua-global-width/README.md#how-the-computer-assisted-proof-works) to propagate each mode in the contracting time direction. The real eigenvalue and the two real components of a complex pair give three independent scalar equations per flight. The last row is $t_i-T=0$.

Choose an affine predictor $P(\xi)=q+V\xi$ and a fixed approximate inverse $C$ of the central state Jacobian. Put $Y=C G(P,\xi)$ and $E=I-CG_X(P+\delta,\xi)$ for $|\delta|\le R$. Find positive componentwise radii $r<R$ satisfying

$$
|Y|+|E|r<r .
$$

All quantities here are interval bounds. The weighted maximum norm with weights $r$ proves contraction on the whole larger box at each $\xi$, and existence in the smaller box. The solution depends continuously on $\xi$ by the implicit function theorem. At each shared face an independently certified solution at its midpoint lies inside both larger boxes. The two sections agree on a closed set of the face. Regularity makes that set relatively open, so they agree on the entire connected face. Where several cells meet, adjacent incident cells are connected by such faces.

### Avoiding cancellation errors

[Quadratic Taylor models](../../research/chua_join/quadratic.py) retain all four linear and ten quadratic terms. Each value carries two extra intervals. One bounds the truncation error at $P$ and the other bounds the additional change under $\delta$. For products, accumulate degree three and higher terms and all terms involving a previous remainder into the first interval. For the second use the exact identity $\Delta(uv)=(\Delta u)(v+\Delta v)+u\Delta v$. Reciprocal, exponential and positive square root use Taylor remainders on the interval joining the center and the argument. For a complex exponential, the integral form of the remainder lies in the rectangular interval bound. Precondition **each coefficient** before taking absolute bounds. The residual uses the first error interval and the Jacobian uses both.

For the characteristic polynomial $p(r)=(r+h)(r^2+r+\beta)-\alpha r$, [tube.py](../../research/chua_join/tube.py) first encloses its real root $R$ by interval Newton. After one Taylor-model Newton iterate $u$, the exact correction to the second iterate is

$$
 R-\left(u-\frac{p(u)}{p'(u)}\right)
 =-\frac{(R-u)^2(R+2u+1+h)}{p'(u)} .
$$

Bound $R-u$ by $-p(u)/p'(\operatorname{hull}(u,R))$. The other roots follow from the sum and product identities. An extra perturbation of β changes each simple root by integrating $-(r+h)/p'(r)$ over the increment. These estimates also enclose the parameter-dependent left eigenvectors.

### Physical first exits

For each flight the voltage relative to its equilibrium is a real exponential plus a damped or growing sinusoid. Extract the real amplitude at the end where that exponential is largest by applying $(d/dt-\sigma)^2+\omega^2$, where $\sigma\pm i\omega$ are the complex eigenvalues. The voltage and velocity at either end determine the remaining two coefficients. Intersect the evaluations from both ends. Subdivide normalized time, bounding voltage from its midpoint value and the velocity interval. In cells touching a switching hit, the correct strict velocity sign and exclusion of the opposite plane suffice. Every other cell stays strictly in its prescribed region. The complete sequence of outer signs, including the inverted half, has no proper cyclic period in each of these nine charts. A shorter orbit would repeat the sign sequence.

### Proving the faces unstable

For $m=\pm1$ multiply the closing section variation by $m$ in the state matrix $A_m$ at fixed β. Eliminating flight times by transverse normal velocities gives singularity precisely at $M_m=1-m\operatorname{tr}P_s+\det P_s=0$ for the signed half-return derivative $P_s$. Border $A_m$ by the β column and duration row. The same weighted contraction test proves the bordered matrix $B_m$ invertible. Solve $B_m w=e_{\rm last}$, using a quadratic predictor and bounding its residual as above. The last entry $\det A_m/\det B_m$ excludes zero. Direct evaluation of the signed return at the center of the face cell gives $M_m<0$, which consequently holds throughout it. Face cells are joined to the interior charts by the same midpoint test.

### Identifying the records

Recompute the [fixed-decimal shooting enclosures](../chua-separation/README.md#replay) for each row. At the classical controls recover $s_4$ from the starting orbit's selected duration. Its complete interval vector lies inside the corresponding uniqueness box. For every other named row enumerate all rotations beginning at an outward switch, including the inverted half. A different sequence of signs or number of visits suffices. For each matching rotation and every cell the verifier finds disjoint bounds on at least one flight duration. This also distinguishes records when their outer signs match.

## Replay

From the repository root follow the [setup](../chua-separation/README.md#replay) through generation of `/tmp/chua-roots.json`. Leave Python assertions enabled. Start with E12 or replay all nine.

~~~sh
python research/chua_join/barriers.py --roots /tmp/chua-roots.json --id E12
python research/chua_join/barriers.py --roots /tmp/chua-roots.json --jobs 4 >/tmp/barriers.json
diff -u results/chua-join/barriers.json /tmp/barriers.json
~~~

The complete replay checks 1,032 interior cells, 264 terminal face cells and 2,972 joins. The `ratio` field bounds the largest weighted inclusion ratio for the chart and bordered systems. The `time_checks` field counts subintervals visited in first-exit verification.

## Repeated itineraries

The [repeated symmetric charts](../chua-symmetric/README.md) use the same compactness argument with two changes. Their long signed lists have a proper cyclic period, and the graph enclosures use [cubic predictors](../chua-symmetric/INTERVAL.md). The duration and period coordinates matter here.

**Retain the period as a coordinate of the lifted point.** The compact graph records the full time of traversal, twice the sum of the half-return durations. Intersect this image with the subspace of primitive strict sinks carrying their *least* periods. A graph point traversing a shorter orbit several times is absent from that subspace. This intersection remains relatively closed. Relative openness at each retained point follows by the same local argument as before. There is no assumption of primitivity on the unstable part of a repeated chart.

The [second verification stage](../../research/chua_join/repetitions.py) reads the freshly computed cube enclosures. Each local coordinate belongs to $[-1,1]$. Each component of the solution lies in a box of radius $d$ about the cubic predictor and is unique in the box of radius `tol`. At the center of a common face, inclusion of either smaller box in the opposite uniqueness box proves that the two solutions agree. If this test is inconclusive, a new interval Newton enclosure must fit in both uniqueness boxes. The agreement extends across the face by connectedness. The terminal face cells attach to the same graph by this test. Each whole terminal face is connected. Exclusion of the corresponding multiplier on every cell and a direct sign evaluation at one point of that face prove instability everywhere on it.

Check every flight on the interior mesh, which includes both terminal faces. Where the polynomial bound is too coarse, bisect the parameter cell and reevaluate the predictor for the unresolved flights with the original correction radius. The axis choice affects cost only. Binary64 coefficients and radii enter the interval evaluation as exact dyadic values. The reported `time_checks` sum the time subdivisions from successful flight tests.

Finally, for each record start with the enclosed cycle at its exact decimal β. Its normalized circuit controls are $(-1,-1/21,-5/7)$. Recover the fourth coordinate separately for every compatible cyclic start. For the chart's own start verify inclusion in the larger uniqueness box, with the specified phase. Verify the same inclusion after rotation for its [exact aliases](../chua-global/ALIASES.md), if any. For every other symmetric record with the same linking word, a compatible start must either fall outside the cube or differ from the enclosed solution in at least one coordinate in each candidate cell. The distance is compared with the certified correction radius at that start. This is stronger than comparing ranges of flight times across an entire cell, which often overlap on the repeated itineraries.
