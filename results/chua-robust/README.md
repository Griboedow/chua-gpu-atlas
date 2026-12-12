# How far can a Chua setting move and keep the same attracting knot?

[34 atlas examples](boxes.json) · [389 critical-word records](more.json) · [Interval verifier](../../research/chua_layer_atlas/robust.py) · [Original marker cards](../chua-layer-forecast/cards.json)

Nineteen atlas addresses also occur in the word table. Counting each setting once leaves **404 distinct β centers**. The β-only intervals around those centers are mutually disjoint. This counts validated settings, with no conclusion about how many connected stability regions contain them. A04 and the word `S08_CRLRRRLRLR` illustrate a shared center with opposite members. The conventional names are T(2,5) and T(2,-5).

For each record, the printed decimal `beta` defines the center

$$
p_0=(\beta_0,9,-8/7,-5/7),\qquad p=(\beta,\alpha,m_0,m_1),\qquad \gamma=0.
$$

Two independent interval calculations give **sufficient absolute tolerances** in the dimensionless equations.

- `radius` allows all four coordinates to change simultaneously and independently, with $\|p-p_0\|_\infty\le r$.
- `beta_radius` allows $|\beta-\beta_0|\le r_\beta$ with the other three coordinates fixed exactly. Use this larger tolerance only on that line.

At every setting in either closed set, the selected orbit continues as a locally attracting primitive cycle. It keeps its knot type, its inversion symmetry or distinct inverse partner, its number of strict $x$ maxima and its upward crossings of $x=0$ per full period. The period can change. A successful box gives a lower bound on the admissible range. The actual boundary can be much farther away.

| Example | Maxima | Upward crossings | Knot of selected member | Four coordinates | β alone |
|---|---:|---:|---|---:|---:|
| E05 | 7 | 1 | unknot | 1.30e-6 | 3.34e-5 |
| A04 | 25 | 5 | T(2,5) | 2.18e-8 | 5.45e-7 |
| P55 | 55 | 11 | unknot | 1.81e-10 | 5.07e-9 |
| S08, first [55-peak word](../chua-word-prediction/pair-55.csv) | 55 | 11 | unknot | 2.01e-14 | 3.74e-13 |
| S08, second 55-peak word | 55 | 11 | T(5,-11) | 1.50e-10 | 2.80e-9 |
| P75 | 75 | 15 | unknot | 5.35e-12 | 9.98e-11 |
| P85 | 85 | 17 | unknot | 4.88e-13 | 1.37e-11 |

For example, set $\beta=14.30768861$ for A04. The difference from its center $14.307688607423528768269227796661275846$ is below $2.58\times10^{-9}$. This leaves the full $2.18\times10^{-8}$ tolerance in **each** of the other coordinates, even if they all move in different directions. The guaranteed β-only span for the same design is $1.09\times10^{-6}$ around the full decimal center. Rounding can exhaust a narrower tolerance. Retain the strings in the JSON when testing membership.

**How many decimal places?** For ordinary rounding to nearest, choose the smallest integer $d\ge0$ with $0.5\times10^{-d}\le r$, using the relevant radius. This bounds the rounding error uniformly and allows for ties. For A04, eight places after the decimal point suffice in all four parameters together. Six suffice in β alone. A specific decimal may need fewer places if its distance from the center is checked directly. Binary floating-point conversion can introduce further error. Use decimal arithmetic for the final comparison.

Across all 423 records, rounding to 16 fractional decimal places suffices jointly, or 15 for β alone. For `S08_CRLLLLLLLL` and `E05_CRLLLLLLLL`, the nearest IEEE binary64 number to the β center falls outside the **joint** tolerance. It still lies inside the β-only interval, which assumes exact rational slopes. Leaving a certified box does not establish a loss of stability.

The records give `x,y,z` at a nominal switch as numerical trial coordinates. They describe the selected member at the center to numerical precision. Trajectories starting there at another setting need a separate basin check. The result is local and allows other attractors. It does not cover hardware errors outside the stated model, variation of $\gamma$, or a parameter changing during a trajectory.

## Run the checks

On Linux with Python 3.12, start at the repository root and leave assertions enabled.

```sh
cd research/chua_layer_atlas
export OPENBLAS_NUM_THREADS=1
python -m pip install -r ../chua_word_prediction/requirements.txt
g++ -std=c++17 -O3 -fPIC -shared ../chua_peak_search/count.cpp -o ../chua_peak_search/count.so
python seeds.py >/tmp/roots.json
python robust.py /tmp/roots.json --id A04 --replay ../../results/chua-robust/boxes.json
python robust.py /tmp/roots.json --jobs 2 --replay ../../results/chua-robust/boxes.json >/tmp/verified.json
python robust.py --words --jobs 2 --replay ../../results/chua-robust/more.json >/tmp/words.json
python -m unittest -v robust_test
```

[Seed reconstruction](../chua-layer-forecast/README.md#start-with-integer-input-only) supplies the atlas candidates. The `--words` route skips compilation and seed reconstruction. It lifts a chart and a critical word directly. For a fresh search, try `python robust.py --words --id S08_CRLLLRLL`. It also accepts multiple addresses. The default list covers all 387 rows in `predictions.csv` and both 55-peak cases in `pair-55.csv`. The archive comparison uses the [word experiment](../chua-word-prediction/) after solving. Discovery and naming have finite budgets. Failure of any check leaves that request undecided.

Omit `--replay` to search for radii. Floating-point estimates only guide this search. Replay takes the saved radii, recomputes both proofs and checks the identifying fields. The `joint` and `beta_only` objects report the fresh interval diagnostics. `period_range` encloses the full period over that parameter set. `cells` counts the time subdivisions used to check flights. A positive radius requires `image_ratio`, `contraction` and `opposite_seam` below one and `log_volume` below zero, along with all the orbit and anchor checks below.

## Why the whole box works

**Orbit equations.** The unknowns $u$ are the triples $(y_i,z_i,t_i)$ at successive switches, with fixed $x_i=\pm1$ and flight duration $t_i$. For homogeneous coordinates $X_i=(x_i,y_i,z_i,1)^T$ use the affine field $A_i X_i$. Its first row is $(-\alpha(1+m),\alpha,0,\alpha e(m_1-m_0))$ with $e=0,m=m_0$ in the center and $e=\pm1,m=m_1$ outside. The next rows are $(1,-1,1,0)$ and $(0,-\beta,0,0)$, and the last row vanishes. With $\pi$ dropping the last coordinate, the matching equations are

$$
F_i=\pi e^{t_i A_i}X_i-s_i\pi X_{i+1}=0.
$$

Indices are cyclic. All $s_i=1$ except the closing sign $s$, which is $1$ for direct closure and $-1$ for the inversion of a symmetric half orbit. In the latter case the full orbit includes the negated half.

**Existence and uniqueness in the shooting box.** Choose a fixed point matrix $C$ approximating $F_u(u_0,p_0)^{-1}$. Write $P$ for the requested parameter set, $d$ for the vector of its coordinate radii and $|\cdot|$ for entrywise upper bounds on absolute values. At the single shooting center $u_0$ enclose

$$
b=|CF(u_0,p_0)|+|CF_p(u_0,P)|d,
\qquad B=|I-CF_u(u_0,P)|.
$$

The first row of blocks in an augmented matrix exponential gives all parameter derivatives of $E=e^{t_0 A}$ at the fixed flight time. The diagonal blocks of the generator are $A$ and the off-diagonal blocks of its first row are $\partial_{p_j}A$. The mean value bound over $P$ encloses $E$ itself. At time $t_0+h$, the second-order Taylor approximation to $e^{hA}E$ has remainder bounded in infinity norm by $\|E\|_\infty e^a a^3/6$, $a=|h|\|A\|_\infty$.

For each flight, only three distinct second derivatives in the shooting variables can be nonzero. Pack $F_{yt},F_{zt},F_{tt}$ as columns of $Q$ over the whole trial box, using the time enclosure above. Write $R=|CQ|$ and concatenate, flight by flight,

$$
q(w,v)=(w_y v_t+w_t v_y,\ w_z v_t+w_t v_z,\ w_t v_t).
$$

For positive coordinate radii $w$ the verifier checks the componentwise inequalities

$$
b+Bw+\tfrac12 Rq(w,w)<w,
\qquad Bw+Rq(w,w)<w.
$$

The first puts $u-CF(u,p)$ strictly inside the box $|u-u_0|\le w$. The second makes this map a contraction in the weighted maximum norm. It also makes $CF_u$ invertible, hence both $C$ and $F_u$ are invertible. Every setting has a unique solution in this shooting box, continuous in the parameters.

**Physical orbit.** [The flight test](../../research/chua_layer_atlas/flight_bounds.py) checks positive durations, transverse hits, first exits and separation of the outward hits including their inverses. It isolates the simple extrema of the exact affine flights and counts sign changes between them. The full-period counts of turns and zero crossings divide by two to give maxima and upward returns respectively. This also establishes primitivity. Every use of an uncertain coefficient in the interval expressions encloses its full range, including independent changes of the three circuit coefficients.

**Stability.** [The marker check](../../research/chua_layer_atlas/validate.py) independently verifies a point with signed transverse multiplier $-s/2$ and the other multiplier strictly inside the unit disk. The verifier checks inclusion of that point in both the parameter and shooting boxes. Eliminating the time variations at the transverse hits identifies singularity of $F_u$ with a $+1$ multiplier of the signed return. Reversing only the final matching sign in the variations gives $J_-$, whose singularity would indicate a $-1$ multiplier. With a second point preconditioner $D$, the verifier finds positive $v$ satisfying

$$
|I-DJ_-(u_0,P)|v+|DQ|q(w,v)<v.
$$

This rules out the other real unit multiplier. The field is continuous across switches. The flow direction has multiplier one for the signed return, so Liouville's formula gives the absolute transverse determinant as $\exp(\sum_i t_i\operatorname{tr} A_i)$. The exponent is strictly negative. A complex pair cannot reach the unit circle either. By continuity the return stays attracting throughout $P$. For inversion closure the full return squares the signed half return.

**Knot.** After scaling time by the full period, these primitive regular curves vary continuously in $C^1$ along any segment from the marker. They remain embeddings by uniqueness of the flow and primitivity, so the knot is constant by [isotopy](../../docs/chua-finite-census.md#5-turning-a-verified-orbit-into-a-knot-or-link-diagram). At the marker the [polygon certificate](../../research/chua_layer_atlas/ISOTOPY.md) connects the continuous orbit to an integer polygon. `polygon_sha256` identifies that polygon before applying `sign`. A02, A04, E02 and E06 display the inverted member, using the mirror diagram. Conventional knot names come from separate diagram software on an exact integer projection. If a projection exceeds the simplification budget or leaves the name unresolved, the verifier tries another view. It drops neutral unknot summands from connected sums. The interval proof reaches the polygon, and the digest alone proves no inequalities.

**Close passages.** Equal fractions of flight time can give poorly aligned cells on two nearly coincident outer arcs. When the original mesh cannot exclude intersections, the verifier splits each long outer flight at $t-T$, choosing $T=6$ for $t>6$ and $T=3$ for $3<t\le6$. For a start $c+v$ and regional linear part $A$, the new junction is $c+\exp((t-T)A)v$. This is an exact subdivision of the same affine flow. Subdividing each piece equally now matches the remaining times to exit on arcs with common $T$. The [same homotopy tests](../../research/chua_layer_atlas/ISOTOPY.md) apply to all pairs of cells, with the [physical velocity comparison](../../research/chua_layer_atlas/FOX75.md#from-the-orbit-to-an-integer-polygon) enabled. In this archive all 15 cases requiring this fallback passed at 256 cells per piece.
