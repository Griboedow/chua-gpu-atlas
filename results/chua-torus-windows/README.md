# Verified Chua windows and initial states for 4 through 61 returns

[Choose a knot](../chua-torus/README.md) · [Window table](windows.json) · [Knot proof](../chua-torus-diagrams/README.md) · [All longer periods](../chua-torus-width/README.md) · [Reproduce](#reproduce)

For each integer $4\le N\le61$ the [table](windows.json) gives a pair of attracting cycles related by central inversion. Each least period contains $N$ upward crossings of $x=0$ and $5N$ maxima of $x$. The parameter interval belongs to the continued pair on the **classical line**

$$
\alpha=9,\qquad m_0=-8/7,\qquad m_1=-5/7,\qquad \gamma=0.
$$

We enclose both ends of the maximal open interval of strict attraction through the specified orbit. Other attractors can coexist at the same parameter. The [knot calculation](../chua-torus-diagrams/README.md) identifies the orbit through the recorded positive switch as $T(p,-q)$ with $p=\lfloor N/2\rfloor$ and $q=2\lceil N/2\rceil-1$. Negating all three coordinates gives $T(p,q)$. These knot types persist inside the window by continuation through embedded primitive cycles.

| $N$ | Maxima | Knot at the recorded switch | Width in $\beta$, rounded | Fewest decimal places for an interior $\beta$ |
|---:|---:|---|---:|---:|
| 13 | 65 | $T(6,-13)$ | $3.60117\cdot10^{-9}$ | 9 |
| 15 | 75 | $T(7,-15)$ | $4.12221\cdot10^{-10}$ | 9 |
| 35 | 175 | $T(17,-35)$ | $1.39744\cdot10^{-19}$ | 19 |
| 61 | 305 | $T(30,-61)$ | $6.75438\cdot10^{-32}$ | 31 |

## Initial states

For example, to obtain $T(17,35)$ choose $N=35$ and negate the recorded state. Use the following decimals exactly, including the sign of $x$.

~~~text
beta = 14.307915571685867848811545472287640408
x    = -1
y    = -0.11383476970855177031737930990306133126572110017601170
z    =  0.43768525980653956690788741054713631716010598868522958
~~~

Both $y$ and $z$ may vary independently by up to $10^{-27}$ at this exact $\beta$ and $x$. The solution converges to the cycle of period about $379.059014294$. There is **no binary64 number inside this window**. A simulation must retain sufficient precision in the parameter and control errors over the trajectory. The bound here is for the initial condition of the exact ODE.

The table separates three uses of a record.

- For an initial condition, enter `beta`, `x`, `y` and `z`. Each `state_radius` applies to both section coordinates $y,z$ at once, with $x=1$ exact. The same tolerance holds after reversing every state coordinate. The printed $y,z$ and `period` differ from the periodic values by less than $10^{-47}$.
- For parameter tolerance, every value from `center_beta` minus `center_radius` to `center_beta` plus `center_radius` lies strictly inside the window. This concerns the continued attracting cycle. The initial state above is certified at `beta` only.
- For a short parameter setting, `short_beta` uses the fewest possible decimal places, `min_places`. The entry `binary64_inside` tests whether the window contains any binary64 value. The [grid tests](../../research/chua_layer_atlas/window_index.py) check both possible extremes of the endpoint enclosures.

Entries in square brackets give interval enclosures, including rounding error. The `width` is formed before rounding either endpoint. At the lower and upper ends a transverse multiplier of the full return reaches $-1$ and $+1$, respectively. For $N=4$ the upper sign refers to the limiting child period. The [parent period](../chua-doubled/README.md) there is half as long.

## Which window contains a given parameter?

For this series a single number $\beta$ determines **at most one index**. Suppose $\beta$ belongs to the closure of a window in the series. Let $\beta_*$ and $-\lambda_*$ be the exact tangency parameter and unstable multiplier in the [uniform theorem](../chua-torus-width/README.md). Then

$$
r=22+\frac{\log(2.46621\cdot10^{-8}/|\beta-\beta_*|)}{\log\lambda_*},
\qquad \boxed{N=\max(4,\lfloor r+1/2\rfloor)} .
$$

Even $N$ lie on the side $\beta>\beta_*$ and odd $N$ on the side $\beta<\beta_*$. Thus all closed windows in this series are pairwise disjoint. The tangency parameter itself belongs to none of them.

**Rounding alone gives only a candidate.** A parameter between windows also rounds to an integer. The [lookup](../../research/chua_torus_windows/identify.py) compares the input against rigorous endpoint enclosures or an outer location bound. Try the setting for $N=35$ and then a truncated version.

~~~sh
python research/chua_torus_windows/identify.py 14.307915571685867848811545472287640408
python research/chua_torus_windows/identify.py 14.3079155716858678
~~~

The first answer is `strict` with 175 maxima and the two knots $T(17,\pm35)$. The second is `outside`. Both conclusions concern only this series. A `candidate` remains possible but has no proof of strict membership at the supplied value. Add `--solve` to request missing endpoint bounds by [interval shooting](../chua-torus-width/BASIN.md). Even with an enclosure a parameter too close to an endpoint can remain undecided.

**Proof.** The [interval checks](../../research/chua_torus_windows/test_torus_windows.py) substitute each whole closed window for $\beta$, including endpoint uncertainties. They give the claimed sign and $2.873<r<3.865$ for $N=4$, and $|r-N|<0.335$ for $5\le N\le61$. For $N\ge47$ write $\beta-\beta_*=c(-\lambda_*)^{22-N}$. The uniform theorem gives $2.46604\cdot10^{-8}<c<2.46638\cdot10^{-8}$. Cancelling the power gives

$$
|r-N|=\left|\frac{\log(2.46621\cdot10^{-8}/c)}{\log\lambda_*}\right|<0.000127 .
$$

**Near the tangency.** The implementation carries the [uncertainty of both constants](../../research/chua_torus_width/bounds.py). It uses the formula when the whole interval for $r$ rounds to one allowed index. Very near $\beta_*$ the subtraction can lose the sign or the rounding can be ambiguous. After excluding all finite rows through 61 the program can still give a guaranteed lower bound. If $D>0$ bounds $|\beta-\beta_*|$ from above, any remaining window must satisfy

$$
N>22+\frac{\log(2.46604\cdot10^{-8}/D)}{\log\lambda_*}.
$$

Rounding a lower enclosure of the right side down gives a finite range to exclude. For example, entering the full decimal center `BETA` from the bounds file returns `unresolved` with `excluded_through` at least 417. This excludes every $N$ through 417 without assuming that decimal center equals the exact tangency.

## Which windows can a double reach?

A binary64 parameter lies inside the strict window **exactly for $4\le N\le26$**. The largest such orbit has 130 voltage maxima. This statement concerns representable settings of $\beta$ alone. The accuracy required to follow an orbit in time can be higher.

| Significand precision | All $N$ admitting such a setting |
|---|---|
| 11 bits (binary16) | None |
| 24 bits (binary32) | $4$ through $9$ |
| 53 bits (binary64) | $4$ through $26$ |
| 64 bits (extended precision) | $4$ through $34$ |

Width alone cannot answer the question. With **20 places after the decimal point** one can reach $N=4$ through $38$, then $41$. Both $39$ and $40$ are missed, even though their windows are wider than number $41$. In fact $W_{N+1}<W_N$ for every $N\ge4$ except $N=5$. The finite interval comparisons give the single exception directly. The [uniform bounds](../chua-torus-width/README.md) give $W_{N+1}/W_N<0.337$ for $N\ge47$.

The [precision tests](../../research/chua_torus_windows/test_torus_windows.py) cover the infinite series. On $[8,16)$ a binary significand of $p$ bits gives the grid with spacing $2^{4-p}$. Up to $N=61$ multiply the two endpoint enclosures by the reciprocal grid spacing and check for a strictly interior integer using both the inner and outer bounds. For $62\le N\le76$ the uniform location enclosures exclude integers after scaling by either $2^{60}$ or $10^{20}$. For $N\ge77$ the same test works on the whole interval about $\beta_*$ with radius $2.46638\cdot10^{-8}\lambda_*^{-55}$. This covers both finest grids, hence all their coarser subgrids.

## Constructing a candidate

The [generator](../../research/chua_torus_windows/seeds.py) uses the S08 word $\mathrm{CRLRRR}(\mathrm{LR})^{N-3}$ as a label. For $4\le N\le11$ it starts with the existing [quadratic model and numerical lift](../../research/chua_word_prediction/lift.py). For $N\ge12$ it continues from $N-2$. It locates consecutive upward returns with close $y$ at their first outward switches and inserts two more copies of the intervening eight flights. Newton iteration then targets a transverse multiplier of $-1/2$. This gives a numerical candidate. The proof uses the resulting decimal $\beta$ exactly and verifies attraction independently of that target. The word does not prescribe the exact strand order. The [physical orders](../chua-torus-diagrams/README.md) can differ from the quadratic prediction.

## Certifying the marked orbit

The [verifier](../../research/chua_torus_windows/verify_torus.py) works with $m=8N$ flights. For flight $i=0,\ldots,m-1$, put $x_i=(-1)^{\lfloor i/4\rfloor}$. The unknowns are the switching coordinates $y_i,z_i$, duration $t_i$ and the common $\beta$. The vector field in a flight is $A_i(w-w_*)$ with

$$
A_i=\begin{pmatrix}-h&9&0\\1&-1&1\\0&-\beta&0\end{pmatrix},\qquad
w_*=(c,0,-c)^T.
$$

Use $(h,c)=(18/7,3x_i/2)$ on even flights and $(-9/7,0)$ on odd flights. A left eigenvector for a root $r$ of $(r+h)(r^2+r+\beta)-9r=0$ is $(1,\ell,q)$ where $\ell=r+h$ and $q=\ell/r$. Interval Newton encloses the real root in $(-4,-3.9)$ or $(2.1,2.3)$, respectively. Viète's formulas enclose the nonreal pair.

Write $B_j=x_j+\ell y_j+qz_j+c(q-1)$, using the same mode and equilibrium at both ends of the flight. Set $e=1$ if $\Re r<0$ and $e=-1$ otherwise. For $e=1$ take $(a,d)=(i,i+1)$ modulo $m$ and for $e=-1$ reverse them. The equation

$$
\exp(e r t_i) B_a-B_d=0
$$

propagates the mode in its decaying direction. The real mode and the real and imaginary parts of the complex mode give three real equations per flight. The modes span the state space, so these equations are equivalent to affine flight matching. We differentiate them including the $\beta$ dependence of the eigenvectors.

Append one scalar constraint fixing either $\beta$ or $T=t_{m-1}$, the last duration. The interval linear solver eliminates the durations and successively merges adjacent flight blocks, eliminating the shared two coordinates at each merge. The remaining system uses only $y_0,z_0,\beta$. Every pivot must exclude zero. Thus every real matrix in the tested interval system is nonsingular and the computed solution encloses all corresponding real solutions. Floating point comparisons for pivot selection and initial guesses do not enter the bounds.

For a proposed point $a$ and closed box $Y$ about it, let $F$ include the scalar constraint. We require the interval solution of $F'(Y)d=F(a)$ to give $a-d$ strictly inside $Y$. The matrix obtained by averaging $F'$ on the segment from $a$ to $z\in Y$ lies in $F'(Y)$. Calling this matrix $M(z)$, Brouwer's theorem applied to $z\mapsto a-M(z)^{-1}F(a)$ yields a zero, enclosed by $a-d$. Averaging on a segment between any two zeros proves uniqueness in $Y$.

At the exact decimal $\beta$, `marker` applies this test using a radius of $10^{-47}$. The [flight verifier](../../research/chua_layer_atlas/flight_bounds.py) isolates all turns of $x$, checks transverse first exits, and counts the maxima and crossings. All outward hits and their inverses are pairwise disjoint. Thus the closed trajectory has least period $\sum t_i$ and differs from its inverse. Each of the $2N$ flights between opposite switching planes needs at least one zero crossing. This exhausts the checked total, giving exactly one on each such flight.

For $4\le N\le11$ we reuse the [doubled](../chua-doubled/README.md) and [classical](../chua-classical/README.md) endpoint proofs indexed by the [design table](../chua-design/index.json). The routine `old_bounds` reruns the [switching coordinate proof](../../research/chua_word_prediction/enclose.py) at the same marker with radii $10^{-62}$ in the switching coordinates and $10^{-85}$ in $\beta$. Every modal switching enclosure lies strictly inside the corresponding uniqueness box. The two calculations use the same first exits, which identifies the trajectory at that exact $\beta$.

## From the marker to both endpoints

For $12\le N\le61$ we build a single chart in $T$. Take the exact marker $X_0$ enclosed above. On a rectangular tube $Y$ let $J(Y)$ be the interval Jacobian including the final row selecting $T$. Write $e_T$ for the final coordinate vector of the right hand side. For the proposed half-span $H$ we verify

$$
W=J(Y)^{-1} e_T,\qquad X_0+[-H,H]W\subset\operatorname{int} Y.
$$

The solve proves regularity and bounds the derivative of the branch. By integration the branch cannot reach the boundary of $Y$ over the specified duration interval. Compactness and the implicit function theorem extend it to both ends. The averaged Jacobian test gives uniqueness within $Y$ for each $T$. All physical checks hold on the entire tube for matching flights.

To detect a full-period multiplier $\sigma=\pm1$, multiply the variation of the final target $(y_0,z_0)$ in the last flight by $\sigma$. Leave the orbit equations unchanged. In the resulting Jacobian replace the $\beta$ column by its fixed midpoint at the marker and keep the last row selecting $T$. Call this matrix $B_\sigma$. The interval solver verifies its nonsingularity over $Y$. By the cofactor formula

$$
g_\sigma=(B_\sigma^{-1}e_T)_\beta
$$

vanishes exactly when the square subsystem of state and time columns is singular. Transversality allows elimination of the variations of the flight times. A nonzero kernel vector is then precisely a section variation mapped to $\sigma$ times itself by the full return. The same argument for $J$ gives $\beta'(T)=0$ exactly at a $+1$ multiplier.

The verifier bounds the derivative along the chart using

$$
g_\sigma'=-\left(B_\sigma^{-1}\, D B_\sigma[W]\, B_\sigma^{-1}e_T\right)_\beta,\qquad \sigma g_\sigma'<-1 .
$$

At a proposed duration the fixed-$T$ inclusion test above encloses the true solution in the chart and proves $|g_\sigma|<10^{-54}$. Both durations displaced by $\pm10^{-54}$ are inside the chart. The derivative bound proves a unique neutral point between them. The $\beta$ component of $W$ transfers this duration enclosure to the parameter.

The two events bracket the marker in duration. The $-1$ event is lower in $\beta$. The full return has trace $\tau$ and determinant $D=\exp(\sum_i t_i\operatorname{tr}A_i)$ by continuity of the field at switches and the unit tangential multiplier. The verified negative logarithm gives $0<D<1$. The remaining Schur inequalities $1+D-\sigma\tau>0$ hold strictly between the two events, since their sum is positive and each can vanish only at its own endpoint. On that open interval $\beta'(T)$ never vanishes. This proves the claimed maximal open window of strict attraction along the selected branch.

## Why the printed initial state converges

The [basin test](../../research/chua_torus_windows/basin.py) uses the same fixed $\beta$ and a closed tube of radius $h=10^{-8-\lfloor(24N+1)/100\rfloor}$ about every switching coordinate and duration. It repeats the checks of transverse first hits over this larger tube, using the individual flight endpoints as independent interval inputs. In particular the terminal switch may differ from the starting switch of a perturbed trajectory.

Write $E_i=\exp(A_it_i)$ and $v$ for the velocity at the target. Differentiating the event equation gives the time and section derivatives in the two free coordinates $a=(y,z)$,

$$
d_i=-E_{i,x a}/v_x,\qquad P_i=E_{i,a a}+v_a d_i .
$$

A mean value enclosure in the time coordinate bounds $E_i$ throughout the tube. Let $B_{k:j}=P_{k-1}\cdots P_j$ with empty product $I$, and use bars for products of fixed midpoint matrices. Choose a change of basis $S$ whose first row selects one coordinate and whose second row is four times the midpoint of the corresponding row of $\bar B_{m:0}$. Choose the row with the larger absolute off-diagonal entry. The inverse $C=S^{-1}$ is enclosed by interval arithmetic.

Using the induced infinity norm, the test proves for all prefixes

$$
\|B_{k:0} C\|_\infty<2,\qquad
\|d_k B_{k:0} C\|_\infty<2\quad(k<m)
$$

with the first bound also checked at $k=m$. Straight interval multiplication would lose the cancellation over long segments. Instead the proof uses the exact expansion

$$
B_{k:0}C=\bar B_{k:0}C+
\sum_{j<k}\bar B_{k:j+1}(P_j-\bar P_j)B_{j:0}C .
$$

In the sum the final factor is bounded entrywise by 2 by induction. At the full period the induced norm bound gives

$$
\|S B_{m:0}C\|_\infty
\le \|S\bar B_{m:0}C\|_\infty+
2\sum_{j<m}\|S\bar B_{m:j+1}(P_j-\bar P_j)\|_\infty<0.75 .
$$

Start from the periodic switch $a_*$ and vary the initial state on a line to any $a$ with $\|S(a-a_*)\|_\infty\le h/2$. The prefix bounds keep every switch and duration strictly within $h$ of its periodic value by integration. This rules out a first exit from the tube along the line. The first-hit and transversality checks continue the trajectory over all $m$ flights. The final bound makes the return a contraction of this section neighbourhood into itself. Its iterates converge to the marked switch, hence the intervening orbits converge to the periodic orbit. Finally the verifier checks that $\|S\|_\infty$ times the sum of `state_radius` and the largest coordinate rounding error is strictly below $h/2$.

## Joining the infinite family

For $47\le N\le61$ both this proof and the [uniform width theorem](../chua-torus-width/README.md) apply. The [overlap test](../../research/chua_torus_windows/tail.py) identifies the **same window** in both proofs by a section calculation. A check of the widths alone would not identify the orbit.

Take the upward crossing of $x=0$ immediately before the recorded switch as index 0. Isolate each crossing by strict opposite signs within a flight already known to contain just one crossing. Use the coordinates of the [saddle proof](../chua-torus-saddle/README.md) with $p(\beta)$ enclosed in its uniqueness box. If $a_i$ denotes the two physical coordinates at crossing $i$, set

$$
z_j=V^{-1}(a_{j-19}-p(\beta)),\qquad z_0=(X,v),\qquad z_{22}=(u_0,Y).
$$

Indices are cyclic. For each of the 15 markers the [computed enclosures](tail.json) and the remaining tests give

$$
\begin{aligned}
|\beta-\beta_0|&<5\cdot10^{-14},&
|X-a_0^{\rm saddle}|&<1.8\cdot10^{-17},&
|v|&<1.4\cdot10^{-13},\\
|X|&<5.147\cdot10^{-8},&
|Y|&<1.1\cdot10^{-11}.&
\end{aligned}
$$

Here $a_0^{\rm saddle}$ is the decimal excursion center of the saddle proof. At every $z_j=(u,s)$ with $22\le j\le N$ the test gives $|u|<5.6\cdot10^{-8}$ and $|s|<7\cdot10^{-11}$. Thus the first 22 returns form the prescribed excursion and the rest lie in the local passage domain. The orbit satisfies the uniform closure equations and strict Schur inequalities, so uniqueness at its normalized trace identifies it with the uniform branch. Each independently computed endpoint enclosure and width also lies inside the uniform prediction.

## Reproduce

From the repository root with Python 3.12 and assertions enabled, run

~~~sh
python -m pip install -r research/requirements/certificate.txt
export OPENBLAS_NUM_THREADS=1
python research/chua_torus_windows/seeds.py --orbits /tmp/torus-orbits --jobs 3
python research/chua_torus_windows/verify_torus.py --orbits /tmp/torus-orbits --jobs 3 > /tmp/windows.json
cmp /tmp/windows.json results/chua-torus-windows/windows.json
python research/chua_torus_windows/tail.py --orbits /tmp/torus-orbits --jobs 2 > /tmp/tail.json
cmp /tmp/tail.json results/chua-torus-windows/tail.json
python -m unittest discover -s research/chua_torus_windows
~~~

For one case add `--only 35` to the verification command. The generated numerical guesses can be discarded. The checks use real and complex ball arithmetic in Arb. This is a computer-assisted proof using interval arithmetic. The independent [knot verifier](../chua-torus-diagrams/README.md) takes the same generated orbits as input.
