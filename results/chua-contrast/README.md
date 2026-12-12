# Two 75-peak Chua windows differ by a factor of 6.69 × 10⁴⁹

Can you predict how accurately to set β just by counting voltage peaks? These two branches give a counterexample on the **same** section of Chua’s circuit, with $(\alpha,m_0,m_1,\gamma)=(9,-8/7,-5/7,0)$. Both have 75 local maxima of $x$ per least period throughout their stability intervals.

| Quantity | P75 | K75 |
|---|---:|---:|
| β at the reference marker, rounded | 14.30635031144204 | 14.28888974223956 |
| Least period at marker, rounded | 162.123859 | 194.194077 |
| Upward crossings of $x=0$ | 15 | 20 |
| Knot throughout the closed arc | Unknot | Knot determinant 475 |
| Return used in the test | 60 flights and inversion | 130 flights |
| β width, rounded | $4.39491658\times10^{-9}$ | $6.56964885\times10^{-59}$ |
| Full-period neutral multiplier at lower β | $+1$ | $-1$ |
| Full-period neutral multiplier at upper β | $+1$ | $+1$ |
| Just below the lower endpoint | Two attracting asymmetric 75-peak cycles | An attracting 150-peak cycle and its inverse |

The [interval results](contrast.json) give $6.6897\times10^{49}<W_{P75}/W_{K75}<6.6898\times10^{49}$. They cover the **whole open interval** of strict transverse stability between each pair of neutral events. The result is local to these two branches. Other cycles, including bifurcating descendants, may be stable elsewhere or at the same parameters.

**Keep the digits.** The rounded K75 value above misses its window. Both endpoints lie strictly between $8043929814836023/2^{49}$ and $8043929814836024/2^{49}$, adjacent IEEE binary64 numbers. To test a parameter inside the window, use the midpoint digits from the K75 marker in the JSON file with sufficient precision.

## Replay the interval calculation

From the repository root with the [numerical dependencies](../../research/chua_word_prediction/requirements.txt) installed, run

```sh
python research/chua_layer_atlas/contrast.py
```

[The verifier](../../research/chua_layer_atlas/contrast.py) starts from two approximate orbits. [P75](p75-seed.json) is a compact copy of the marker reconstructed by [seeds.py](../../research/chua_layer_atlas/seeds.py). [K75](../chua-peak-search/peaks.jsonl) is the row with `K=75`. Each seed gives a sign sequence, a first hit, β and rounded flight times in units of $10^{-4}$. The computation reads neither the [P75 endpoint table](../chua-layer-forecast/forecast.csv) nor the [K75 numerical continuation](../chua-layer-forecast/peak_windows.csv). Its assertions and Arb enclosures are part of the proof. This is a computer-assisted argument without formal proof-assistant verification.

The [lower endpoint classification](#what-is-born-at-the-lower-endpoint), [knot verification](../../research/chua_layer_atlas/FOX75.md) and [exceptional K10 window](#a-window-that-ends-by-period-halving) have their own replay commands.

## Why this proves a window

### The coordinate that labels stability

Use the [affine flights and switching sections](../../docs/chua-layer-forecast.md#the-rule). Write $s=+1$ for direct closure and $s=-1$ for a half-period followed by inversion. At each join the discrepancy $F_i$ compares the affine flight from $X_i$ with its target $V_i$, the next hit or $sX_0$ at the seam. The unknowns $u$ are the triples $(y_i,z_i,t_i)$.

Let $E_i=\exp(A_it_i)$ and $v_i=A_i(V_i-c_i)$. At closure a change of flight time removes the normal displacement. The section derivative $L_i$ is the $y,z$ block of $(I-v_i e_x^T/v_{i,x})E_i$. The return derivative is $P=sL_{N-1}\cdots L_0$. Write $\tau=\operatorname{tr}P$. By Liouville’s formula the section velocity ratios cancel up to the seam sign, giving

$$
D=\det P=s\exp\left(\sum_i t_i\operatorname{tr} A_i\right).
$$

For the interval Jacobian, the same formulas use the target fields and this exponential even off the closure equations. A block exponential with diagonal blocks $t_iA_i$ and upper block $t_i\partial_\beta A_i$ gives the derivative of $E_i$ in β. Optional changes of the two section coordinates are fixed within a box and cancel in the cyclic trace and its derivatives.

Solve $G=(F,\tau-q(1+D))=0$ for $(u,\beta)$ over $-1\le q\le1$. In every box $|D|<1$. The two remaining Schur inequalities become $(1+D)(1\pm q)>0$. Thus the open arc is strictly attracting and the signed return has a multiplier $-1$ or $+1$ at the corresponding end. For P75 the full-period multipliers are the squares of the signed half-return multipliers.

### Connecting all parameter values

For each closed cell $Q$ of the q grid, center $p$ and positive radii $r$, let $X=p+[-r,r]$ and $J=\partial_{(u,\beta)}G$. Use a fixed midpoint approximate inverse $C$. The verified bounds in the maximum norm weighted by $r$ are

$$
\rho=\left\|I-CJ(X,Q)\right\|_r<1,\qquad
\eta=\left\|CG(p,Q)+(I-CJ(X,Q))[-r,r]\right\|_r<1.
$$

The code bounds each row of the first operator using its image of the centered radius box. For the second bound it uses the affine dependence on $q$ after multiplying by $C$, and adds componentwise absolute upper bounds. Both $J$ and $C$ are invertible. The map $x\mapsto x-CG(x,q)$ is a contraction of $X$ into its interior for each $q\in Q$. The unique root there varies smoothly. Its weighted distance from a proposal $a\in X$ is at most $\|CG(a,q)\|_r/(1-\rho)$. At a shared grid boundary this smaller enclosure must lie in the next box. Uniqueness joins adjacent solutions. The reference multiplier $\lambda=-s/2$ occurs because $(\lambda+D/\lambda)/(1+D)$ maps a whole marker cell strictly inside itself along this graph.

[Flight checks](../../research/chua_layer_atlas/flight_bounds.py) verify positive times, transverse first exits, simple extrema, zero crossings and distinct outward hits including inverses. This proves primitivity and fixes both counts along the graph.

### Why there is no hidden turn in β

Cramer’s rule gives $\beta'=(1+D)\det(F_u)/\det J$. Eliminating the time variations extracts a factor $v_{i,x}$ from each flight. Eliminating the section variables in succession leaves $I-P$ up to sign. Since $\det(I-P)=(1+D)(1-q)$,

$$
|\beta'(q)|=(1-q)\,\psi(q),\qquad
\psi(q)=\frac{(1+D)^2\prod_i |v_{i,x}|}{|\det J|}>0.
$$

Consequently β is strictly monotone up to $q=1$, where its second derivative is nonzero. Here both slopes at zero are positive. Continuation locally beyond either end violates a Schur inequality. This proves a fold at $q=1$ and the specified spectral event at $q=-1$. The cubic calculation below resolves the branches born at the latter.

## Predicting the width from inside

The width is the integral of $(1-q)\psi(q)$ over $[-1,1]$. Replacing $\psi(q)$ by $\psi(0)$ gives $2|\beta'(0)|$. The verifier encloses the derivative by solving $Jw=(0,\ldots,0,1+D)^T$ at zero, using the contraction bound on the preconditioned linear residual. The measured ratios of width to this estimate are $1.00004642812506$ for P75 and within $3\times10^{-29}$ of one for K75.

For K75 a **single box** covers the entire arc. This also gives an error bound before comparing endpoints. Every eigenvalue of $CJ$ lies within $\rho$ of one. In dimension $n$ the ratio of any two values of $|\det J|$ is therefore at most $((1+\rho)/(1-\rho))^n$. Multiply this bound by the ratios of upper to lower magnitudes of each switch velocity and the squared ratio for $1+D$. The switch speeds are $9|y_i+x_i/7|$ with $x_i=\pm1$. The product minus one bounds the relative variation of $\psi$ between **any two** points. For K75 it is below $1.37\times10^{-19}$. The same relative bound holds for the width divided by $2\psi(q_*)$ at any interior point $q_*$.

## Why the knots persist

[The polygon verification](../../research/chua_layer_atlas/fox75.py) and the continuation identify the same branches. The comparisons use **every coordinate** of the shooting vector and β.

* For P75 the two reconstructed seeds differ by less than $10^{-50}$. The normalized marker is within $10^{-31}$ of the polygon seed. The continuation cell for its multiplier contains the entire box of radius $10^{-20}$ around the continuation seed. The marker thus belongs to this graph by uniqueness at its $q$.
* For K75 the seeds differ by less than $10^{-100}$. The continuation marker is within $10^{-43}$ of its seed. The polygon proof uses a unique multiplier root in a box of radius $10^{-42}$, with center less than $10^{-44}$ from its seed. The continuation marker belongs to this box.

Time rescaling to one turn gives a continuous family of regular embedded curves. Uniqueness of the flow and primitivity prevent self-intersections. The field is continuous across the transverse switches, so the family is continuous in the $C^1$ topology. Extending the isotopy preserves knot type, including at the neutral endpoints. The [unknot and the knot with determinant 475](../../research/chua_layer_atlas/FOX75.md) therefore stay distinct across their respective windows.

## A window that ends by period halving

On the same β section the K10 branch has ten peaks and two upward returns between $14.35176745693618\ldots$ and $14.35234042771030\ldots$. The width is $0.000572970774126678\ldots$. At the upper end its two halves coincide. The parent cycle then has **five peaks, one upward return and half the limiting period**. In [k10.json](k10.json) the upper `period` is the parent’s least period, `doubled_period_limit` is the limit along K10, and `q=1` refers to traversing the parent twice. The single parent return has $q=-1$.

Replay [the verification](../../research/chua_layer_atlas/contrast_flip.py) from the repository root with

```sh
python research/chua_layer_atlas/contrast_flip.py
```

The ordinary calculation uses 176 cells from $q=-1$ to $q=0$. The doubled word repeats `+--+`. For the rest of the window write its two lists of eight flight triples as $u+aw$ and $u-aw$. Define $a$ as half the difference of the corresponding last flight times, so the last component of $w$ equals one. The chart uses $d=a^2$ and the negative choice of $a$ at the join. A further 76 cells cover $0\le d\le d_0$, where $d_0$ comes from the same enclosed zero-trace root.

Take the mean of the two shooting residuals and their difference divided by $2a$. At the seam the difference changes sign. Both equations extend analytically through $d=0$. For a flight with times $t\pm ar$ the verifier uses

$$
e^{A(t+ar)}=e^{At}\left(T(R)+arA W(R)\right),\quad
R=d(rA)^2,\quad
T(R)=\sum_{k\ge0}\frac{R^k}{(2k)!},\quad
W(R)=\sum_{k\ge0}\frac{R^k}{(2k+1)!}.
$$

The same formula with the augmented matrix for β differentiation has $\|R\|_\infty<0.01$. For $T,W$ and the derivative series $W'$ the tails from $k=16$ are bounded by twice $16(0.01)^{15}/32!$. The weighted contraction test now bounds the change in the center residual using the interval derivative in $d$. Solving the differentiated system with the same contraction bound gives $d\beta/dd<-1$ everywhere. Flight checks in the last cell use a common box for each pair of corresponding flights. The four outward hits of a half are separated even there. For $d>0$ the two halves cannot coincide because the last flight times differ.

For $d>0$ the change of variables and the transformation of residuals are invertible after eliminating the normalization of $w$. The regular graph in $d$ and nonzero β slope therefore imply that the original fixed-β shooting Jacobian is invertible. Hence $1-\tau+D$ cannot vanish and stays positive from the join. Direct interval evaluation gives $1+\tau+D>1/2$ and $|D|<1$ throughout this second arc.

At $d=0$ the mean equation closes the parent. The difference equation is its variational equation with an antiperiodic endpoint. The normalization excludes the zero vector, proving a parent multiplier $-1$. The derivative of the parent margin $1+\tau+D$ along the parent branch is $824.846663664\ldots$ with respect to β. As β decreases, the parent loses stability and the attracting doubled branch emerges with nonzero slope in squared amplitude. This proves a local supercritical period doubling.

## What is born at the lower endpoint?

When β decreases just through the lower endpoint, **P75 breaks inversion symmetry**. Two attracting cycles are exchanged by inversion, each with 75 peaks per least period. **K75 undergoes period doubling**. An attracting 150-peak cycle appears near K75 and a separate one near its inverse. Each retains the doubled itinerary locally. These are local results with no estimate of the length of the new windows.

The [interval coefficients](birth.json) use the signed margin $M=1+\tau+D$ on the parent. Let $a$ be half the difference between the last flight times of successive signed returns. The new branch has $\beta=\beta_*+c a^2+O(a^4)$. Coefficients depend on this choice of amplitude.

| Orbit | $dM/d\beta$ at the crossing, rounded | $c$, rounded |
|---|---:|---:|
| P75 | $2.275144793\times10^8$ | $-5.434460834$ |
| K75 | $1.522151371\times10^{58}$ | $-4.542816817\times10^{25}$ |

Replay the [cubic calculation](../../research/chua_layer_atlas/contrast_birth.py) and [small regressions](../../research/chua_layer_atlas/contrast_test.py) with

```sh
cd research/chua_layer_atlas
python contrast_birth.py
python -m unittest contrast_test
```

### Computing the coefficient at any regular signed flip

Recompute the first cell and the enclosed root at $q=-1$. Write $A=F_u$ and let $B$ be the same matrix with the seam sign reversed. The signed return has the simple eigenvalue $-1$ and the other multiplier $-D$ strictly inside the unit circle. Eliminating flight times shows that $A$ is invertible and $B$ has nullity one. The verifier solves bordered systems for right and left null vectors $v,\ell$ of $B$, normalizing the last flight-time component of $v$ and the first component of $\ell$ to one. The selected components must be nonzero.

Use two consecutive copies of the parent word, transforming the second copy by $s$. In these coordinates the two lists of triples are $u\pm av$ to first order. The mean shooting equations are even in $a$ and the difference equations are odd. At the endpoint the derivative in the mean variables is $A$ and the derivative in the alternating variables is $B$. The implicit function theorem solves the mean equations and all but the first difference equation for the mean and the complementary alternating variables. The first equation remaining, with the half-difference convention, has the form $g(a,\beta)=aR(\beta,a^2)$.

For flight $i$ write $f=X_i-c_i$, $E=e^{A_i t_i}$, $w=(0,v_{y_i},v_{z_i})^T$ and $L=A_i v_{t_i}$. The first three coefficients in the expansion of $Ee^{aL}(f+aw)$ are

$$
p_1=E(w+Lf),\qquad p_2=LE(w+Lf/2),\qquad p_3=L^2E(w/2+Lf/6).
$$

Stack these coefficients over flights. With $d=a^2$, the two mean responses are $u_\beta=-A^{-1}F_\beta$ and $u_d=-A^{-1}p_2$. Differentiating the difference equations and projecting by $\ell$ eliminates corrections in the range of $B$, so at the endpoint

$$
R_\beta=\ell^T(\partial_\beta p_1+\partial_u p_1\,u_\beta),\qquad
R_d=\ell^T(p_3+\partial_u p_1\,u_d),\qquad
c=-R_d/R_\beta.
$$

The partial derivatives here hold $v$ fixed. The target terms are linear and contribute no second or third derivative. Both scalar derivatives are enclosed away from zero. The same calculation at the K10 parent agrees with the independently differentiated mean and difference equations.

### Why these branches attract

At fixed β the determinant of the twice-iterated shooting Jacobian is a continuous nonzero factor times $g_a$, by elimination of the solved variables. Eliminating flight times also makes it a nonzero factor times the plus-unit Schur margin of the twice-iterated return. On the parent at $\beta(d)$, $g_a=R(\beta(d),0)=-dR_d+O(d^2)$. On the emerging branch $g_a=2dR_d+O(d^2)$. Thus the margins have opposite signs for sufficiently small positive $d$. Here $c<0$ and $M_\beta>0$, so the parent has a multiplier below $-1$ and its square exceeds one. The new branch has positive plus-unit margin. The other Schur inequalities remain strict by continuity from multipliers $1,D^2$. Both events are supercritical.

The two signs of $a$ exchange the copies. For $s=+1$ this changes only the phase. For $s=-1$ it also inverts the physical orbit. Distinct outward hits of the parent stay separated, and equal corresponding hits would force equal last flight times. This proves the claimed primitivity and distinguishes the symmetry partners. The transverse crossings and simple extrema persist under these local continuations.
