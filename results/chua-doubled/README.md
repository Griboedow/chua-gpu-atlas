# Widths of 21 doubled Chua itineraries

On the lossless classical line $\alpha=9$, $m_0=-8/7$, $m_1=-5/7$, the [endpoint table](classical.json) encloses the maximal open interval of strict attraction through each of 21 [design markers](../chua-design/words.json). For an even critical word of length $2l$ take the two halves and drop their first letters. This group consists of the words whose remaining strings agree. The word selects a candidate. The flight equations, derivative bounds and exact marker test establish the result.

The lower endpoint always has a transverse multiplier $-1$ of the full return. The upper endpoint has a multiplier $+1$ for the return over the **limiting child period**. What happens to the physical period there depends on the parity of $l$.

| Upper endpoint | Count | Example | Peaks in the window | Width, rounded |
|---|---:|---|---:|---:|
| Period halves, $l$ even | 9 | S08_CRLR | 10 | $1.5925308042\cdot10^{-3}$ |
| Central symmetry is restored, $l$ odd | 12 | S08_CRLLRL | 15 | $8.9494074508\cdot10^{-5}$ |

In the first row the **shorter** parent return has a multiplier $-1$. In the second the parent closes up to inversion in half the time and the full physical period persists. The interval calculation counts all maxima and upward crossings throughout each strict window. It concerns a continued orbit on this line. Other attracting branches and other intervals of a global connected component require separate checks.

## Which windows meet?

At each of the [18 links between design words](adjacency.json), the child's upper endpoint is **exactly** the parent's lower endpoint. The two open windows touch without overlapping. The common parameter carries a neutral orbit, so this adjacency by itself does not connect the strict sinks.

Three [additional windows](intermediate.json) supply the missing `CR` step between `C` and `CRLR` at each of the bases S08, S11 and E05. The [six extra links](intermediate-links.json) close the same chain for all three bases as $\beta$ decreases,

$$
\mathrm{C}\ \longrightarrow\ \mathrm{CR}\ \longrightarrow\
\mathrm{CRLR}\ \longrightarrow\ \mathrm{CRLRRRLR}.
$$

The first step breaks central symmetry. The next two double the physical period. For example, on S08 the `CR` window is approximately $(14.31034367805247,14.31727500754172)$. The three extra windows are outside the [538-record census and its 514 layers up to inversion](../chua-global/README.md). Their verification uses 72 more amplitude cells and 86 stability subintervals.

The [additional crossing tables](partners.json) also separate the three `CR` pairs globally in the four-parameter box. Their outward voltage words `LLLLRRRR`, `LLRR` and `LLLRRR` differ up to rotation and inversion and are absent from the asymmetric census. Symmetry separates them from every symmetric record. Each of these three words is preserved by inversion up to rotation, but inversion exchanges two unequal [crossing tables](../chua-partner/README.md#the-invariant). For example the S08 pair has counts 2 and 1 at entry $(0,3)$. Thus the three extra settings add three components up to inversion, or six counting both members of each pair separately.

**How equality is proved.** At $d=0$ the verifier encloses all parent section states and durations, with the original phase and sign. The [adjacency check](../../research/chua_doubled/adjacency.py) uses one of three uniqueness tests.

* For nine length-five parents, substitute these values into the [symmetric chart](../chua-symmetric/README.md) at the classical controls. They lie strictly inside the uniqueness box at their own duration on every possible containing cell.
* For nine parents of length one, three or four, use the same test on the corresponding [classical scan chart](../chua-classical/windows.json). In both chart tests the parent has signed multiplier $-1$ and the chart has exactly one such crossing. This identifies the lower boundary.
* The remaining six parents are themselves doubled words. Here both candidate roots solve the same projected matching equations including the minus-unit condition. On the coordinatewise hull of the two enclosures the verifier proves $\|I-CJ\|_\infty<1$ for their full Jacobian $J$ and a fixed approximate inverse $C$. The mean value bound forces equality of the two roots.

These tests identify a common orbit in addition to the parameter value. The shorter prefix of the child word is used only to select which parent to test.

## Predicting the child knot from the parent

Including the three extra `CR` settings, **15 symmetry-breaking steps preserve the knot and 9 period doublings give signed two-strand cables**. For each of the bases E05, S08 and S11 the following table applies to the member selected by the marker. Inversion takes the mirror and negates $q$. A cable $(2,q)$ makes two longitudinal turns and $q$ meridional turns in the zero-linking framing.

| Parent word | Child word | Physical period at birth | $q$ | Child knot |
|---|---|---|---:|---|
| `C`, `CRL`, `CRLLL`, `CRLLR` or `CRLRR` | Apply the [substitution below](#a-substitution-for-any-admissible-critical-word) | Unchanged | — | Unknot |
| `CR` | `CRLR` | Doubled | $-1$ | Unknot |
| `CRLL` | `CRLLLRLL` | Doubled | $-3$ | Left-handed trefoil |
| `CRLR` | `CRLRRRLR` | Doubled | $-3$ | Left-handed trefoil |

The [parent diagrams](unknots.json) cover 21 distinct parents. The [verifier](../../research/chua_doubled/unknots.py) uses the [interval isotopy](../../research/chua_layer_atlas/ISOTOPY.md) and [transport to the printed marker](../chua-extended-knots/README.md#which-polygon-represents-the-printed-setting) for each. All 21 exact integer diagrams simplify to one component with zero crossings in Regina. In particular E05, S08 and S11 are unknots. The remaining parents E05_CR, S08_CR and S11_CR inherit that type by the first row. The [nine cable calculations](cables.json) then predict the remaining child knots using only the flip geometry and its identified branch. The results agree with the independent [Jones polynomials](../chua-extended-knots/jones.json).

### Why the limiting parent is primitive

Suppose the recorded full parent period at the common endpoint were $m$ times a shorter primitive period, with $m>1$. Take the local section return $P$ of that shorter period. Transverse switches allow the same local maps at nearby parameters. Write $A=DP$ at the limiting fixed point. The recorded full return has derivative $A^m$.

* For a direct flip the eigenvalues of $A^m$ are $-1$ and $-D$ with $0<D<1$, where $D$ is the determinant of the full parent return. In particular $A$ has no eigenvalue whose $m$th power is one.
* At restoration of symmetry, the full parent return squares the signed half return. Its eigenvalues are $1$ and $D$ with $0<D<1$. Central inversion acts on the primitive orbit by a half-period translation, since it commutes with the flow, has order two and cannot fix a point of this nonconstant orbit. The recorded half-period also acts by inversion, forcing $m$ odd. The two real eigenspaces of $A^m$ are invariant under $A$, so its eigenvalues are real. The only possible $m$th root of unity is $1$.

Thus $I+A+\cdots+A^{m-1}$ is invertible in either case. In the exact identity

$$
P^m(x)-x=
\left[\sum_{j=0}^{m-1}\int_0^1
DP^j\big(x+u(P(x)-x)\big)\,du\right](P(x)-x)
$$

the bracket remains invertible nearby. Every nearby recorded parent would then close after one shorter turn. This contradicts primitivity on its strict side. Therefore $m=1$.

In the 15 symmetry-breaking steps the child approaches this embedded parent once. Normalize each physical period to one. The parametrized curves vary continuously in $C^1$ through the common endpoint by continuous dependence of the flow, continuity of the vector field at switches and convergence of the periods. Regular embedded circles sufficiently close in $C^1$ are isotopic by tubular projection. This proves equality of knot types, which persists along the entire strict child window by primitivity. Both inversion partners inherit the same unknot.

### The two-strand cable at a direct flip

For each of the nine direct flips the normalized child converges in $C^1$ to two traversals of the primitive parent $K$. In a thin tube about $K$ the projection of a sufficiently close child to parent phase is an orientation-preserving local homeomorphism of degree two. Indeed one can take smooth transverse disk directions close to the normal planes, so its derivative stays positive. The child is therefore a connected closed two-strand braid. Orient the normal disks by the flow tangent and the ambient $(x,y,z)$ orientation. Use a Seifert framing, meaning that a constant small displacement has linking number zero with $K$. For the two complex disk coordinates $z_1,z_2$, put

$$
q=\deg\left(\frac{(z_1-z_2)^2}{|z_1-z_2|^2}\right)
$$

over **one** circuit of $K$. The square removes the choice of strand. The strands interchange, so $q$ is odd. Subtract their midpoint continuously, rescale to a common small radius and deform the lifted difference angle to constant speed with total change $q\pi$. Each step keeps the two points in each disk distinct. This gives the $(2,q)$ cable. Over an unknot the cases $q=-1,-3$ give respectively the unknot and the left-handed trefoil.

**The parent alone determines the cable.** More generally, suppose a primitive parent with transverse switches has a simple multiplier $-1$ and a two-cycle of its local return coalesces with it. No assumption on the rate of coalescence is needed. Write $x,y$ for the two nearby section hits at common parameter $\beta$ and $P_\beta$ for the one-turn return. Then

$$
\left(\int_0^1 DP_\beta(x+u(y-x))\,du\right)
\frac{y-x}{\|y-x\|}=-\frac{y-x}{\|y-x\|}.
$$

The averaged derivative tends to the parent derivative. By compactness every limit of the unit separation lies in its one-dimensional $-1$ eigenspace. Up to exchanging the strands the unit separation therefore converges to a fixed unit eigenvector. Apply the same mean-value argument to the maps from the initial section to each transverse disk over one turn. Their derivatives are invertible and vary continuously with phase and parameter. This follows by transverse flight matching, including at a switch where the two vector fields agree and the terms from moving the switch cancel. Compactness makes the convergence uniform in phase. Dividing the disk separations by the **initial** separation length thus gives a nowhere-zero limiting field, the transported eigenvector, which negates after one circuit. Its squared direction has exactly the degree $q$ above. This predicts the knot of any such emerging two-cycle given the parent knot and its variational equation. It does not assert existence of a two-cycle.

In the nine calculations the [normalized difference](#a-regular-coordinate-at-the-upper-end) $V$ at $d=0$ supplies that eigenvector up to scale. On a flight with generator $A$, starting velocity $T_0$ and initial section variation $Y_0=(0,V_y,V_z)$, set

$$
T(h)=e^{Ah}T_0,\qquad Y(h)=e^{Ah}Y_0.
$$

At the same fractional flight time the duration variation adds a multiple of $T(h)$ to $Y(h)$. Thus $Y$ modulo the tangent matches across all switches and negates after one turn by the difference seam. It never vanishes in this quotient. Invertible flight propagation would carry a tangential variation to every section, where transversality forces the section variation to vanish. The matching equations would then force every duration variation to vanish, contradicting the normalization.

In a common transverse disk the strands are consequently $\pm a[Y]+o(|a|)$ uniformly in phase. Indeed $U$ and $\beta$ change by $O(a^2)$, the flight formulas are differentiable on the finitely many closed pieces, and correcting phase adds only a tangential first variation. At each seam the two one-sided quotient variations agree. The resulting separation has first-order size bounded below by a positive constant times $|a|$. Hence the first variation alone determines $q$. Centering also avoids the core for sufficiently small nonzero $a$, so the child links the limiting core with linking number $q$. The parent continued to the same nearby $\beta$ differs by $O(a^2)$ by the implicit function theorem at its direct flip and gives the same linking number. This last linking statement is local. The **knot type** persists throughout the strict child window.

### Computing the sign in a fixed framing

The [cable verifier](../../research/chua_doubled/cables.py) applies the orientation-preserving view $L(x,y,z)=(10x-3z,20y+3z,z)$ to the endpoint parent. In these coordinates use the blackboard framing given by $E=(-T_y,T_x,0)$ and $T\times E$, with $T$ now the transformed velocity. Let $W$ be its self-linking number. If $\omega$ counts half-turns of the variation in this frame over one turn, then

$$
\boxed{q=\omega+2W.}
$$

Indeed the frame turns $W$ full turns relative to the zero-linking frame. The blackboard push-off has linking number equal to the planar writhe. Each crossing produces two mixed crossings of the same sign under a sufficiently small planar normal displacement. The sign is that of the determinant of the projected overpass and underpass tangents in that order, with larger $z$ over smaller $z$.

For $W$ the verifier proves an isotopy of the **endpoint** orbit to a rounded polygon. In addition the hull of the projected velocities on each pair of successive cells excludes zero throughout the interpolation. This permits small smoothings at corners within a common open half-plane of projected velocities, preserving the blackboard framing. The [integer diagram](../../research/chua_word_prediction/polygon.py) thus yields the required writhe.

For $\omega$ propagate $N=T\times Y$ in the original coordinates by $N'=(\operatorname{tr}(A)I-A^\mathsf{T})N$. This removes all tangential terms. Transform $T$ by $L$ and $N$ by $L^{-\mathsf{T}}$, omitting the common positive determinant factor. In the transformed coordinates follow

$$
Z=N_z+i(T_yN_x-T_xN_y).
$$

These components are the dot products of the variation with $E$ and $T\times E$ up to a common positive scale. Normalizing the frame axes separately is a homotopy through positive scalings and preserves the half-turn count. Bisect each flight until every [interval exponential enclosure](../../research/chua_word_prediction/enclose.py) gives a rectangle for $Z$ avoiding zero. Its image lies in an open half-plane, so the principal argument of the endpoint ratio gives the exact angle increment up to interval rounding. Sum, divide by $\pi$ and require a unique enclosed integer, necessarily odd by antiperiodicity. All nine give $\omega=-1$. The three `CR` parents have $W=0$ and the six other direct parents have $W=-1$.

## A substitution for any admissible critical word

Use the [quadratic model's parity order](../../research/chua_word_prediction/quadratic_words.py) with $L<C<R$. Each preceding $R$ reverses order. For an admissible word $Cv$ including the one-letter word $C$, the doubled critical itinerary is

$$
\boxed{Cv\ \mapsto\ CvBv,\qquad
B=\begin{cases}R&\text{if the number of }R\text{ in }v\text{ is even},\\
L&\text{otherwise}.\end{cases}}
$$

To see why, put $P=vC$ and $Q=vB$, both of length $l$. Admissibility requires a critical-value word to strictly dominate every proper nonempty suffix. For $QP$ the comparison with the suffix $P$ forces the indicated $B$, and $Q$ then contains an odd number of $R$ symbols.

For sufficiency, any suffix starting within $P$ is smaller, using admissibility of $P$ for the shorter suffixes. Consider a shift by $0<j<l$. Put $k=l-j$. Compare the length-$k$ prefix of $Q$ with its length-$k$ suffix. Replacing the last $C$ of the corresponding suffix of $P$ by $B$ can preserve the original strict comparison or turn it into a tie, since $C$ lies between the two letters. In a tie, the matched prefix has odd parity. Indeed, just before its last letter the direction must make $B$ larger than $C$. Apply the same comparison at length $j$. Two ties are impossible because the length-$k$ prefix and the complementary length-$j$ suffix would then both have odd parity, while their concatenation $Q$ has odd parity. Hence after a first tie the final $j$ letters of $Q$ are strictly smaller than the initial $j$ letters of $P$ in the unprefixed order. The matched odd prefix reverses this comparison, as required.

The rule therefore constructs an admissible doubled word of the specified form at every symbolic period. Existence of a Chua branch and its exact parent are separate dynamical statements verified here on the listed cases.

## Replay

Install [the CPU certificate dependencies](../../requirements-certificate.txt) and run from the repository root with assertions enabled.

```sh
export OPENBLAS_NUM_THREADS=1
python research/chua_doubled/verify_doubled.py --jobs 4 > /tmp/doubled.json
diff -u results/chua-doubled/classical.json /tmp/doubled.json
python research/chua_doubled/verify_doubled.py --intermediate --jobs 3 > /tmp/intermediate.json
diff -u results/chua-doubled/intermediate.json /tmp/intermediate.json
python research/chua_doubled/partners.py | diff -u results/chua-doubled/partners.json -
python -m unittest discover -s research/chua_doubled
```

Use `--id S08_CRLLRL` for one window. The [verifier](../../research/chua_doubled/verify_doubled.py) covers 144 squared-amplitude cells and 510 subintervals for stability and first exits. It checks the marker at the exact published decimal $\beta$, including its initial section coordinates and phase. The [partner verifier](../../research/chua_doubled/partners.py) also uses the existing [voltage words](../chua-separation/words.json). A numerical solve initializes the calculation. All inequalities in the certificate use real or complex balls with outward rounding. This is a computer-assisted proof.

To repeat the equality tests, supply the already verified binary cells of the [symmetric charts](../chua-symmetric/README.md#replay-the-repeated-itineraries) and the [classical charts](../chua-classical/INTERVAL.md#how-to-verify-a-window). Here their directories are `/tmp/symfinal` and `/tmp/classline`.

```sh
python research/chua_doubled/adjacency.py --lines /tmp/classline --sheets /tmp/symfinal --jobs 4 > /tmp/links.json
diff -u results/chua-doubled/adjacency.json /tmp/links.json
python research/chua_doubled/adjacency.py --lines /tmp/classline --sheets /tmp/symfinal --jobs 4 --intermediate > /tmp/cr-links.json
diff -u results/chua-doubled/intermediate-links.json /tmp/cr-links.json
```

For the knot checks install the [polygon dependencies](../../research/chua_word_prediction/requirements.txt) and prepare the card seeds as in the [polygon replay](../chua-extended-knots/README.md#replay). The second verifier recomputes all nine direct flip endpoints and first variations.

```sh
python -m pip install -r research/chua_word_prediction/requirements.txt
g++ -std=c++17 -O3 -fPIC -shared research/chua_peak_search/count.cpp -o research/chua_peak_search/count.so
python research/chua_layer_atlas/seeds.py >/tmp/chua-roots.json
python research/chua_doubled/unknots.py --roots /tmp/chua-roots.json --full | diff -u results/chua-doubled/unknots.json -
python research/chua_doubled/cables.py --jobs 4 | diff -u results/chua-doubled/cables.json -
```

## A regular coordinate at the upper end

Use the [mean and difference construction](../chua-contrast/README.md#a-window-that-ends-by-period-halving) with a parent closing sign $s=(-1)^l$. Each half has $4l$ affine flights. Normalize the second half by multiplying the state coordinates by $s$ and leaving the durations unchanged. Let $a$ be half the difference of the two final durations. Write the two normalized lists of section ordinates and flight times as $U+aV$ and $U-aV$, with the last duration entry of $V$ fixed to one. Use $d=a^2$. The unknowns are $U,V,\beta$. A seam at the end of one half acts by $s$ on the mean state and by $-s$ on the difference.

The affine generator in a region with $h=9(1+m)$ has eigenvalues $r$ solving

$$
(r+h)(r^2+r+\beta)-9r=0.
$$

There is one real root and a nonreal conjugate pair. The row $(1,L,q)$ with $L=r+h$, $q=L/r$ is a left eigenvector. The modal coordinate relative to the regional equilibrium $(c,0,-c)$ is $x+Ly+qz+c(q-1)$. Match one real mode and both real components of one complex mode. Choose the forward direction for $\Re r<0$ and exchange endpoints otherwise, with $R=r$ or $R=-r$ respectively. This keeps $\Re R<0$. These three independent equations are equivalent to affine flight matching.

For the durations $t\pm a u$ put

$$
e^{R(t\pm a u)}=P\pm a Q,\quad X=(Ru)^2d,\qquad
P=e^{Rt}\sum_{k\ge0}\frac{X^k}{(2k)!},\quad
Q=e^{Rt}Ru\sum_{k\ge0}\frac{X^k}{(2k+1)!}.
$$

With initial modal values $z\pm a w$, the propagated mean and divided difference are $Pz+dQw$ and $Pw+Qz$. These expressions are analytic at $d=0$. The code verifies $|X|<0.01$ and sums through degree 15. For either sum and the derivative of the second sum in $X$, the omitted terms have total modulus below $2\cdot16\cdot0.01^{15}/32!$ by a geometric bound. For the three additional $\mathrm{CR}$ windows use $|X|<0.5$, degree 22 and the corresponding bound $2\cdot23\cdot0.5^{22}/46!$. For $P_d$ use $RuQ/2$. Implicit differentiation of the cubic supplies the parameter derivatives. At $d=0$ the difference equations are precisely the variational matching equations with seam sign $-s$. Their normalized nonzero solution gives the parent signed multiplier $-1$. The parent flight test also checks primitivity for its own closing sign.

## One strict branch from the lower endpoint to the parent

Start at the independently enclosed root of the full minus-unit equation by [projected shooting](../../research/chua_layer_atlas/contrast.py). Its squared amplitude $d_*>0$ is enclosed. For each cell from $d_*$ down to zero let $F(p,d)=0$ denote the mean and difference equations with the normalization, $p=(U,V,\beta)$. At an approximate center $p_0$ and the middle $d_0$ of a cell of radius $h_d$, let $C$ be an approximate inverse of $F_p$. For a box with radii $r_i$ use the weighted maximum norm with those weights. On the full cell and box put $A=I-CF_p$ and check

$$
\|A\|\le\rho<1,\qquad
|(CF(p_0,d_0))_i|+h_d |(CF_d)_i|+\sum_j|A_{ij}|r_j<r_i.
$$

The code can combine the first two terms by an interval sum. The map $p\mapsto p-CF$ has a unique fixed point there for each $d$. A point residual divided by $1-\rho$ encloses the root at either edge. Each shared root lies inside the next box. The original lower root and the exact design marker are checked in these charts with the same sign of $a$. To enclose $p'$ use $p'=-CF_d+Ap'$ and bound the residual of an approximate derivative by the same contraction estimate. In particular **$\beta_d<0$ everywhere**, so the width is $\beta(0)-\beta(d_*)$.

For $d>0$ the variable and equation transformations are invertible. Since $F_p$ is nonsingular and $\beta_d\ne0$, one can exchange $d$ and $\beta$ as the parameter. Hence the ordinary fixed-$\beta$ matching Jacobian is nonsingular. Transverse flights identify its kernel with the $+1$ eigenspace of the section return, excluding a hidden plus-unit crossing.

For the full return with trace $\tau$ and determinant $D$, check $0<D<1$ and the other Schur margin $M=1+\tau+D$. The verifier divides the range of $|a|$ into subintervals. On each, the mean value theorem applied from the enclosed center and the derivative bound on $p$ enclose the entire reconstructed orbit. Analytic flight tests check the intended first switches, simple extrema and all zero crossings. Whenever the enclosure of $M$ contains zero, the projected trace derivative and chain rule give $a\,dM/da<0$. Thus every possible zero as $d$ increases is a simple downward crossing. Since $d_*$ is a zero it is the only one. At $d=0$ the squared parent multiplier gives $+1$ and $M>0$.

The design marker is a primitive strict sink. Neither Schur margin vanishes inside, so strict attraction persists throughout. The number of traversals is locally constant among strict sinks, by local uniqueness for the primitive return and its iterates. This proves primitivity in the open interval even when the two halves become arbitrarily close. Both ends are neutral for the continued return. Continuation as a strict primitive sink cannot extend through either endpoint.

## How attraction disappears at coalescence

Write $\rho_f$ for the larger modulus of the transverse multipliers over the complete child period. On the strict side both boundaries here have **linear** leading behavior,

$$
1-\rho_f\sim c_-(\beta-\beta_-),\qquad
1-\rho_f\sim c_+(\beta_+-\beta),\qquad c_-,c_+>0
$$

at the lower and upper ends respectively. At the lower end this follows from the strict crossing test for $M$ and $\beta_d<0$.

At the upper end let $m$ be the number of real section and duration variables in one half. At fixed $\beta$ the $2m$ ordinary variables are $U\pm aV$, with one entry of $V$ fixed. The change from $(U,V_{\rm free},d)$ has absolute determinant proportional to $|a|^{m-2}$, since the free differences contribute $m-1$ factors of $a$ and $da/dd=1/(2a)$. The change to mean and divided-difference residuals contributes $|a|^{-m}$. The normalized fixed-parameter Jacobian in $(U,V_{\rm free},d)$ stays invertible through zero by the bordered solve and $\beta_d<0$. Hence the determinant in the original shooting variables is $d$ times a factor with a nonzero limit.

Eliminating flight durations at transverse switches and then eliminating intermediate section states relates this last determinant to $\det(I-DP)=1-\tau+D$ by another factor with a finite nonzero limit. Here $P$ is the full section return. Each time pivot is a nonzero crossing speed, and the changes to the three modal rows are invertible. Thus the plus-unit margin vanishes linearly in $d$, as does $\beta_+-\beta$. At either endpoint the other multiplier stays strictly inside the unit disk, so the corresponding Schur margin and $1-\rho_f$ differ by a factor with a positive finite limit.
