# How many layers survive a prescribed attraction margin?

An attracting cycle can persist while its period grows without bound. To ask how well it attracts **per period**, keep the three Schur inequalities separate from any time cutoff.

| Question | Answer in this note |
|---|---|
| How many distinct layers can have a witness with a given margin? | [At most exponentially many](#counting-layers-at-a-prescribed-margin) in the outward count, even for an exponentially shrinking margin. |
| Can a finite computation find witnesses in all such layers? | [A rational sweep](#a-finite-cover-with-an-explicit-cost) suffices. Its cost bound is very large. |
| Can we count connected components at finite resolution exactly? | [Yes, with a threshold chosen in a prescribed band](#exact-components-with-a-threshold-in-a-prescribed-band). The construction handles contacts. |
| How much of a known window meets a target multiplier bound? | [A formula for every member from 47 returns onward](#choosing-the-attraction-rate) of the alternating torus family, with a calculator for interior settings. |

The first three answers apply to the lossless atlas box throughout this note. The last is a separate, much sharper estimate for a particular infinite family. The proofs use the existing interval certificates for this circuit. The full-box searches below are mathematical algorithms. The calculator at the end has been run.

## Counting layers at a prescribed margin

Use the [continuous Chua field](../chua-contact/README.md#equations-and-scope) $f$, its flow $\Phi$ and the box

$$
p=(\alpha,\beta,h_0,h_1)\in B=[9,9.015]\times[14,14.7]\times[-1.30,-1.27]\times[2.57,2.58].
$$

Write

$$
F=\Phi_T(X,p)-X,\quad M=D_X\Phi_T(X,p),\quad
\tau=\operatorname{tr}M-1,\quad D=\det M,\qquad
m=\min\{1-D,1+\tau+D,1-\tau+D\}.
$$

At a nonstationary periodic point the phase multiplier is one. Thus $\tau,D$ are the transverse trace and determinant, and $m>0$ means both transverse multipliers have modulus below one. This is a dimensionless margin over the full traversal. The [global score](../chua-global/CLASSIFICATION.md#1-the-objects) is $\min(m,1/T)$.

Fix an integer $Q\ge1$ and $0<\delta\le1$. Let $J$ count outward passages through $|x|=1-h_0/h_1$ in the least period. Count a [global layer](../chua-global/CLASSIFICATION.md) if it contains **at least one** primitive cycle with

$$
J\le Q,\qquad m\ge\delta .
$$

Write $L_\delta(Q)$ for this number, keeping inverse partners separate when they lie in distinct components. We count components of the whole strict set that meet these tests. Cutting out low margins first can split a component.

**Theorem.** Over a coordinate rectangle inside $B$ with $k$ varying controls, $0\le k\le4$, take components relative to that rectangle. The same result for $k=1$ holds on any affine segment in $B$. Then

$$
\boxed{L_\delta(Q)\le 2^{10^6Q}\delta^{-(6+4k)}.}
$$

At fixed settings this bounds the number of cycles up to phase with exponent 6 in $1/\delta$. On a line the exponent is 10 and on the entire box it is 22. In particular **any** choice $\delta\ge e^{-cQ}$ with fixed $c$ gives $L_\delta(Q)\le\exp(O(Q))$.

Every witness continues on the full parameter neighborhood of max-norm radius

$$
\boxed{r=2^{-40-168000Q}\delta^4}
$$

intersected with $B$, keeping $m>\delta/2$, the least period convention and the same outward word. Thus the attracting window through it on any affine segment of max-norm length $\ell$ has width at least $\min(r,\ell)$ in this metric, including a witness at an endpoint. This is a worst-case lower bound. It is far too small for setting a circuit.

### Uniform estimates

All vector norms are max norms and matrix norms are induced. We give explicit constants so that the exponential order follows without assuming a lower bound on diode crossing speeds. Use

$$
E=2^{1400Q},\quad H=E^{10},\quad R_0=104E,\quad
G=E(1+120Q R_0)<E^3 .
$$

Work on $\|X\|\le104$, $p\in B$, $0\le T\le60Q$. For two inputs $(X,p,T)$ at distance $d\le1$,

$$
\|DF\|\le H,\qquad
\max\{\|\Delta DF\|,|\Delta m|,\|\Delta f(X,p)\|\}
\le H d^{1/3}.
$$

Indeed $E>e^{900Q}$. The [flow estimates through contacts](../chua-contact/README.md#a-computable-first-derivative-through-every-contact) bound the state by $R_0$, the initial state derivative by $E$ and the combined state and parameter derivative by $G$. At fixed time the variation of the latter is bounded by

$$
E\left(240Q Gd+90G\cdot360Q(Gd)^{1/3}\right).
$$

The time change adds at most $(15G+2R_0)d$. The final time column changes by at most $(15G+2R_0+225R_0)d$. Their sum is below $E^6 d^{1/3}$ for $d>0$. On matrices of norm at most $E$, determinant and trace have Lipschitz constants at most $18E^2$ and 3 by expansion. This proves the claimed bound for the minimum as well. The field at the input has Lipschitz bound $15+208$.

We will also use rational forward Euler for the state and initial state derivative, with the time column evaluated as the field at the final Euler state. With step $a\le1$ the errors in $F$ and in the combined initial state and time columns of $DF$ are each at most $H a^{1/3}$. In detail, use the [Euler bound](../chua-contact/README.md#an-enclosure-algorithm-with-a-convergence-bound) with $\eta=15R_0aE$. The state error is at most $\eta$, the time column error at most $15\eta$, and the matrix error is bounded by

$$
E\left(900Q a(15G+2R_0)+90G\cdot360Q\eta^{1/3}+120Q\eta\right).
$$

The norm of the Euler state derivative is at most $(1+15a)^{T/a}\le E$ for equal steps. No switching time needs to be rounded or located.

### A finite choice of phases

By the [orbit bounds](../chua-contact/README.md#fixed-period-and-fixed-peak-count) and the [passage bounds](../chua-stopping/README.md), every witness has $\|X\|<103$ throughout, $2/15<T<59Q$ and a switch at $|x|=1$. At this switch $\|f\|>1/2$. Otherwise $|\beta y|\le1/2$ and $|\alpha y-h_0x|\le1/2$ would contradict $|h_0|\ge1.27$.

Choose an axis $i$ attaining this speed and set the switch time to zero. The field is 15-Lipschitz in $X$, so

$$
\|f(t)-f(0)\|\le(e^{15|t|}-1)\|f(0)\|<\tfrac12\|f(0)\|
\quad (|t|\le0.02).
$$

Thus $X_i$ moves at speed greater than $1/4$ in a fixed direction, covering more than $1/512$ on either side in time $0.01$. Mark a phase there with $X_i=c$ a multiple of $1/256$. It retains $|f_i|>1/4$ for $0.01$ on both sides. There are at most $3(206\cdot256+1)=158211$ such sections.

### A quantitative implicit graph

In one marked section let $v=(X_{\hat i},T)$ contain the two other coordinates and time. At the root write $A=F_v$. Its determinant satisfies

$$
|\det A|=|f_i|\,|1-\tau+D| .
$$

In fact $Mf=f$, and the time column is $f$. In a basis with first vector $f$, $M-I$ is block upper triangular with first column zero and transverse block of determinant $1-\tau+D$. Hence $\operatorname{adj}(M-I)f=(1-\tau+D)f$. Column replacement proves the identity. Cofactors now give $\|A^{-1}\|\le24H^2/\delta$.

Set

$$
u=\frac{\delta}{1024H^3},\qquad R=u^3,\qquad r=u^4.
$$

On the closed $v$-ball of radius $R$ about the marker, for every $p$ within $r$ of the original setting in the box, $v\mapsto v-A^{-1}F$ has Lipschitz constant at most $(24H^2/\delta)H R^{1/3}=24/1024$. Its center moves by at most $(24H^2/\delta)H r=(24/1024)R$. These neighborhoods fit inside the state and time cutoffs. The unique graph therefore stays nonstationary and has $m\ge\delta-Hu>\delta/2$. The [local continuation argument](../chua-global/CLASSIFICATION.md#1-the-objects) preserves primitivity. Every equilibrium-level passage stays simple, preserving the word. Convexity of the clipped neighborhood gives the continuation and width claims.

### Packing the markers

In each section divide each other state coordinate into intervals of length at most $R/(8H)$, each varying control into intervals of length at most $r$ and the time interval $[0,59Q]$ into intervals of length $0.01$. On a line use max-norm arclength, whose total range is at most one. For two markers in the same bins the first trajectory has $|f_i|>1/4$ from its return time $T$ to the second time $T'$ by periodicity. Compare their $i$th residuals at $T'$. This gives

$$
|T-T'|\le 4H\max(R/(8H),r)\le R/2.
$$

The second marker therefore belongs to the first implicit graph. Counting the bins gives

$$
L_\delta(Q)\le158211\cdot5900Q
\left\lceil\frac{1648H}{R}\right\rceil^2
\left\lceil\frac1r\right\rceil^k.
$$

Using $\lceil x\rceil\le2x$ here, the power of $H$ is $20+12k\le68$, contributing at most $952000Q$ to the binary logarithm. The power of $1/\delta$ is $6+4k$. The remaining constants and $Q$ fit in the stated bound.

## A finite cover with an explicit cost

The [reference algorithm](../../research/chua_effective/net.py) uses a finer grid to **find** implicit graphs. Its command line prints symbolic sizes only. A complete run of the generator would be impractical even at small counts.

~~~sh
python research/chua_effective/net.py 4 --bits 3 --controls 1
~~~

Take $\delta=2^{-b}$ with integer $b\ge0$. For each of the marked sections use closed grid cells of side at most $h=r/64$ in the two remaining state coordinates in $[-103,103]$, the free controls and $1/8\le T\le59Q$. At each rational center take $59Q(H/h)^3$ equal Euler steps. Denote the approximations by $F_*,A_*,m_*$. The step bound above gives errors at most $h,h,(18H^2+3)h$ respectively. Keep the center if

$$
|f_i(X,p)|>1/8,\quad
\|F_*\|+h\le2Hh,\quad
m_*>3\delta/4,\quad
\|A_*^{-1}\|\le64H^2/\delta .
$$

Every cell containing a true marker of a witness passes. Indeed $\|F\|\le Hh$, the velocity and margin vary by at most $Hh^{1/3}$ and the matrix perturbation from the marker to $A_*$ is at most $Hh^{1/3}+h$. Multiplying this by $24H^2/\delta$ gives less than $1/2$, so the geometric series for the inverse suffices.

Conversely every retained center certifies a nonstationary strict graph on all settings within $h$ in the box. Use $A_*^{-1}$ in the same contraction on a $v$-ball of radius $R$. The Lipschitz bound is at most $(64H^2/\delta)(h+Hu)<1/4$, and the center displacement is at most $(64H^2/\delta)3Hh<R/4$. The velocity component stays nonzero and $m>3\delta/4-(18H^2+3)h-Hu>\delta/2$. The ball contains all roots from this cell at their corresponding settings.

This gives a finite list meeting every layer in the count. It can contain repetitions, several charts for the same layer and additional roots outside the requested count or margin. To test multiplicity and count use [the anchor tests](../chua-global/CLASSIFICATION.md#why-some-level-succeeds). Identification of global components is a further problem.

For rational fixed controls of bounded encoding length the sweep uses $\exp(O(Q+b))$ bit operations. The cell count and the steps per cell are each at most this large. At a fixed center one Euler step is affine in the state and matrix for each of three possible pieces. One common denominator for the finitely many update coefficients has $O(Q+b)$ bits. Each step adds at most this order to the binary lengths of numerators and common denominator. Integer arithmetic of polynomial cost suffices. This estimate covers the sweep alone.

## Exact components with a threshold in a prescribed band

There is a different, **terminating component algorithm** when the user can specify two distinct positive margins. Its output concerns components of a compact cut, including separation certificates at the stated resolution.

Take rational $0<a<b<1$, an integral bound $Q$, and the whole box or a rational coordinate rectangle or rational line segment in it.

| Scope | Function $w$ used to cut |
|---|---|
| One fixed computable setting | The actual $m$ |
| A collection of outward words admitting only transverse diode contacts on strict cycles | The actual $m$. This applies, for example, to [every word $(LLRR)^n$](../chua-global/ITINERARY.md). |
| Arbitrary words with possible grazing | A computable, explicitly specified $w$ with $|w-m|<(b-a)/4$ on the cycles |

In each case one can find a rational $a<t<b$ and compute **exactly** the connected components of the closed cut $w\ge t$ of the indicated primitive periodic sinks with $J\le Q$. Every cycle with $m\ge b$ in the indicated population belongs to the cut. Every cycle in the cut has $m>a$. For arbitrary words at a grazing this is a two-sided guarantee on the true Schur margin. The cut may include or exclude cycles in the transition band.

The output consists of a finite cover by local implicit descriptions with a component index on each, including a computable representative per component. Phase can be removed and inversion can be identified for an inversion-invariant population. Neither the complexity bound for the preceding sweep nor a zero-margin stopping claim applies to this algorithm.

### A phase-independent cut through contacts

Work temporarily with all traversals, measuring $m$ and the word on the traversal. Put $\varepsilon=(b-a)/4$. Approximate $m(X,p,T)$, including its values away from roots, by a rational polynomial $P$ to uniform error less than $\varepsilon$ on the box of the uniform estimates. For example, rescale to a unit cube and use tensor Bernstein polynomials. Choose $0<d\le1$ with $Hd^{1/3}<\varepsilon/3$. With maximum rescaling factor $L$ and degree $n$ per coordinate, the probability of a binomial sample displaced by more than $d$ in original coordinates is at most $8L^2/(4nd^2)$ by the variance bound and a union bound. Make $20E^3$ times this probability less than $\varepsilon/3$, using $|m|\le10E^3$. Approximate all sample values within $\varepsilon/3$ by the rational Euler estimates. The Bernstein weights are nonnegative and sum to one. Symmetrize in $X$ by averaging $P(X,p,T)$ and $P(-X,p,T)$, since $m$ is even by odd symmetry of the field.

For the third row of the table set

$$
w=\min_{1\le i\le J}P(X_i,p,T),
$$

where $X_i$ are the **full states** at all outward equilibrium-level passages on the traversal. The monodromy matrices at different phases are conjugate by the derivative of the flow, so $|w-m|<\varepsilon$. The minimum is independent of the starting phase and unchanged by inversion. Locally choose a starting time off the levels and follow each hit by transversality. Each entry is continuously differentiable in the local root coordinates even at a diode touch. Its derivative is computable by the [uncut flow estimates](../chua-contact/README.md#a-computable-first-derivative-through-every-contact) and implicit differentiation of the hitting equation. This avoids differentiating the monodromy at a grazing.

For the second row, start off the switching planes and use the analytic affine flights with transverse event times. In this case the three actual Schur margins themselves are continuously differentiable entries on the local root charts. Their derivatives can be enclosed by differentiating these same finite flight formulas. For the first row the actual score is locally constant on the root set since only phase varies.

### Why there are enough good thresholds

On $1/8\le T\le60Q$, $\|X\|\le104$, impose $F=0$, $\det(M-I)=0$, $m\ge a$ and the prescribed counts and words. This root set is compact by [the closed traversal argument](../chua-stopping/DECISION.md#a-finite-test-at-the-neutral-boundary). Equilibria are excluded by the determinant condition. At every limiting root all equilibrium-level hits are simple, so counts and words persist. The interior cutoffs in state and time follow from the same orbit bounds, multiplying the primitive period and count by the traversal multiplicity.

In a neighborhood of each such root the full strict set is a $C^1$ graph in the parameters and one phase coordinate. Choose a state coordinate with nonzero velocity as the free coordinate and use the other two states and time as dependent coordinates. The determinant identity above gives invertibility. Select a finite cover by these charts. On each use the finite list of score entries just described. All these objects are definable in the real field with restricted analytic functions as in [the global proof](../chua-global/CLASSIFICATION.md#2-a-discrete-invariant-that-makes-the-problem-finite). It suffices to use finite flight formulas on the roots and the corresponding partial flights for the hit states. Definability here is used for existence, with real parameters allowed.

Use [smooth cell decomposition, Theorem 5.10](https://www.fields.utoronto.ca/programs/scientific/08-09/o-minimal/geometry/Starchenko2.pdf#page=30) on each chart, respecting all active parameter faces and the subset of entries attaining the minimum. The restriction of $w$ to each cell has only finitely many critical values. Indeed the zero set of its tangential derivative is definable. Decompose that zero set into finitely many connected $C^1$ cells. The function is constant on each of them by its vanishing derivative there. Include the values of zero-dimensional cells.

It follows that for all but finitely many $t$ in $(a+\varepsilon,b-\varepsilon)$, **at each point with $w=t$** there is a tangent direction, within its active parameter faces, increasing all the minimizing entries strictly to first order. Take a direction of increase on the cell. All tied entries agree along that cell. For fixed settings there are only finitely many scores, and the good thresholds simply avoid them. The argument does not require locating any critical value.

### Finite checks and termination

Try all rational thresholds in $(a+\varepsilon,b-\varepsilon)$ in parallel, dovetailing the following finite searches.

1. Enumerate rational implicit graph boxes using interval contraction as in the [strict chart construction](../chua-global/CLASSIFICATION.md#3-finite-interval-graphs-at-specified-precision). Verify a positive margin, nonstationarity, count and word on each. For the true score on transverse words, also isolate every switch in a transverse window with strict separation elsewhere. The free coordinates consist of the phase coordinate and controls. Accept a small convex box with $w>t$ throughout, or a prism as in step 2.
2. In the free coordinates try rational directions and rational prisms with one axis in that direction. Clip to the parameter domain. Require that clipping leaves each surviving axial segment intact, using directions parallel to the faces met and staying away from all other faces. For a chosen nonempty subset of score entries check positive axial derivatives everywhere in the prism and values $>t$ on its upper face. Check that the other entries exceed $t$ throughout. These are strict interval tests, allowing subdivisions. In a sufficiently small prism around a good equality point, choose the subset of minimizing entries and approximate the increasing direction within the active faces. First take a short axial interval across the point, then take a sufficiently narrow transverse base. This gives strict inequalities with room to spare. All bounds and orientations can be taken rational.
3. On each accepted graph the weak part $w\ge t$ is connected and the strict part $w>t$ is connected and dense in it. Move along the axis to the convex upper face to obtain a path to a strict anchor. Require a cover by relative interiors of these local descriptions. Verify it by the [outer cube method](../chua-stopping/DECISION.md#from-local-checks-to-a-stopping-certificate). For a cube of possible roots first test the equations, margin, counts and words. Reject if a verified score upper bound is below $t$. To enclose $w$ it suffices to isolate the complete list of simple hits with a shifted start on periodic candidates, or just evaluate $m$ for the true score. Every limit of retained cubes under simultaneous refinement belongs to the weak cut. A cube in the interior of a certified graph box and free prism is covered for all possible roots by uniqueness. For a good threshold compactness gives a finite successful cover.
4. For each pair of strict anchors search for a finite chain of overlapping strict graph neighborhoods entirely in $w>t$, and concurrently for separation in the graph of touching retained outer cubes. Restrict the strict tests to the prescribed words and counts. Strict chains can be certified by interval charts and overlap witnesses as in the global proof. Every strict path has compact image, hence some such chain. Every weak point has a unique strict component accumulating there by the local density and connectedness in steps 1–3. This assignment is locally constant on the weak cut and takes only finitely many values by the cover. Distinct classes are compact with positive distance. They are eventually separated by the outer cubes. Each class is the closure in the cut of its strict component, hence connected. The pair searches therefore terminate and give exactly these classes.
5. Apply [the multiplicity test](../chua-global/CLASSIFICATION.md#why-some-level-succeeds) to the anchors and discard repeated components. Whole phase circles have the same score. For the inversion quotient, locate each inverted anchor in the cover and take orbits of the resulting permutation.

Each successful certificate suffices regardless of how its threshold was found. Finitely many exceptional levels cannot obstruct the parallel search. For bands such as $(2^{-n-1},2^{-n})$, $n\ge1$, the resulting cuts are nested, even with different approximating polynomials. One can map components forward by locating an old anchor in the new cover. Every strict path is eventually inside a cut because its minimum margin is positive. Equality of several successive counts still gives no stopping test for **all** strictly attracting layers at zero margin. The [neutral-boundary problem](../chua-stopping/DECISION.md) remains distinct.

## Choosing the attraction rate

For a directly usable example, return to the [alternating torus family](../chua-torus-width/README.md) on the classical line $\alpha=9$, $m_0=-8/7$, $m_1=-5/7$, $\gamma=0$. In this section $N$ counts upward returns, $k=N-22$, $\lambda_*$ is the magnitude of the limiting saddle's unstable multiplier and $W_N$ is the full open window width in $\beta$ for either member of the pair. The two members have the same spectrum. A bound on the transverse multipliers describes asymptotic attraction **per full cycle**. It does not bound transient amplification or the basin size.

**Theorem.** For every integer $N\ge47$ and every $10^{-12}\le\rho<1$, the part of this window where **both** transverse multipliers have modulus at most $\rho$ is a single closed interval. Its width $W_{N,\rho}$ satisfies

$$
\boxed{2.00970\cdot10^{-13}<
\frac{W_{N,\rho}\lambda_*^{2k}}{\rho}<
2.01031\cdot10^{-13},\qquad
0.99969\rho<\frac{W_{N,\rho}}{W_N}<1.00031\rho.}
$$

The same two conclusions hold for the separate requirement $m\ge1-\rho$. The intervals can have slightly different endpoints. A common inner interval is given below.

For example, limiting the spectral radius to $0.1$ keeps between $9.9969\%$ and $10.0031\%$ of the window. Its location matters. The point of **zero transverse trace** is about three quarters of the way from the flip to the fold. The exact bounds below place it between $74.992\%$ and $75.008\%$ of the full width.

### Proof and inverse formula

Use the [uniform closure calculation](../chua-torus-width/README.md#2-closing-the-cycle-and-measuring-its-width) and its [interval verifier](../../research/chua_torus_width/verify_width.py). We keep its notation for the reduced equation $P(X,\beta)=0$, local passage $(f,l)$, excursion determinant $\Delta$ and trace coordinate $q=\tau/(1+D)$. Here $X$ denotes the outgoing scalar abscissa. On $-1\le q\le1$,

$$
D=\Delta l_Y/f_X,\qquad
\Psi=P_X-(q-1)R=0,\qquad
\Theta=\Psi_X P_\beta-P_X\Psi_\beta,\qquad
\beta'(q)=(1-q)R^2/\Theta .
$$

Write $\sigma=\lambda(\beta)^{-k}<1.21\cdot10^{-6}$. The cited bounds give $|f_X|>0.999958\sigma$, $|R|<1.000043\sigma$, $0<D<10^{-90}$ by Liouville and the determinant estimate, and

$$
\begin{aligned}
4.76816\cdot10^{12}\cdot2.086708-2.6\cdot10^{-6}\cdot8.1\cdot10^8
&<\Theta\\
&<4.76843\cdot10^{12}\cdot2.086789+2.6\cdot10^{-6}\cdot8.1\cdot10^8.
\end{aligned}
$$

We need control of the **derivative** of the small determinant to exclude extra intervals. From the displayed identities and $\Psi_X X'=R-\Psi_\beta\beta'$,

$$
|\beta'|<2.02\cdot10^{-13}\sigma^2,\qquad
|X'|+|\beta'|<2.2\cdot10^{-13}\sigma.
$$

After substituting the other two endpoint coordinates, the partial derivatives in $X,\beta$ of $\Delta$ have magnitude below $10^6$, and those of $f_X,l_Y$ below $7000$. Indeed the latter use the second derivative bound $6000$ times $1+0.00029$ for the change in the initial ordinate. These are the bounds in `closure()` of the cited verifier. Since $|l_Y|<7\cdot10^{-90}$ and $|\Delta|<10^{-10}$, differentiation of $Df_X=\Delta l_Y$ gives

$$
|D'|\le
\frac{(10^6\cdot7\cdot10^{-90}+7000(10^{-10}+10^{-90}))(|X'|+|\beta'|)}
{0.999958\sigma}
<2\cdot10^{-19}.
$$

Apply the closed Schur inequalities to the transverse multipliers divided by $\rho$. The determinant condition $D\le\rho^2$ is automatic, leaving

$$
|q|\le\rho+(1/\rho-\rho)\frac{D}{1+D}.
$$

For $m\ge1-\rho$ the first inequality $D\le\rho$ is automatic and the other two give

$$
|q|\le\rho+(1-\rho)\frac{D}{1+D}.
$$

In both formulas the correction is positive, below $10^{-78}$, and its derivative has magnitude below $2\cdot10^{-7}$. At $q=\pm1$ the conditions fail. There is exactly one boundary on each half, so each requested set contains $[-\rho,\rho]$ in $q$ and is contained in $[-\rho-10^{-78},\rho+10^{-78}]$. Monotonicity of $\beta$ gives the interval assertion.

Let $C_N=\lambda_*^{-2k}[2.00970,2.01031]\cdot10^{-13}$ be an interval. The cited product bounds give

$$
0.999957(1-10^{-9})<|R|\lambda_*^k<1.000043(1+10^{-9}).
$$

Together with the bounds on $\Theta$ they place $2R^2/\Theta$ strictly inside $C_N$, even after multiplying the upper estimate by $1+10^{-66}$. The integral of $1-q$ over $[-\rho,\rho]$ is $2\rho$, and the outer symmetric interval increases that integral by a factor at most $1+10^{-66}$. This proves the first width enclosure. Division by the full width bounds gives the ratio. Integration from any $q$ to the fold gives the inverse formula

$$
\boxed{\beta_{\rm fold}-\beta(q)\ \in\ \tfrac14(1-q)^2 C_N.}
$$

At $q=0$ divide by the full width to obtain the stated location. With a certified fold enclosure, compute the upper bound for $\beta(-\rho)$ and the lower bound for $\beta(\rho)$. Any setting strictly between these numbers satisfies **both** target inequalities. They may overlap when the target is very small or the fold is insufficiently localized. A width prediction remains valid in that case.

### Reproduce

Use the [certificate dependencies](../../research/requirements/certificate.txt) with assertions enabled. The [calculator](../../research/chua_effective/rate.py) checks the new rational inequalities and uses ball arithmetic for the setting. The [201-return example](rate-201.json) gives the full decimal setting and tolerance for $T(100,-201)$ with 1005 voltage maxima. Its tolerance in $\beta$ is $1.627919825\cdot10^{-99}$ for $\rho=0.1$. The inverse orbit has the same guarantee. Initial conditions certified at a different setting need a separate basin check.

~~~sh
python research/chua_torus_width/verify_width.py
python research/chua_effective/rate.py 201 --radius 0.1
python -m unittest discover -s research/chua_effective
~~~

For a return count without a stored fold, add `--solve` to try the [finite shooting certificate](../../research/chua_torus_width/target.py). Failure to obtain a setting in this calculation leaves the uniform width theorem unchanged.
