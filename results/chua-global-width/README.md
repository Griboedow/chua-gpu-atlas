# Chua stability windows by period, layer or β

**Which width should I use?** For a specific attracting cycle, follow that cycle along the scan and take its stability interval. To measure how much of the scan admits *at least one* cycle of the family, take the union of the intervals. To count the available choices at each setting, add their lengths. These three quantities can differ even within one connected component of primitive sinks.

For a [prediction by signed period or peak count](../chua-finite-width/README.md) the first calculator uses a certified family near a homoclinic tangency. It also shows exact decimal settings for selected periods. The [scan lookup](../chua-global/SCAN.md) gives both boundaries for 517 windows and tests exact decimal settings. Try [four coexisting cycles](../chua-quartet/README.md) or [change three controls](../chua-classical/README.md). The final plot shows how E09 develops multiple windows.

For example, set $\gamma=0$, $\alpha=9+0.015a$, $m_0=-8/7+0.0015a$, $m_1=-5/7$ and vary $\beta$. At $a=0.724$ our continuation of **E09** gives both intervals below. The endpoints shown here are rounded. Full interval enclosures are in [arcs.json](arcs.json).

| Window | Lower β | Upper β | Width | Signed half-return endpoints in increasing β |
|---|---:|---:|---:|---|
| 1 | 14.44255866538249 | 14.44377524073585 | 0.001216575353364 | +1, +1 |
| 2 | 14.44235728713476 | 14.44256059359364 | 0.000203306458878 | −1, +1 |

At $\beta=14.4425596$ there are **two distinct attracting cycles** on this component. Both have 11 maxima of $x$ and three upward zero crossings per least period. The widths add to 0.001419881812241. Their union has length 0.001417953601095. The difference, about $1.92821114619\times10^{-6}$, is the interval of coexistence for this pair.

[Global classification](../chua-global/README.md) · [Count cycles directly from the flow](../chua-global/COUNTING.md) · [Single-marker estimates](../chua-width/README.md) · [Grazing](../chua-grazing-example/README.md) · [Long excursions](../chua-infinite-components/SCALING.md)

## A width formula for any regular chart

Work on a specified one-dimensional scan. Write $\beta$ for its parameter, which may be replaced by distance along a different scan. Count each primitive orbit once, modulo phase. An inversion partner counts separately if it gives a different orbit. Keep only strict sinks, with both transverse full-period multipliers inside the open unit disk.

Locally remove phase and write the orbit equations as $F(u,\beta)=0$ with as many equations as entries of $u$. Put $X=(u,\beta)$. Choose **any** coordinate $T=H(X)$ for which $J=\partial_X(F,H)$ is nonsingular. For each connected branch on the scan, partition into chart pieces with disjoint interiors. Its β width is

$$
\boxed{W=\sum_{\rm pieces}\int_{T_{\min}}^{T_{\max}}
 \frac{|\det F_u|}{|\det J|}\,dT.}
$$

There is no need to choose $H$ in advance. With Euclidean arclength $\ell$ in a local shooting chart the equivalent formula is

$$
W=\int_{\rm branch}\frac{|\det F_u|}
 {\sqrt{\det(F_X F_X^{\mathsf T})}}\,d\ell .
$$

Indeed $J X_T=e_{\rm last}$. Cramer's rule gives the first integrand $|\beta_T|$. The vector of signed maximal minors of $F_X$ spans its kernel. Its last coordinate has magnitude $|\det F_u|$, and its squared length follows by Cauchy–Binet. Both integrals measure $|d\beta|$ independently of state coordinates, residual scaling or the metric used to parametrize the curve. Use improper integrals at open ends.

**Why this gives length.** On a transverse section take $F$ to be the return minus the identity. At a strict sink $F_u$ is invertible, so locally the lifted orbit is a graph over the scan. Each connected component of these lifts is a one-dimensional manifold. In a regular parametrization $\beta$ has nowhere vanishing derivative, ruling out a circle and making it strictly monotone along the component. Thus the image is an interval, traversed once. This argument concerns a component **on the scan**. One component in several parameters can cut the scan in several such graphs.

For ordinary transverse affine flights write $s=+1$ for direct closure or $s=-1$ for half-period closure followed by central inversion. Let $P$ be the corresponding two-dimensional return derivative, $\tau=\operatorname{tr}P$, $D=\det P$, and $M_m=1-m\tau+D$ for $m=\pm1$. The strict Schur test is $M_+>0$, $M_->0$, $D<1$. In the half-period case the full derivative is $P^2$. For the raw equations matching each three-dimensional endpoint to its next section point,

$$
|\det F_u|=\prod_i |v_{i,x}|\, M_+ .
$$

Eliminate the time variations using the terminal normal velocities $v_{i,x}$, then the successive section variations with unit pivots. The remaining block is $I-P$ up to sign. This also explains why an ordinary +1 fold has $\beta_T=0$. In a regular $q=\tau/(1+D)$ chart the last row can instead impose $\tau-q(1+D)=0$, giving the extra factor $1+D$ in the right-hand side. With $M_+=(1+D)(1-q)$ this recovers the [earlier formula](../chua-width/README.md#one-derivative). A turn of $q$ calls for another chart. The flight time used below works through both turns.

**Thresholds and labels.** If the question specifies a peak count, voltage range or other condition, multiply the integrand by the indicator for that condition. A change in the number of peaks need not end attraction. At a switching tangency use a transverse return away from the contact. The raw equations with a zero terminal velocity may fail there. For this continuous piecewise affine circuit with $\alpha,\beta>0$, $\gamma=0$, $m_0\ne -1$, contacts at $x=\pm1$ are isolated. If $\dot x=0$ then $y=(1+m_0)x$. If also $\dot y=0$ then $\dot z=-\beta y\ne0$. Integrating the equations gives a leading quadratic term $\alpha\dot y\,t^2/2$ when $\dot y\ne0$, or a cubic term $\alpha\dot z\,t^3/6$ otherwise. The Lipschitz term in $x-x(0)$ only contributes at the next order. There are finitely many contacts in a compact time interval. The flow is $C^1$ locally in initial state and parameters. Indeed near trajectories differ by $O(\epsilon)$ for increments of size $\epsilon$ by Grönwall. The integrated linearization remainder divided by $\epsilon$ is bounded and tends to zero away from the finite contact set. Dominated convergence and Grönwall give the derivative, and the same convergence of the variational coefficients gives continuity. The [contact proof](../chua-contact/README.md) gives a quantitative version in the atlas box. A transverse return therefore works even when the [spectral marker has a cusp](../chua-grazing-example/README.md).

**Several windows.** For any selected set of branches let $N(\beta)$ count the distinct retained cycles at that setting. Then

$$
\sum_i W_i=\int N(\beta)\,d\beta,\qquad
W_{\ge k}=\int \mathbf{1}_{N(\beta)\ge k}\,d\beta .
$$

In particular $W_{\ge1}$ is the union width. Equivalently, for finite multiplicities weight each retained contribution by $\mathbf{1}_{N\ge k}/N$. For countably many intervals the measures follow by increasing finite unions and nonnegative sums. Finding every contribution still requires a complete census on the proposed domain. Neither peak count nor a single local derivative supplies that census. For instance, [one family of long cycles](../chua-infinite-components/SCALING.md) gives pairs with identical peak counts and exponentially diverging width ratios.

## A test where the spectral coordinate fails

The signed half-return has ten successive flights, alternating an outer region with the central one. The outer signs are $(+,-,-,-,-)$ and $T$ is the **sixth flight duration**. Including the inverted half, the outward signs form a single run of five pluses and a single run of five minuses cyclically. There is a unique plus followed by a minus, fixing the initial outward hit. Different values of $T$ at the same parameters therefore give different orbits.

| $a$ | Verified $T$ range | Stable windows | β width counted with multiplicity | β width of union | β width with at least two |
|---:|---|---:|---:|---:|---:|
| 0.70 | [2.999, 3.081] | 1 | 0.001331688101 | 0.001331688101 | 0 |
| 0.724 | [2.997, 3.084] | 2 | 0.001419881812 | 0.001417953601 | 0.000001928211 |
| 0.75 | [2.994, 3.087] | 3 | 0.000926027224 | 0.000854745512 | 0.000071281712 |
| 1 | [2.975, 3.110] | 3 | 0.000323179959 | 0.000323179959 | 0 |

These are interval-verified counts on the specified continued arcs. Both ends of every listed window are neutral. Additional arcs could contribute elsewhere or at the same settings. The 866 verified cells cover all four arcs, including the unstable portions.

At $a=0.70$ a **single** stable window contains the following points.

| $T$ | 3.004 | 3.020 | 3.060 | 3.075 |
|---|---:|---:|---:|---:|
| $q$ | 0.3884 | −0.7209 | 0.7667 | −0.1426 |

Consequently $q=0$ occurs at least three times. So does the original half-return marker $\lambda=1/2$. Indeed its target $q=(1/2+2D)/(1+D)$ stays between 0.48 and 0.5 since $-e^{-5}<D<0$. Use also the left endpoint $q=1$. At $a=0.724$ one of the windows even has $q=1$ at **both** ends.

### Checking widths without a neutral endpoint solve

Start with the same rounded interior shooting guess for each scan. Certify the order and types of stability events as described below, subdividing cells that contain an event until their duration span is below $2\times10^{-6}$. The cells adjacent to the stable interior give two strict interior points at $T_l,T_r$. If the edge cells have spans $h_i$ and verified derivative bounds $B_i\ge\sup|\beta_T|$, then

$$
L=|\beta(T_r)-\beta(T_l)|,\qquad L\le W\le L+h_1 B_1+h_2 B_2 .
$$

This follows by integrating the formula on the two omitted tails. All nine enclosures in `interior` have upper/lower ratio below 1.000553. The calculation brackets the changes of stability and uses the interior points and tangent bounds. The optional second pass solves the exact neutral equations and checks that every resulting width lies inside the first enclosure.

### How the computer-assisted proof works

[The arc verifier](../../research/chua_layer_atlas/width_arc.py) uses the modal matching equations from [branch_path.py](../../research/chua_layer_atlas/branch_path.py). For each eigenvalue $r$ the left eigenvector is $(1,r+h,(r+h)/r)$ with $h=\alpha(1+m)$ in the current region. Project the displacement from equilibrium, propagate in the contracting time direction and match its other endpoint. One real and one complex mode give three real equations. Reversing growing modes rescales the residual by an invertible matrix.

Append $t_5-T=0$ with zero-based indexing. Call this system $G(X,T)=0$. At the central duration $T_0$ take a numerical center $x$, a fixed approximate inverse $C$ and $v=C e_{\rm last}$. Enclose the tubes $x+v\delta+[-r,r]$ for $|\delta|\le h$ in a box $B$. Evaluate $J=G_X(B)$ by interval arithmetic and require componentwise

$$
 |C G(x,T_0)+(C Jv-C e_{\rm last})[-h,h]|+|I-CJ|r<r .
$$

Here and in the linear solves the bound on the last term is evaluated by multiplying the defect by a symmetric interval vector. The preconditioned fixed point map is a contraction in the weighted maximum norm. It maps each corresponding tube into itself and gives uniqueness throughout $B$ at fixed $T$. The same linear inclusion applied to $JX_T=e_{\rm last}$ bounds the tangent. At each join a separately enclosed fixed-duration solution is inside both boxes.

[Flight checks](../../research/chua_layer_atlas/flight_bounds.py) verify first exits, primitivity, peaks and zero crossings. Integrating divergence gives $D=s\exp(\sum_i t_i\operatorname{tr} A_i)$, with the exponent below −5. To find the two remaining stability boundaries, form the state variation matrix $A_m$ by multiplying only the closing hit variation by $m=\pm1$. Elimination gives singularity precisely at $M_m=0$. Append a frozen border column (the central β column), a row selecting $t_5$ and a bottom right zero to obtain $B_m$. Verify invertibility by a weighted contraction and solve $B_m w=e_{\rm last}$. The last component of $w$ is $\det A_m/\det B_m$. Either it excludes zero or the last component of $-B_m^{-1}(B_m)_T w$ must exclude zero. Thus at most one simple event of that sign is possible in the cell. The other sign must be excluded.

On closed solutions, the last residual in [polish.py](../../research/chua_word_prediction/polish.py) for marker $m$ equals $-m M_m$. Its signs at both cell ends decide existence because the determinant ratio above differs from $M_m$ by a continuous nonzero factor. Signs between successive events determine stability. The optional neutral solves use independent interval contractions, require each root inside the corresponding cell and order the β endpoints with disjoint interval bounds. A +1 event here is a simple fold of the projected orbit branch. A −1 half-return event alone does not determine the stability of any asymmetric descendants.

### Why these windows belong to the same component

[The connection verifier](../../research/chua_layer_atlas/width_connect.py) starts at $a=0$ and checks the exact E09 half-return multiplier $1/2$. It reproduces the [archived polygon hash](../chua-layer-forecast/isotopy_normalized.json) and marker enclosure. A short stable arc reaches $T=3.03546$. From there [nine segments](connections.json) in $(a,T)$, together with the stable arcs at $a=0.70$, connect all nine windows through primitive sinks.

On each segment parametrize $(a,T)$ linearly with half-increments $(d_a,d_T)$ and $|\delta|\le1$. In the tube test use the derivative $Jv+F_a d_a-e_{\rm last}d_T$ with a zero appended to $F_a$. Both $A_m$ remain invertible by the linear contraction test, preserving the initial strict margins. Independently enclosed nodes belong to both incident boxes. Each node used on a scan lies inside its certified window. The entire path preserves 11 peaks and three upward returns.

In particular, start at window 1 at $a=0.724$, $\beta=14.4425596$. Follow its stable window to $T=3.04$, move to $a=0.70$ at the same duration, follow that stable window to $T=3.075$, return to $a=0.724$ at $T=3.076$ along the certified segment, then follow window 2 back to the original β. This is a **closed circuit-parameter loop whose continued cycle ends at a different orbit**. The path does not establish a permutation of all cycles over the starting point.

## Predicting the opening of an overlap or gap

The [earlier numerical continuation](../chua-layer-forecast/split.json) suggested two changes in the number of windows. Here we verify the local singularities directly in the same flight chart. They predict **different exponents** for the opening widths. [Two verified paths up to the neutral limits](../chua-join/README.md#which-component-opens-the-overlap-and-the-gap) identify both events with the same E09 component.

Let $X(T,a)$ solve the regular chart equations and $M(T,a)=M_m(X(T,a),a)$ be one critical Schur margin. Suppose the other margins are strictly positive. At the critical point assume

$$
M=M_T=0,\qquad d=M_a<0,\qquad b=M_{TT}/2>0,\qquad r=\sqrt{-d/b}.
$$

For $\Delta=a-a_*>0$ small, the two boundaries are at $T_\pm=T_*\pm r\sqrt{\Delta}+O(\Delta)$. To see this, put $T=T_*+hz$ and $\Delta=h^2$ in $M/h^2$. The analytic extension at zero is $d+bz^2$ with two simple roots. Strict convexity gives exactly these roots locally, instability between them and no nearby pair for $\Delta<0$.

* **At $m=+1$** the cofactor identity gives $\beta_T=c(T,a)M$ with a nonzero analytic factor. The critical value is $c_*=\beta_{Ta}/d$. Projection reverses direction on the middle arc and the two stable sides overlap. Integrating between the two roots gives
$$
 W_{\rm overlap}\sim \tfrac43 |c_*|(-d)r\,\Delta^{3/2}.
$$
* **At $m=-1$** the other margin $M_+$ is strictly positive, so $\beta_T\ne0$. Cutting out the unstable arc opens a local gap
$$
 W_{\rm gap}\sim 2|\beta_T(T_*,a_*)|r\,\Delta^{1/2}.
$$

The first coefficient integrates $-(d+bz^2)$ from $-r$ to $r$. In both cases the analytic branches are interchanged by $h\mapsto-h$, so the signed spacing is odd in $h$ and the relative correction is $O(\Delta)$. These statements describe the nearby pieces only. Other branches may occupy a local gap.

| Half-return event | $a_*$ | $\beta_*$ | Leading width | Relative error at step $10^{-8}$ |
|---|---:|---:|---:|---:|
| +1 | 0.7213605126829170 | 14.44253951476000 | $0.01416927195099\,\Delta^{3/2}$ | $<1.34\times10^{-8}$ |
| −1 | 0.7267740944063811 | 14.44328193981405 | $0.00397173565545\,\Delta^{1/2}$ | $<3.28\times10^{-8}$ |

The displayed coefficients are rounded. [onsets.json](onsets.json) gives interval enclosures and five cross-checks per event. Each check sets $a$ to the stored decimal `a_ref` plus `step`, uses the enclosed $a_*$ in $\Delta$ and compares the full-precision leading term with the β separation of two separately enclosed neutral roots near the predicted durations. The errors concern those pairs. The finite checks alone do not rule out additional roots. The asymptotic result follows from the local derivative signs.

[The onset verifier](../../research/chua_layer_atlas/width_onset.py) solves a square system for $(X,a,V)$ using the raw shooting equations. Let $f=(F,M_m)$, extending the trace off the solution by subtracting 1 from the signed full-space trace. Solve

$$
 f=0,\qquad f_X V=0,\qquad V_{t_5}=1 .
$$

At a regular duration chart $V=X_T$. A 63-dimensional interval contraction with coordinate radius $10^{-52}$ encloses each solution. Matrix exponentials over the algebra generated by two commuting square-zero variables give the first and mixed derivatives. The implementation uses the corresponding $12\times12$ real block matrix. Flight validation checks admissibility. An interval solve with the chart Jacobian gives $X_a$, and differentiating the chart equations twice gives $X_{TT}$ and $X_{Ta}$. Substitution gives $d$, $b$ and the leading coefficient. This proof requires no interpolation between the four scans.

## Reproduce

From the repository root install the [solver dependencies](../../research/chua_word_prediction/requirements.txt) and leave Python assertions enabled. Start with one scan. The second command omits the neutral solves.

~~~sh
cd research/chua_layer_atlas
python width_arc.py --case 0.724
python width_arc.py --case 0.724 --interior-only
~~~

Replay the three interval computations and regression checks.

~~~sh
python width_arc.py --jobs 3 >/tmp/arcs.json
python width_connect.py >/tmp/connections.json
python width_onset.py >/tmp/onsets.json
python -m unittest -v test_width_geometry
~~~

The JSON files record the enclosures and checks. Recomputing the contractions and sign tests is the proof replay. No sampled orbit mesh or saved β endpoint is used to locate the windows.
