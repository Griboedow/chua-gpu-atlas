# Predicting periodic windows and knots in Chua’s circuit

For global continuation including grazings, see the [classification](../results/chua-global/README.md). For widths use [the general integral](../results/chua-global-width/README.md) or the [517 verified windows](../results/chua-global/SCAN.md). The [115-window benchmark](../results/chua-width/README.md) tests how accurately interior derivatives alone predict the width.

Given a branch of periodic orbits, how does its position in parameter space change when the diode slopes change? The same equations that close the orbit predict the new setting of $\beta$ and the time spent between successive diode switches.

[Try the interactive example](https://griboedow.github.io/research/chua-gpu-atlas/#explore) · [Run the solver](../results/chua-layer-forecast/README.md) · [Jump to the checks](#what-was-checked)

## From a circuit to a prediction

The diode has three linear regions. Think of one period as a list of short flights separated by switches. Inside each region we know the solution as a function of time. We need to find where each flight starts and how long it lasts so that the flights fit together.

At a fixed circuit setting, this gives a closed curve. To follow the curve as the circuit changes, we can also let $\beta$ move and keep a chosen return multiplier constant. Call this reference point in a window a **marker**. A marker need not be the midpoint of the window. Moving the marker over the circuit parameters gives a local surface, one way to sample a layer.

For example, the [P85 test](../README.md#a-test-with-85-peaks) starts at $(\alpha,m_0,m_1)=(9,-8/7,-5/7)$ with $\gamma=0$. The linear approximation from [the P85 row](../results/chua-layer-forecast/forecast.csv) is

$$
\Delta\beta\simeq 2.135008\,\Delta\alpha -15.502580\,\Delta m_0-0.027613\,\Delta m_1 .
$$

These are local derivatives of one marked branch. The general rule below computes the coefficients afresh for any regular root, to higher orders if necessary. The numerical atlas supplies examples for testing this procedure.

## Choosing a branch

**What must be specified?** The circuit and a choice of orbit branch. A branch can be selected by a small box on an outward switching section. In many examples a short discrete address already finds the desired solution. Otherwise the answer must include alternatives. This matters even if one knows the exact circuit parameters.

Here is a counterexample. At $\alpha=9.01086$, $m_0=-8/7+0.001086$, $m_1=-5/7$, $\beta=14.4425596$, $\gamma=0$, two attracting cycles have the same half-period symmetry, the same signed outer word $(1,-1,-1,-1,-1)$, the same entry ranks $(5,4,2,3,1)$, 11 voltage peaks and 3 upward returns. Their periods are **28.31877031588 and 28.33158771682**. The [interval proof](../results/chua-layer-forecast/split.json) separates all 25 possible pairs of outward hits after identifying inverses. Even the combined data above cannot specify a unique period. There is also [ambiguity at a fixed multiplier](../results/chua-layer-forecast/ambiguity.json).

## The rule

On the section $x=\pm1$ keep just $(y,z)$. In each region $r=0,\pm1$ use

$$
A_r=\begin{pmatrix}
-\alpha(1+m_{|r|})&\alpha&0\\
1&-1&1\\
0&-\beta&0
\end{pmatrix},\qquad
c_r=r\frac{m_1-m_0}{1+m_1}(1,0,-1)^T.
$$

Follow the **first** exit using $X(t)=c_r+e^{A_rt}(X(0)-c_r)$. At the last exit close directly ($s=1$) or after inversion ($s=-1$). The latter represents half a period. Write $u$ for the list of triples $(y_i,z_i,t_i)$, and $F$ for the three coordinate discrepancies at each join. The last target is $sX_0$. An outward hit on the same side may occur more than once. Keep the one belonging to the selected root, up to cyclic phase.

Let $M$ be the time-ordered product of the matrix exponentials. Since the field is continuous, transverse switching contributes no jump in the first variation. At closure $sM$ has a unit multiplier along the flow. Put

$$
\tau=s\operatorname{tr}M-1,\qquad D=s\exp\left(\sum_i t_i\operatorname{tr} A_i\right).
$$

The two signed transverse multipliers solve $z^2-\tau z+D=0$. Square both for the full return when $s=-1$. Strict attraction is exactly $1-\tau+D>0$, $1+\tau+D>0$, $1-D>0$.

* **At a specified circuit point**, solve $F=0$. The Jacobian in $u$ is invertible at every transverse sink. Eliminate the time increments using the nonzero exit velocities. A kernel vector would be fixed by the signed transverse return, impossible at a sink.
* **For a normalized atlas surface**, leave $\beta$ free and append $\tau-\lambda-D/\lambda=0$ for the selected nonzero multiplier. The 34 reference cards use $\lambda=-s/2$. This extra equation requires a regular marker. A branch can have none or several. The mesh normalization is a separate choice, notably for P65.
* **To move the circuit**, call the corresponding square system $G(w,p)=0$. Here $w=u$ or $(u,\beta)$ and $p$ contains the prescribed parameters. With $p=p_0+hd$, use the same matrix at every order,

$$
\boxed{G_w(w_0,p_0)w_j=-[h^j]G\left(\sum_{k<j} w_k h^k,p_0+hd\right).}
$$

This follows by equating coefficients. The analytic implicit function theorem gives a positive local radius at each regular root. In particular the first coefficient is $-G_w^{-1}G_p d$. It predicts the slope of a marked surface. Any compact regular path can be followed by local steps. A single Taylor polynomial need not reach its endpoint. The implementation uses a bordered null vector for the marked multiplier, which avoids subtracting nearly cancelling traces during prediction. A simple, transverse marker admits this representation with a locally chosen vector sign.

## Reading off the card

Write $b=1$ for direct closure and $b=2$ for a half period. The period is $b\sum t_i$. The orbit and signals follow from the same exponentials with the inverted second half when required. For each arc with actual start and end $U,V$, its time integral is $t_i c_i+A_i^{-1}(V-U)$. The symmetric mean vanishes. Check the motion in one or both outer regions, the full extrema of $x$ and all upward crossings of zero. Compare all outward hits, including inverses, to reject repetitions and distinguish a partner from a phase shift. A direct, asymmetric orbit always has an inverted partner. A reflection reverses knot handedness.

There are two ways to obtain the topology.

1. [Use only ranks](../research/chua_layer_atlas/VOLTAGE.md) of the voltage extrema and the speeds on cuts. For equal-direction strands put $H=(v_1^2-v_2^2)/2$ with $v=\dot x$. At a crossing of $(x,v)$, $H'=\alpha(z_1-z_2)\ne0$ in the strip. One certified sign of the depth at all possible crossings limits that pair to one exchange. A permutation then encodes the crossing information. Extra cuts are permitted. With just $-1,0,1$ this worked for all 38 tests, including 34,494 strand pairs. These ranks can be computed from the predicted orbit. They are additional data if starting directly from a waveform.
2. [Prove ambient isotopy to an integer polygon](../research/chua_layer_atlas/ISOTOPY.md). This works independently of the simple-strip hypothesis. The planar diagram specifies the knot even when simplification fails to produce a short name. The proof certifies the passage from the flow to that polygon. Name recognition uses separate diagram software. A [joint diagram](../research/chua_layer_atlas/LINKS.md) treats distinct cycles at identical parameters.

Knot type stays constant on each continuous branch of primitive embedded orbits. This follows by the local isotopy argument in the [finite-census proof](chua-finite-census.md). The number of maxima and upward returns also stays constant as long as all the corresponding zeros are simple. A change of rank alone is allowed.

## Coverage theorem and its limits

Use the [explicit parameter box and bounds](chua-orbit-bounds.md). Let $K$ count full-period voltage maxima. For **every** primitive hyperbolic attracting cycle in this box with transverse contacts at $x=-1,0,1$ and simple zeros of $\dot x$, the following scheme eventually gives a certified parameter patch containing that cycle. It uses no atlas family, parent, multiplier marker or chart. This is coverage in the limit, with no known last search level.

* At level $j$ grid the circuit parameters and both outward sections in $y,z\in[-103,103]$ at spacing $h=10^{-j}$. Round the search region outwards. For a fixed rational circuit one can skip the parameter grid. Use both section signs.
* Follow a trial state with affine propagators at times separated by $1/(j+4)$. Bracket each observed exit and bisect $4j+8$ times. Test every exterior/central prefix up to $4K$ flights, allowing $23K$ time units and one extra step per flight. The last side relative to the first sets $s$.
* For each trial use section boxes of radius $q=10^{-\lfloor j/2\rfloor}$ and circuit boxes of radius $h$. Require the interval proof below, including exactly $K$ peaks. Keep successes. Do this for successive levels. The [implementation](../research/chua_layer_atlas/section.py) streams trials. A full grid has prohibitive cost. In practice supply a section estimate, or use the discrete search to propose initial states.

**Why coverage holds.** Fix the actual orbit and a starting hit. Use nearest grid points. There are finitely many flights. On each, transversality gives a strictly monotone exit neighborhood and a strictly inward initial neighborhood. The remaining compact interior is separated from the other boundaries. Thus sufficiently small sampling steps detect the correct first exit. The state and time errors at all the observed hits are $O(h)$ by smooth dependence of each exit, with constants depending on this orbit. Here one uses arbitrary precision, with propagation rounding error per step $o(h/j)$ and bisection error $o(h)$. A wrong numerical sign at a trial time near the exit changes the bracketed estimate by at most the local rounding error divided by a positive lower bound on speed, in addition to the bisection tolerance. The strict period bound leaves enough steps. The code increases precision with $j$. The assertion is about the arbitrary-precision algorithm with convergent interval operations, subject to resource limits in an actual run.

Fixed-parameter Newton refinement preserves the $O(h)$ bound for a fixed number of steps. For the cyclic section equations the Jacobian tends to an invertible matrix. On the enlarged boxes the preconditioned center residual divided by $q$ is $O(h/q)$ and the derivative defect tends to zero. Hence the inclusion eventually passes. All distinct hits and the strict stability inequalities are separated. On sufficiently short time cells, the flight and event tests pass by strict velocity or acceleration and compactness. Subdivision tries alternative interior dyadic cuts to avoid placing an exact turn or crossing on a cut. A finite tree suffices at the limiting regular orbit. The trial budget grows with precision. Since $h=o(q)$, the certified graph contains the specified orbit at its original parameters. The construction also works for a fixed finite collection of disjoint sinks, using a common parameter grid. Their joint separation remains positive.

The result permits repetitions across patches. It gives no decision of nonexistence after a failed finite scan. At fixed $K$ there are only finitely many solution components and knot types in the stated box, by [restricted analyticity](chua-finite-census.md). That note gives a terminating alternative with an explicit positive margin, and an exact census under an exceptional-set hypothesis. Those exhaustive finite-cover algorithms are mathematical constructions. The large grids have not been exhausted.

## What was checked

The [reproduction guide and data](../results/chua-layer-forecast/README.md) separate discovery, prediction and verification.

* The 34 old representatives and four extra addresses were reconstructed from integer data. No continuous chart seeds are needed. The short codes were extracted from known records, so this part is reconstruction. In the [card comparison](../research/chua_layer_atlas/score.py), the signed voltage range selects the historical member of each asymmetric pair before checking the knot. A02, A04, E02 and E06 use the inverse. All 34 match. The maximum difference for the historical sampled voltage range is below $3.5\times10^{-15}$. The continuous extrema are enclosed separately. S/A/E/P labels, video order, colors, historical sampling coverage and mesh choices are metadata.
* On changing $(\alpha,m_0,m_1)$ by $(0.006,-0.00035,0.00027)$, order ten with 32 Cauchy nodes predicted 37 markers in one step and E09 in two. No nonlinear correction at the target was used in the forecasts. Independent interval checks gave a nearby exact marker with $|\Delta\beta|<3.73\times10^{-12}$ and coordinate, duration and $\beta$ errors below $2.45\times10^{-11}$. The printed forecast $\beta$ itself also passed a separate attracting-cycle test for all 38. At both ends of this parameter displacement the two polygon computations agree on the names. These are local results. They do not prove which continuation path connects the endpoints.
* For each of these 38 examples on each of the two slices, two zeros of a unit-multiplier equation were enclosed. Their assignment as adjacent stability boundaries relies on [numerical continuation](../research/chua_layer_atlas/WINDOWS.md). The separation of the two roots alone cannot certify stability throughout. A high-precision calculation gives numerical widths for all 115 previously published peak-search inputs.

### Higher precision

The linear estimate is useful for understanding sensitivity. For very narrow windows, the error can exceed the separation of the two neutral markers. The [higher-precision solver](../research/chua_layer_atlas/accuracy.py) expands the same matching equations through order 18 using 44 quadrature nodes and 110 decimal digits of working precision. It doubles the number of segments when necessary. The size of the final term is a step selection criterion. The error bound comes from a separate interval test at the destination.

Across [38 tests](../results/chua-layer-forecast/accuracy.json), the full decimal prediction differs from the independent marker by less than $8.15\times10^{-38}$ in $\beta$. The largest bound on any switching coordinate, flight time or $\beta$ is below $2.36\times10^{-37}$. Thirty-five examples used one segment. E11, E13 and E09 used 2, 4 and 32 respectively. Every printed forecast also passed the independent attraction test. These are endpoint results. The [reproduction guide](../results/chua-layer-forecast/README.md#high-precision-forecasts) explains how to check the stored intervals.

### Interval tests

For a square residual $G$, point center $c$, ideal coordinate radius $r$, parameter box $B$ and frozen approximate inverse $Y$, check

$$
\|YG(c,B)\|_\infty/r+\|I-YG_w(c+[-r,r]^n,B)\|_\infty<1.
$$

The preconditioned fixed-point map is a contraction into that cube for each parameter. Its derivative bound also forces $Y$ to be invertible. Interval evaluations use outward-rounded supersets. The independent fixed-$\beta$ check eliminates times by interval Newton on each first hit. The exact-marker check keeps every duration and adds the trace equation. A block exponential with upper-right block $\partial_\beta A$ differentiates each exponential, and products on both sides of each factor differentiate the trace. Both tests verify open-region membership, endpoint directions, primitivity and event counts. For $|\lambda|=1$ the result locates a neutral periodic orbit. It does not assert attraction there or classify a bifurcation by itself.

## A peak count can change inside a stable branch

A [second experiment](../results/chua-layer-forecast/challenge.json) used five short signed itineraries and no return charts. Four itineraries came from previously known peak-search examples. The search returned 49 base markers within its finite budget. Each was checked independently. The indices on the words label the source itineraries. Even the full peak count need not be the same for the returned solutions.

On the same displacement as above, 48 of the 49 gave verified attracting cycles at the predicted decimal settings. One required [higher-precision Taylor prediction](../research/chua_layer_atlas/precise.py). The original binary64 prediction for word12_1 missed the marker by only about $1.26\times10^{-12}$, yet failed the stability test. The higher-precision prediction gave an error below $7.82\times10^{-28}$ and passed. The original search left word14_23 unresolved. The [continuous branch check](../research/chua_layer_atlas/BRANCH.md) now explains why this marker stops. The stress test also produced $T(3,-8)$ and $T(2,5) \# T(3,-5)$, beyond the types on the original cards.

The [higher-precision rerun](../results/chua-layer-forecast/challenge-accuracy.json) covers all 48 successful displacements, including word12_1. Each passed both interval checks with $|\Delta\beta|<1.79\times10^{-34}$. For word14_23 the [adaptive procedure](../research/chua_layer_atlas/APPROACH.md) gives four verified partial displacements. The [path certificate](../research/chua_layer_atlas/BRANCH.md) connects these four exact markers to the initial orbit and the turn. No continuous choice of this marker from that start reaches the full displacement in increasing order.

The example word14_3 has 14 peaks at the start and 13 at the end. There is also a **local proof of the transition**, independent of how the endpoints are matched. Write $a$ for the fraction of the displacement and $h$ for time within flight 9, indexed from zero. Add $x'(h)=x''(h)=0$ to the marked equations $G(w,a)=0$, keeping $a,h$ free. The [interval calculation](../research/chua_layer_atlas/peak_event.py) encloses an attracting primitive solution at

$$
a\simeq 0.0461833387233249,\qquad \beta\simeq14.36972200494221,
\qquad h\simeq1.145720244752826 .
$$

The augmented and the original marked Jacobians are both nonsingular. Along the marked graph, differentiate $x'$ at fixed local time using $w_a=-G_w^{-1}G_a$. The [bounds](../results/chua-layer-forecast/peak-event.json) give $\partial_a x'>0.00334$ and $x'''>12.09$. Thus the local minimum of velocity crosses zero upwards. Two simple zeros of velocity disappear, removing exactly one maximum of voltage. The code checks the other flights and proves strict monotonicity on the rest of the critical flight by bounding velocity or using the sign of the third derivative between the test interval and the double zero. The open stability and regularity inequalities persist. The knot stays constant locally. Consequently a single peak count cannot label an entire connected stable family.

## The normalized surface can turn while the cycle still attracts

![The marker reaches a maximum displacement of about 43.725 percent while the orbit still attracts](../results/chua-layer-forecast/branch.svg)

For word14_23, free the path fraction $a$ and parametrize the marker by $\beta$. A [local interval proof](../research/chua_layer_atlas/FOLD.md) gives a strict maximum of $a(\beta)$ at

$$
a_*\simeq 0.43725085136402135,\qquad \beta_*\simeq14.554606941008953,
\qquad a''(\beta_*)\simeq -38021.723731 .
$$

Here the asterisk denotes this local extremum only. At the maximum a primitive orbit with 14 peaks still attracts. Near this point there are two nearby normalized solutions just below the maximum, one at the maximum and none just above it. At fraction 0.435 two separate normalized solutions are independently certified at $\beta\simeq14.55421616110$ and $14.55490433948$.

The [local inverse estimate](../research/chua_layer_atlas/APPROACH.md#a-local-inverse-with-explicit-bounds) turns that statement into a prediction. For $0<d=a_*-a\le1.87\times10^{-20}$ there are two solutions in the certified chart, one on either side of $\beta_*$. Each satisfies $\sqrt{d/19300}<|\beta-\beta_*|<\sqrt{d/18700}$. A hundredfold reduction in $d$ reduces both distance bounds tenfold.

For verification, let $Y=(u,a)$, $G(Y,\beta)=0$ and $J=G_Y$. A uniform contraction proves one local graph on a small closed $\beta$ interval. Solve $Jv=-G_\beta$ for its first derivative and $JY''=-D^2G[(v,1),(v,1)]$ for its second derivative. For a matrix polynomial $B_0+B_1h+B_2h^2$, place the three coefficients on the diagonal and two upper block diagonals of a triangular matrix. Multiplication then agrees with truncated polynomial multiplication through degree two, so exponentiating gives the first three Taylor coefficients of the exponential. This supplies the directional derivatives. The second derivative of $a$ is strictly negative throughout, while separate endpoint inclusions inside the original graph box give opposite signs of the first derivative. See the `fold` record in [challenge.json](../results/chua-layer-forecast/challenge.json).

A forecast that always returns a single normalized $\beta$ over the whole parameter rectangle would miss this behavior. The fixed-circuit equations remain regular. The proof is local. Continuation from the source to the small isolator is numerical, and other markers could exist elsewhere on the target slice.
