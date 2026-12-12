# A periodic orbit that survives the end of a forecast

What happens when a prediction for Chua’s circuit fails, even at high precision? For one of the 49 stress tests the answer is geometric. The attracting orbit survives. The condition used to select its position in the window turns back.

![Displacement fraction versus beta for the selected 14-peak orbit. The marked branch reaches 43.725% of the requested change.](../../results/chua-layer-forecast/branch.svg)

## The result

Take the direct orbit **word14_23** from the [original experiment](../../results/chua-layer-forecast/challenge.json) at $\beta\simeq14.5407456749548865$. Keep its transverse multiplier $-1/2$ fixed. Let $a$ run from zero toward one along

$$
(\alpha,m_0,m_1)=(9,-8/7,-5/7)+a(0.006,-0.00035,0.00027),\qquad \gamma=0 .
$$

There is a continuous marked branch from that starting orbit to

$$
a_*\simeq0.43725085136402134733,\qquad
\beta_*\simeq14.55460694100895273881 .
$$

Along this arc $a$ increases strictly with $\beta$. The orbit remains primitive and attracting, with 14 voltage maxima and four upward returns through $x=0$ per period. The [four partial predictions](APPROACH.md) meet this same arc at their exact markers. At its end $a$ has a strict local maximum. **No continuous choice of this marker from this start reaches $a=1$ with $a$ increasing.**

This resolves the loss of the forecast on the prescribed path. The result allows other orbits at $a=1$, a different choice of multiplier and paths that change direction. The [local square-root bounds](APPROACH.md#a-local-inverse-with-explicit-bounds) quantify the approach from both sides of the maximum.

## Why the conclusion follows

A first test could simply compare two accurately computed orbits. That would leave open whether the solutions lie on the same branch. Here the calculation encloses a continuous curve between them. The independent variable is $\beta$, since it can still increase when $a$ turns.

The [first calculation](branch_path.py) covers the path with 458 overlapping intervals in $\beta$. Each carries a unique local solution of the matching equations in a specified neighborhood. At each join the two enclosures contain a common exact solution. A derivative test gives $a'(\beta)>0$ up to the final neighborhood, where the [inverse calculation](fold_inverse.py) establishes the sign on both sides of the turn. A [second calculation](CONTINUATION.md) uses 230 intervals and a different set of equations for the multiplier. Both calculations share the flight tests and local fold argument.

Fix a phase at an outward switch. Transversality preserves the ordered flight description locally. The strict slope and local uniqueness force any continuous continuation in increasing $a$ from the selected start to coincide with this arc up to $a_*$. A first departure would violate local uniqueness. At the maximum every sufficiently close marked solution has $a\le a_*$. Continuity therefore excludes any continuation through the maximum in increasing $a$.

## How to verify a segment

### Match the modes separately

For one affine flight let $h=\alpha(1+m)$ use the slope in that region. For each eigenvalue $r$ the characteristic equation and a left eigenvector are

$$
p(r)=(r+h)(r^2+r+\beta)-\alpha r=0,\qquad
L_r=(1,r+h,(r+h)/r).
$$

A bracket and interval Newton enclose the real root. The remaining pair follows from the trace and determinant. The checks separate the three roots and their real parts from zero. Writing $c$ for the equilibrium of the affine extension and $t$ for the duration, take the endpoints $U,V$ in forward order for a decaying mode and reverse order for a growing mode. With the corresponding $\epsilon=1$ or $-1$, impose

$$
e^{\epsilon rt}L_r(U-c)=L_r(V-c).
$$

Use the real root and both real components of one complex equation. These are exactly the three [flight matching equations](../../docs/chua-layer-forecast.md#the-rule) in a different basis. Every scalar exponential in this representation has modulus below one.

Adjoin their variation in the two section coordinates and each flight duration, keeping the circuit fixed. At the closing seam the final section variation must equal $-1/2$ times the first. Normalize the variation of the fourth flight duration to one. The resulting 121 unknowns consist of 60 flight coordinates, $a$ and 60 variations. The nonzero variation gives a transverse eigenvector because the crossings are transverse. The product of the two transverse multipliers is $D=\exp(\sum_i t_i\operatorname{tr}A_i)$. The interval test $0<D<1/2$ proves attraction.

The [flight verifier](flight_bounds.py) expresses voltage relative to equilibrium as one real exponential and a damped or growing sinusoid. It evaluates the real mode from the endpoint where it has larger magnitude. On the rescaled time interval it isolates all zeros of the velocity by interval signs and strict monotonicity of the exponentially rescaled velocity. Interior values at the extrema prove first exits. Their signs give the zero crossings. Separation of the outward hits excludes repetitions and half-period inversion.

### Enclose a graph and its slope

Call the enlarged system $G(y,\beta)=0$. Use center $y_0$, tangent estimate $v$, numerical preconditioner $C$ and a symmetric coordinate box $Z$ of radii $r_i$. For $|u|\le H$ test the tube

$$
\beta=\beta_0+u,\qquad y=y_0+uv+z,\qquad z\in Z .
$$

On this tube enclose $E=I-CG_y$ and $A=C(G_\beta+G_yv)$. The weighted maximum norm divides each coordinate by $r_i$. Check $EZ\subset\operatorname{int} Z$ and

$$
-CG(y_0,\beta_0)-[-H,H]A+EZ \subset\operatorname{int} Z .
$$

Integrating along the center line bounds its residual. The second inclusion gives invariance and the first gives uniform contraction. Interval arithmetic can reverse the overall sign in the inclusion because the box is symmetric. For the slope error $e=y'-v$ one has $e=-A+Ee$. A separate inclusion of $-A+E(Z/H)$ inside $Z/H$ bounds $e$ and hence the sign of the $a$ component of $y'$.

### Join the graphs

At each new center a sharper contraction puts the root in $10^{-7}Z$. The calculation requires this entire smaller box to lie strictly inside the preceding tube at the new center's $\beta$. This proves equality there. Each pair of consecutive blocks shares an independently verified marker. To attach its eigenvector, replace one row of the singular variation system by the normalization and verify invertibility. The known eigenvalue ensures a nonzero kernel vector. Invertibility forces its normalizing component to be nonzero, so the normalized vector solves the original equations.

The last tube contains the stationary solution and its center lies less than $10^{-12}$ in $\beta$ below the maximum. The inverse chart covers the remaining interval. Its solutions agree with this tube at the stationary point, then throughout the overlap by continuity and local uniqueness. The inverse chart supplies the last slope sign.

## Reproduce the calculation

Follow the [installation and seed instructions](../../results/chua-layer-forecast/README.md#start-with-integer-input-only). Run in the directory containing the programs with assertions enabled.

~~~sh
python challenge.py seeds --jobs 3 >/tmp/challenge.json
python branch_path.py /tmp/challenge.json --jobs 4 >/tmp/branch-path.json
python continuation.py /tmp/challenge.json --jobs 4 >/tmp/continuation.json
python plot_branch.py --path /tmp/branch-path.json --out /tmp/branch.svg
~~~

Compare the [first summary](../../results/chua-layer-forecast/branch-path.json) and the [second summary](../../results/chua-layer-forecast/continuation.json). The plotted polyline uses numerical chart centers. Recomputing the interval inclusions verifies the continuous result.
