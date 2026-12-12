# Continuing a Chua orbit through a diode contact

A tangency can change the number of switches. Can it split a layer while the orbit still attracts strictly? **Every primitive cycle with both transverse multipliers inside the unit disk continues uniquely through such a contact, locally and up to phase.** Its knot is unchanged. Individual flight times can lose differentiability even though the flow remains continuously differentiable.

The key estimate is uniform over all starting states. The time spent within distance $\varepsilon$ of either switch is at most $18\lceil6T\rceil\varepsilon^{1/3}$ on any interval of length $T$. The exponent $1/3$ is sharp for the first derivative of the flow. This gives a way to enclose the derivative without knowing the switching sequence.

[Run the interval calculation](#interval-checks-at-two-contacts) · [Code](../../research/chua_contact/contact.py) · [Replay data](contacts.json) · [Periodic-orbit bounds](../../docs/chua-orbit-bounds.md)

## Equations and scope

Write $X=(x,y,z)$ and $p=(\alpha,\beta,h_0,h_1)$, with $h_j=\alpha(1+m_j)$ and zero inductor loss. Put $c(x)=\operatorname{clip}(x,-1,1)$ and $g(x)=h_0 c(x)+h_1(x-c(x))$. The field is

$$
F(X,p)=(\alpha y-g(x),\ x-y+z,\ -\beta y).
$$

For the flow estimates take the enlarged box

$$
8\le\alpha\le10,\quad 13\le\beta\le15,\quad
-3/2\le h_0\le-1,\quad 2\le h_1\le3.
$$

It contains the [atlas box](../../docs/chua-finite-census.md) in its interior. All norms are maximum norms or their induced matrix norms. Each state Jacobian has norm at most 15. Continuity across the switching planes gives the same global Lipschitz bound, and uniqueness holds in both time directions. The three equilibria have $x=0$ or $x=\pm(1-h_0/h_1)$, $y=0$, $z=-x$. None lies on a switching plane.

## A uniform bound on contacts and extrema

On any nonconstant solution, **at most two zeros of $\dot x$ occur in any closed interval of length $1/6$**. In particular there are at most three contacts with each of $x=1$ and $x=-1$ there.

To prove this, put $u=\dot x,v=\dot y,w=\dot z$. These velocities are absolutely continuous on compact intervals and satisfy almost everywhere

$$
u'=-h(t)u+\alpha v,\quad v'=u-v+w,\quad w'=-\beta v .
$$

Here $h$ equals the current slope. At a threshold use either slope. The derivative of the scalar voltage vanishes almost everywhere on any level set of positive measure, so the equation for $u$ holds even before proving contact isolation.

Suppose $u$ has three distinct zeros, and restrict to the span between the first and last, of length $\ell\le1/6$. Multiplying $u$ by $\exp(\int h)$ gives a continuously differentiable function with derivative $\alpha\exp(\int h)v$. Thus $v$ has two zeros. Applying the same argument to $e^t v$ gives a zero of $u+w$. Denote the suprema of $|u|,|v|,|w|$ on the span by $U,V,W$. Integrating from the nearer endpoint for $u$, from the zero of $u+w$ for $w$, and from any zero of $v$ for $v$ gives

$$
U\le10(\ell/2)e^{3\ell/2} V\le\tfrac{10}{9}V,\qquad
W\le U+\tfrac52 V,\qquad
V\le \ell e^\ell(U+W)\le\tfrac15(U+W).
$$

The rational constants follow from $e^s\le 1/(1-s)$ for $0\le s<1$. Substitution gives $V\le17V/18$. All three velocities vanish and uniqueness forces equilibrium, a contradiction. Rolle's theorem now gives the contact bound. In particular a time interval of length $T>0$ needs at most $6\lceil6T\rceil+1$ affine pieces, counting even a subdivision at every touch.

### What changes at a contact?

At $x=\sigma=\pm1$, a vanishing $u$ implies $y=h_0\sigma/\alpha$. Measure time from this event.

- If $v\ne0$, then $x-\sigma=\alpha v(0)t^2/2+O(|t|^3)$. This is an isolated touch and a strict extremum.
- If $v=0$, then $w=-\beta h_0\sigma/\alpha$ and $x-\sigma=-\beta h_0\sigma t^3/6+O(|t|^4)$. This crossing points outward and is not an extremum.

These expansions follow on both sides by the affine equations and the contact bound. The leading coefficients are independent of the slope selected at the boundary. Away from the switches a zero of $u$ is likewise simple if $v\ne0$. If $u=v=0$, then $w\ne0$ on a nonconstant solution, so $u$ has a quadratic zero and $x$ is locally monotone. Strict maxima and minima alternate. An isolated stationary inflection contributes neither.

### Fixed period and fixed peak count

At any finite period bound, the flow, its derivative and primitive-cycle records are definable in the real field with restricted analytic functions on bounded boxes. Indeed, use the contact bound, permit closed region membership, impose the affine solutions on each piece, and quantify over times to enforce region membership and least period. Merge adjacent pieces in the same region if desired. The variational equation below is affine on each lifted piece in the state and first derivatives for fixed parameters. Its transition coefficients are analytic functions of the times and parameters, including at a zero time. This also follows by differentiating each affine propagator with its duration held fixed. The finite concatenation therefore covers contacts with no lower bound on speed or flight time. See [the finiteness argument](../../docs/chua-finite-census.md#2-why-the-number-of-windows-and-types-is-finite) for the use of this definability.

Restrict now to the smaller atlas box of the [orbit bounds](../../docs/chua-orbit-bounds.md). The same estimates $N\le4K$, $2/15<P<23K$, $\|X\|_\infty<103$ hold **including tangencies**. Use only changes of affine region as flight boundaries. Every inward crossing is transverse, while a cubic outward crossing has the same direction of motion on both sides. A touch inside a closed flight counts as an extremum. Each exterior visit still has a strict extremum, and each true crossing contributes none. Thus the number of exterior visits is at most $2K$. Neither the spectral estimate for each affine flight nor the period and coordinate bounds require a nonzero endpoint velocity. A trajectory confined to a single closed region cannot be a nonconstant cycle by the spectra on that box.

## Time spent near the switches

For any trajectory on a time interval $I$ of length $T$, including an equilibrium, set

$$
M_T(\varepsilon)=\min\{T,\ 18\lceil 6T\rceil\varepsilon^{1/3}\}.
$$

Then the measure of $\{t\in I:\ ||x(t)|-1|\le\varepsilon\}$ is at most $M_T(\varepsilon)$.

Partition $I$ into at most $\lceil 6T\rceil$ intervals of length at most $1/6$. There are at most three monotone pieces on each, allowing a constant piece at equilibrium. For one piece and one sign $\sigma$, the time set $|x-\sigma|\le\varepsilon$ is an interval. Let its length be $L>0$. Write $f=x-\sigma$ and $a=g(x)-g(\sigma)$, so $|a|\le3\varepsilon$. With $D=d/dt$, elimination of the two remaining coordinates gives the distributional identity

$$
(D^3+D^2+(\beta-\alpha)D) f + (D^2+D+\beta)a=-\beta h_0\sigma .
$$

Indeed $Df+a=\alpha y-g(\sigma)$ and $(D^2+D+\beta)y=Dx$. The identity also holds across changes of slope.

Test with the convolution of three uniform probability densities of width $L/3$, translated to the chosen interval. The test function has integral one. Its derivatives of orders $j=1,2,3$ have total variation as measures at most $(6/L)^j$, by differentiating $j$ different factors. For a smooth test, first use a slightly shorter interval inside the original one and smooth by a compact probability kernel. Then pass to the limit. The resulting bound is

$$
13 L^3 \le \beta|h_0| L^3
\le\varepsilon\left(216+144 L+60 L^2+45 L^3\right)
<351\varepsilon
$$

for $0<L\le1/6$ and $\varepsilon>0$. Thus $L<3\varepsilon^{1/3}$. Summing over both signs and the three pieces proves the claim. At $\varepsilon=0$ the contact count suffices.

## A computable first derivative through every contact

For the flow $\Phi_t(X_0,p)$ let $Q=(X_0,p)$. Write

$$
A=\begin{pmatrix}-h&\alpha&0\\1&-1&1\\0&-\beta&0\end{pmatrix},\qquad
B=\begin{pmatrix}y&0&-c(x)&-(x-c(x))\\0&0&0&0\\0&-y&0&0\end{pmatrix},\qquad
\widehat B=(0_{3\times3}\ B).
$$

The derivative $J=D_Q\Phi_t$ exists and satisfies

$$
J'=A J+\widehat B,\qquad J(0)=(I_3\ 0_{3\times4}).
$$

There is no jump matrix at a touch, a transverse switch or a cubic crossing. The time derivative is $F(\Phi_t,p)$.

Here are explicit bounds. Take $E\ge e^{15T}$, $R\ge1$ at least $E$ times the largest initial norm under consideration, and $G=E(1+2RT)$. For $|t|\le T$ the state norm is at most $R$ since $F(0,p)=0$. Also $\|B\|\le2R$, and $B$ has Lipschitz constant 2 in $X$ since $c(x)$ and $x-c(x)$ are both nondecreasing. At two inputs a distance $d$ apart, Grönwall's inequality gives $\|\Delta X\|\le Gd$ throughout the trajectory. The linear variational solution has norm at most $G$.

Whenever the two choices of region differ, the first trajectory lies within $Gd$ of a switch. For fixed $p$ the error of linearizing $F$ at $X$ is zero within a region and at most $5\|\Delta X\|$ across regions. Parameter dependence is exactly affine at fixed $X$, with the mixed error bounded by $2d\|\Delta X\|$. Integrating the remainder gives

$$
\|\Phi_t(Q+\Delta Q)-\Phi_t(Q)-J(t)\Delta Q\|
\le E G d\left(5 M_T(Gd)+2Td\right).
$$

This proves differentiability. For continuity subtract the two variational equations. The difference in $A$ has norm at most $2d$ plus 5 on the set of possible mode changes. The resulting estimate is

$$
\boxed{\|J(t,Q+\Delta Q)-J(t,Q)\|
\le E\left(4TGd+5G M_T(Gd)\right).}
$$

For fixed parameters and derivatives with respect to the state alone, take $G=E$ and drop the $d$ term outside $M_T$. This version is independent of the initial norm. Time changes contribute at most $(15G+2R)|\Delta t|$ to the change in $J$. The time derivative itself varies by at most $(15G+2R)d+225R|\Delta t|$. These estimates prove joint $C^{1,1/3}$ regularity on bounded sets. They hold for negative times by reversing the field.

### Why the exponent cannot be improved

Start at the cubic contact $X_0=(1,h_0/\alpha,h_0/\alpha-1)$ and take a sufficiently small fixed $T>0$. The reference orbit stays in $x>1$ on $(0,T]$. Perturb only its initial voltage by $-d$, with $d>0$. Uniformly for small $t\ge0$, the new voltage satisfies

$$
x_d(t)-1=c_3 t^3-d+O(t^4+td),\qquad c_3=-\beta h_0/6>0 .
$$

The $O(td)$ bound follows by integrating the difference in velocities, which is at most $15e^{15t}d$. If $a=(d/c_3)^{1/3}$, the total time $L_d$ in the middle region is $a+O(a^2)$. In fact the sign is negative up to $a-Ca^2$ and positive after $a+Ca^2$ for a large fixed $C$. On $[0,2a]$ this follows by dominance of $c_3(t^3-a^3)$ outside the stated band. On $[2a,T]$ shrink $T$ so the remainder is dominated by $t^3$.

Liouville's formula for the state derivative $U_d=D_{X_0}\Phi_T(X_0-de_1,p)$ then gives the exact difference

$$
\log\det U_d-\log\det U_0=(h_1-h_0)L_d .
$$

The logarithmic determinant is smooth near $U_0$. An exponent greater than $1/3$ would contradict this asymptotic. The corresponding example at an exterior quadratic touch with $v(0)>0$ has $L_d=(2d/(\alpha v(0)))^{1/2}+O(d)$ by the same calculation with a square. Thus contact order affects how quickly the derivative can change.

### Consequence for layers

Choose a transverse plane through any regular point of a periodic orbit. A coordinate plane translated to its value there works when that velocity component is nonzero. Use the implicit function theorem for the plane hit near one least period. The resulting local Poincaré map is $C^1$ even if that flight contains tangencies. At a strict sink $I-DP$ is invertible, so another implicit function theorem gives a unique nearby periodic solution up to phase for all nearby parameters. By compactness, the reference trajectory stays separated from its initial point away from the beginning and end of the period. A local transverse section handles those ends. This preserves the least-period convention. Continuity also preserves strict attraction and the [ambient isotopy class](../../docs/chua-finite-census.md#5-turning-a-verified-orbit-into-a-knot-or-link-diagram).

The unchanged knot and the local continuation are independent of the chosen section. The itinerary, peak count and any labels based on the ordering of observed extrema may change. These local statements alone give no test for whether two distant continuation patches belong to the same component.

## An enclosure algorithm with a convergence bound

For an exact rational implementation, take $E=3^{\lceil15T\rceil}$ or a tighter rational upper bound. Use a uniform Euler step of size $a=T/n$ for the state and the variational equation, evaluating both at the left endpoint of each step. Either slope may be used at a sampled contact. Fix $T>0$, reversing the field for negative time. The exact and discrete states are bounded by $R$, and the discrete derivative by $G$, since $(1+15a)^n\le E$.

The state error at a node is at most $15Ra(E-1)/2$. This follows by summing the local truncation bound $225Ra^2/2$ with factors $1+15a$. The distance from the left Euler sample to any point of the exact trajectory in its time slab is at most $\eta=15RaE$. Consequently the total time on which the selected slopes may disagree is at most $M_T(\eta)$. The final error of the discrete variational solution satisfies

$$
\|J(T)-J_n\|\le E\left(15Ta(15G+2R)+5G M_T(\eta)+2T\eta\right).
$$

Indeed interpolate the discrete variational solution linearly. Its distance from a left value is at most $a(15G+2R)$. The three terms bound the integrated residual from interpolation, a wrong mode and the variation of $B$. Grönwall's inequality gives the displayed bound. The endpoint time derivative follows from the field. Evaluate at a rational center and add the input moduli above for boxes. These bounds shrink under refinement, without any test for an exact tangency. They can be extremely conservative for long periods.

## Interval checks at two contacts

The [Arb implementation](../../research/chua_contact/contact.py) uses faster local tests. For a step of signed length $d$, the distance from its starting state is bounded by $|d|e^{15|d|}\|F(X,p)\|$. Three interval Picard substitutions refine this tube. In a single affine region a matrix exponential propagates the state. Four block exponentials give its parameter derivatives. If a tube can meet a switch, write $A_*,B_*$ for interval hulls over the tube. For the local state and parameter derivatives $U,V$, started at $I,0$, the program uses

$$
\|U-I-d\overline A\|\le r,\qquad
\|V-d\overline B\|\le r\sup_{\rm tube}\|B(X)\|/15,\qquad
r=(15|d|)^2 e^{15|d|}/2.
$$

Here the bars are the true time averages, enclosed in $A_*,B_*$. For the remainder use $\|B(X)\|=|x|+|y|$ since the clipped voltage and its excess have the same weak sign. These estimates follow by integrating $A(U-I)$ and $AV$ with the norm bounds on $A,B$. The state update uses $X+dF(X,p)+(d^2/2)A_*F_*$ since $X''=AF$ almost everywhere. All input boxes use outward rounding. This implementation supplies enclosures on success. The rational Euler argument above supplies an independent convergence guarantee in principle.

Use Python 3.12 with python-flint 0.9.0. From the repository root run

~~~sh
python research/chua_contact/contact.py
python -m unittest discover -s research/chua_contact
~~~

For $p=(9,100/7,-9/7,18/7)$ and $T=0.01$, take initial $x=1$, $y=-1/7$. Choose $z=-1$ for an exterior quadratic touch and $z=-8/7$ for the cubic crossing. Expand all eight inputs independently by $\pm10^{-15}$. The [interval results](contacts.json) use 80 decimal digits. The widths below are upward bounds across the output components.

| Nominal contact | Slabs | Mixed slabs | State width | Width of any Jacobian entry |
|---|---:|---:|---:|---:|
| Quadratic | 16 | 2 | $7.82\times10^{-9}$ | $4.91\times10^{-3}$ |
| Quadratic | 1024 | 2 | $4.34\times10^{-14}$ | $7.36\times10^{-5}$ |
| Cubic | 16 | 3 | $1.08\times10^{-8}$ | $7.38\times10^{-3}$ |
| Cubic | 1024 | 3 | $4.79\times10^{-14}$ | $1.11\times10^{-4}$ |

Use `enclose(state, parameters, duration, steps)` with rational strings or Arb balls. The output comprises the three state coordinates, the Jacobian with columns $x_0,y_0,z_0,\alpha,\beta,h_0,h_1,t$ and the number of slabs whose mode could not be separated. A mixed slab can contain several events or no event at all.
