# Countably many global components of attracting cycles

Consider the lossless three-segment Chua circuit in the [atlas box](../../docs/chua-orbit-bounds.md), with $h_j=\alpha(1+m_j)$,

$$
9\le\alpha\le9.015,\qquad 14\le\beta\le14.7,\qquad
-1.30\le h_0\le-1.27,\qquad 2.57\le h_1\le2.58.
$$

**Theorem.** There are countably infinitely many connected components of the space of primitive strict sinks over this entire box, even allowing grazing contacts. The same cardinality holds after identifying inverse partners by central symmetry. Infinitely many components meet a single common parameter fiber, at suitable parameters arbitrarily near the [certified tangency](../../docs/chua-infinity-certificate.md).

For the first assertion we construct explicit families on the classical transect $\alpha=9$, $m_0=-8/7$, $m_1=-5/7$. For every sufficiently large integer $N$, one pair of inverse partners has $5N$ voltage peaks and linking numbers $(2N,2N)$. For every sufficiently large **odd** $N$ there is also a centrally symmetric cycle with the same counts, at other parameter values. The [width law](SCALING.md) proves existence of these windows and gives their asymptotic locations and widths. The simultaneous assertion uses a separate theorem in Section 5.

A projection to parameter space can hide these distinctions. The theorem counts components of **solutions**. It does not enumerate every component or give a sufficient test for equality from matching invariants.

The [finite-index theorem](../chua-finite-width/README.md) realizes the asymmetric pair for every $N\ge27$ and the symmetric branch for every odd $N\ge55$.

[Choose a torus knot of any size](../chua-torus/README.md) · [Infinitely many attracting knot types at one setting](../chua-torus-coexistence/README.md)

## 1. Which space is counted?

A point is a choice of parameters and a nonconstant periodic solution up to phase with its least period $T$. Both transverse Floquet multipliers must have modulus strictly less than one. Use the topology of parameters, period and the oriented $C^1$ loop $t\mapsto X(Tt)$ on the unit circle, modulo translations of $t$. Peak count and the order of diode contacts can change inside this space.

Here is an upper bound which needs no fixed itinerary. Even at contacts the finite-time flow near a nonconstant periodic orbit is continuously differentiable in initial data and parameters. To see this, at $x=\sigma=\pm1$ with $\dot x=0$ one has $\alpha y=h_0\sigma$. For time $t$ measured from contact the first nonzero term in $x-\sigma$ is

$$
\frac{\alpha\dot y(0)}{2}t^2\quad\text{if }\dot y(0)\ne0,\qquad
-\frac{\beta h_0\sigma}{6}t^3\quad\text{otherwise}.
$$

Indeed $y$ is twice differentiable with $\ddot y=\dot x-\dot y-\beta y$. Integrate $\dot x=\alpha(y-y(0))+O(|x-\sigma|)$ and use Grönwall's inequality to see that the error in $x$ is one order higher. Thus all contacts are isolated and finite on each compact time interval. For a perturbation of size $\varepsilon$ the finite-time state error is $O(\varepsilon)$ by Lipschitz continuity. Linearization in the active affine piece has error $O(\varepsilon^2)$ except where the original voltage is within $O(\varepsilon)$ of a switch. There the error is $O(\varepsilon)$ on a time set of measure tending to zero. Integration proves differentiability by the usual variational equation. Its coefficients vary continuously in $L^1$ by dominated convergence. This gives continuous differentiability, including at the contacts.

Take a transverse section at a regular point. The implicit function theorem for return to the section near $T$, then for the fixed point, continues a strict sink uniquely and continuously over a relative parameter neighborhood. The period remains primitive. Otherwise a sequence of smaller periods bounded by half the continued period would have a positive limiting subsequence giving an earlier return, since a local flow box excludes arbitrarily short returns. The section charts thus give local homeomorphisms to parameter space. Central symmetry of a cycle is locally constant, by uniqueness of the continuation when its inverse agrees up to phase and disjointness when it does not.

Each component therefore meets a rational parameter fiber, by taking a connected small relative neighborhood. Each fiber has at most countably many sinks, since distinct sinks have disjoint nonempty open basins in separable state space. This proves the upper bound also after taking the symmetry quotient.

## 2. Reference loops

Write $\Delta=h_1-h_0$ and use the field

$$
\dot X=A_{h_1}X+\Delta e_1\operatorname{clip}(x,-1,1),\qquad
A_h=\begin{pmatrix}-h&\alpha&0\\1&-1&1\\0&-\beta&0\end{pmatrix}.
$$

Let $-R$ be the real eigenvalue of $A_{h_1}$ and $r$ that of $A_{h_0}$. The [spectral brackets](../../docs/chua-orbit-bounds.md#spectrum) give $3.9<R<4$, $2.16<r<2.27$. With $p_h(z)=(z+h)(z^2+z+\beta)-\alpha z$ put

$$
\ell_h(\lambda)=\frac{(\lambda^2+\lambda+\beta,\alpha\lambda,\alpha)}{p'_h(\lambda)},\qquad
\ell=\ell_{h_1}(-R),\qquad
v=\left(1,\frac{h_1-R}{\alpha},\frac{\beta(h_1-R)}{\alpha R}\right)^T.
$$

The row $\ell_h$ is the first row of the spectral projector at the simple root $\lambda$. In particular $\ell v=1$. The positive outer equilibrium is $E=(1+q)(1,0,-1)^T$ with $q=-h_0/h_1$. Put $\rho=\ell E=\Delta\ell_x/R>0$. Every bounded complete trajectory satisfies

$$
u=\ell X,\qquad \dot u=-Ru+R\rho\operatorname{clip}(x,-1,1),\qquad |u|\le\rho
$$

by integration from the infinite past.

Define the oriented closed curve $L_+$ in this order.

1. From $Z=E-qv$ on $x=1$ follow the flow **backward** for $8/5$ units of time to $B$.
2. Join $B$ to $E+v$ by a straight segment.
3. Return straight to $Z$.

All points of the first and last pieces converge to $E$ in forward time, because the last piece lies on the outer stable eigenline within $x\ge1$. On the middle segment $\ell X>\rho$, since $\ell(E+v)=\rho+1$ and the box proof below gives $\ell B>\rho+0.058$. Thus no nonconstant periodic orbit meets any part of $L_+$. The proof also gives

$$
\nu X>0.025\quad\text{on }L_+,\qquad \nu=(1,143/200,53/100).
$$

Set $L_-(t)=-L_+(1-t)$. The two loops vary continuously with the parameters and stay in opposite open half-spaces. For a periodic orbit $\Gamma$ oriented by forward time define

$$
I(\Gamma)=(\operatorname{lk}(\Gamma,L_+),\operatorname{lk}(\Gamma,L_-)).
$$

Use the degree of $(s,t)\mapsto (L(t)-\Gamma(s))/|L(t)-\Gamma(s)|$. Only disjointness **between** the two curves is needed for this degree. A homotopy may have self-intersections. The integer pair is locally constant on the full solution space and hence constant on connected components through arbitrary changes of contacts. Inversion of $\Gamma$ swaps the entries, because the orientation change of ambient inversion cancels the reversal of the reference loop. The unordered pair descends to the symmetry quotient.

## 3. Uniform control of the backward branch

The branch can reach the opposite diode. The following enclosure avoids choosing on which side of a grazing the parameters lie. Write $X(t)$ for the backward solution, $C(t)=\exp(-tA_{h_0})Z$, $K(t)=\exp(-tA_{h_0})e_1$. As long as $x\le1$,

$$
X(t)=C(t)-\Delta\int_0^t K(t-s)[-1-x(s)]_+\,ds.
$$

[The interval calculation](../../research/chua_infinite_components/escape.py) subdivides $(\alpha,\beta,h_0,h_1)$ into $2\times30\times4\times2$ closed cells, and time into cells of length $a=1/80$. On $0<t\le3/4$ it proves $-1<C_x(t)<1$ using the negative derivative at the first endpoint and wherever the upper bound reaches one. Thereafter $C_x<1$ through $8/5$ and $K_x>0$ for all lags from zero to $8/5-3/4$. Thus the integral formula excludes a first return to $x=1$ up to $8/5$, even during an excursion into $x<-1$.

For later time cells $I_i$ let $\mu_{i-j}$ bound $\Delta a K_x$ on all nonnegative lags between $I_i$ and $I_j$, $j\le i$. Consecutive lag cells supply the bound for $j<i$ and the first lag cell for $j=i$. With $\mu_0<1$, upper bounds for $\sup_{I_i}[-1-x]_+$ follow recursively,

$$
z_i=\frac{\max(0,-1-\inf_{I_i} C_x+\sum_{j<i}\mu_{i-j}z_j)}{1-\mu_0}.
$$

Therefore $\ell B\ge\ell C(8/5)-\Delta a\sup|\ell K|\sum_i z_i$. For $\nu X$ on each cell use the corresponding convolution bound with the positive part of $\nu K$ and include the diagonal term. The margins for $\nu$ on the connecting segments follow by convexity including a check at $E+v$.

For reproduction the free solutions' first coordinate has the form

$$
x(t)=Ue^{-rt}+e^{ct}(D\cos\omega t+G\sin\omega t),\quad
c=(r+1+h_0)/2,\quad \omega^2=-h_0\beta/r-c^2,
$$

where $D=1-U$, $G=(x'(0)+rU-cD)/\omega$. For $K$ take $U=(\ell_{h_0}(r))_x$, $x'(0)=h_0$. For $C$ use $x'(0)=-Rq$, $x''(0)=qR(\Delta-R)$ and

$$
U=\frac{x''(0)-2cx'(0)+c^2+\omega^2}{r^2+2rc+c^2+\omega^2}.
$$

Recover $y=(h_0x-x')/\alpha$, $z=-x+y-y'$ for $\nu$. For $\ell$ multiply a mode $e^{\lambda t}$ in $x$ by $R\rho/(R-\lambda)$, from $(\ell X)'=R\ell X-R\rho x$ on a free backward middle flight. The implementation uses interval Newton refinement inside the spectral brackets and mean-value time enclosures.

## 4. Counting turns near the homoclinic connection

On the classical transect use $H_\beta$, the first downward crossing of $x=0$ from an upward crossing, followed by central inversion. Then $P_\beta=H_\beta^2$ is the ordinary upward first return. The [tangency certificate](../../docs/chua-infinity-certificate.md) supplies a saddle fixed by $H_\beta$, a local square in its centered $(u,s)$ coordinates, and 27 signed returns from the unstable to the stable graph at $\beta_*$. Include both infinite tails and the saddle. The resulting section set is compact.

[The chain check](../../research/chua_infinite_components/chain.py) repeats the enclosed returns for the full initial box $|u-a_0|\le10^{-14}$, $|s|\le8\times10^{-11}$, $|\beta-\beta_0|\le5\times10^{-14}$ with [stored centers](../chua-layer-infinity/connection-center.json). This initial box lies inside the local square. Together the local square and 27 image enclosures cover the complete connection, since both tails remain local. Each normalized half return follows five flights, middle, right, middle, right, middle, with verified transverse first crossings. For each flight, enclose $\dot x$ over consecutive time cells. Wherever it might vanish, $\ddot x$ has a strict sign constant over each run of uncertain cells. The endpoint speeds are nonzero. Sign changes between successive known speeds thus count all extrema. The five flight counts are $(2,1,1,1,0)$ for every half return. Inversion preserves total extrema. A complete orbit with $N$ upward returns has $10N$ alternating strict extrema and hence **$5N$ peaks**.

[The linking check](../../research/chua_infinite_components/verify.py) takes coordinatewise interval hulls over the same normalized time cell of each flight in all 28 enclosures and the saddle itself. Add the inverted cells for negative half returns. For $L_+$ the small tangency parameter interval allows a direct check that the backward arc stays in the middle after its start. Include the two closing segments. The verifier rounds a representative saddle and reference polygon to the $10^{-14}$ lattice, and enlarges each cell box to include its chord endpoints. Every one of the $950\times306$ mixed pairs of cell boxes has a disjoint coordinate. Thus simultaneous linear interpolation from any such periodic concatenation and its reference loop to the repeated saddle polygon and the reference polygon keeps the two curves disjoint. The interpolation uses the same normalized subdivision on each individual flight, so endpoints match across joins.

Compute the polygon degree by exact integer arithmetic. For mixed edge crossings in the $xy$ projection use half the sum of signs of $\det(d_{xy},e_{xy})$ times the sign of the first curve's height minus the second's. Here $d,e$ are their oriented edge vectors. This averages the two equal degree counts at the north and south poles. The verifier excludes ambiguous mixed crossings. Six of eight signs are positive, giving **$+2$** per ordinary saddle turn. By central symmetry the second linking number is the same.

All the required strict inequalities persist on some neighborhood of the complete connection, by compactness, transverse first crossings and continuous dependence. For the polygon test use the positive minimum separation of finitely many compact boxes, allowing small enlargements. For the extrema use their simplicity and the nonzero speeds away from them. Thus whenever **every** normalized half return of a periodic orbit lies in this neighborhood at nearby parameters, its peak and linking counts satisfy

$$
K=5N,\qquad I=(2N,2N).
$$

These counts are local to the specified itineraries. The obstruction to connecting solutions with different linking numbers holds throughout the four-dimensional box. A [further check of the same polygons](../chua-separation/README.md#the-infinite-family) gives the ordered cyclic word $(LLRR)^N$. By the [voltage interpretation of the word](WORD.md), every such strict sink has $J=4N$ outward crossings of the two outer equilibrium levels.

## 5. Two ways to obtain the lower bound

**Single excursions.** The [direct analytic argument](SCALING.md) produces a primitive signed sink for each sufficiently large signed period $p$, with all normalized half returns approaching the above compact set. For even $p=2N$ it gives inverse partners, each making $N$ upward returns. For odd $p=N$ the cycle is centrally symmetric with $N$ upward returns. Distinct values of $N$ force globally distinct components by the linking pair. At the same odd $N$, symmetry separates the two classes even though their pairs agree. This gives the lower bound without the simultaneous-sink theorem.

**Simultaneous sinks.** Independently, the [localized Newhouse–Robinson argument](../../docs/chua-basin-and-coexistence.md#3-proof-of-theorem-b) gives single parameters arbitrarily near the tangency with infinitely many coexisting strict sinks of $P_\beta$ whose complete orbits stay in an arbitrarily small prescribed neighborhood of its homoclinic orbit and saddle. Choose it small enough that the intermediate signed returns also lie in the neighborhood of Section 4, by continuity of $H_\beta$. All these orbits have transverse contacts. The [fixed-peak finiteness theorem](../../docs/chua-finite-census.md) bounds their number at each fixed $K$. Thus $N$ is unbounded, and the same fiber meets infinitely many globally distinct components. This argument specifies no decimal coexistence parameter and makes no assertion of infinite coexistence exactly at $\beta_*$.

## Reproduction

Run at repository root with assertions enabled.

```bash
python -m pip install -r research/requirements/certificate.txt
python -m research.chua_flights.certify_chua_homoclinic_tangency --digits 100
python research/chua_infinite_components/verify.py
python research/chua_infinite_components/verify.py --digits 90 --rate 100
python -m unittest discover -s research/chua_infinite_components
```

The first calculation supplies the [tangency inputs](../chua-layer-infinity/README.md). The second produces [certificate.json](certificate.json) on standard output. The last uses a different mesh with $1124\times360$ mixed pairs and returns the same link, extrema and constant bounds. Mesh changes can fail if a projection is nongeneric or an enclosure is too coarse. Such failure is inconclusive.

The tests check the signs of both orientations of a Hopf link, rejection of geometric degeneracies and an insufficiently subdivided parameter box, and the published width constants. The bounds use FLINT/Arb and exact integer crossing signs. Floating point selects polygon vertices only, with each selected vertex explicitly included in the certified hull. The analytic proofs, the imported coexistence theorem and the link between the mathematical statements and Python are outside any formal verification.
