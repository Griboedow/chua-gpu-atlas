# A second homoclinic tangency in Chua's circuit

On the classical line $\alpha=9$, $m_0=-8/7$, $m_1=-5/7$, $\gamma=0$, a five-peak asymmetric saddle has a quadratic homoclinic tangency at

$$
14.30791557170638 < \beta_* < 14.30791557170649 .
$$

The contact unfolds transversely with $\beta$. The ordinary upward return has **two negative multipliers**, one close to $-1.72520726$ and the other about $-1.69\times10^{-9}$. This saddle differs from the [symmetric one near 14.3063591](../../docs/chua-infinity-certificate.md).

One excursion followed by local returns produces the [alternating series of words](../../docs/chua-word-prediction.md#two-series-with-the-same-counts). Below we prove the counts and the word for any orbit making this passage. The contact certificate addresses the real flow. Recognizing the spatial knot also requires control of the strands between section hits.

[Interval certificate](certificate.json) · [Decimal centers](center.json) · [Return map](../../research/chua_torus_saddle/torus_saddle.py) · [Checks](../../research/chua_torus_saddle/verify.py)

## Which return?

On $x=0$, $y>0$, follow a trajectory to the next downward crossing and reverse the signs of all coordinates. This defines $H_\beta$. Central inversion commutes with the flow, so $P_\beta=H_\beta^2$ is the ordinary upward first return. We use $P_\beta$ throughout. Each $H_\beta$ step in signed coordinates has five successive flights in the central, exterior, central, exterior and central regions, ending respectively on $x=1,1,1,1,0$.

For each flight the [interval map](../../research/chua_flights/chua_interval_map.py) encloses the time by interval Newton, bounds both state and parameter derivatives by implicit differentiation of the event condition, and checks strict regional inequalities on the open flight. The endpoints are transverse. Normalized time covers include the two endpoint collars. Thus the intended analytic branch is valid despite the change of Jacobian at each switch. The excursion has 220 flights. The 100-digit run used 20,783 accepted time cells for their region checks alone.

For clarity, write $A$ for the $2\times3$ Jacobian of the first $H_\beta$ with respect to $(y,z,\beta)$ and $C$ for that of the second, evaluated at the first image. Append $(0,0,1)$ as a third row to $A$ to obtain $T$. With Hessians $B_i,D_i$ of the two steps, the return derivative and Hessians used here are

$$
DP=CT,\qquad D^2P_i=T^{\mathsf T}D_iT+\sum_{j=1}^2 C_{ij} B_j .
$$

## The saddle and its invariant graphs

Use the exact decimals $a_0,\beta_0,V$ from [center.json](center.json), with $a_0\approx 5.1463538\times10^{-8}$ and $\beta_0\approx14.307915571706431$. Uniformly for $|\beta-\beta_0|\le5\times10^{-14}$, the [Krawczyk calculation](../../research/chua_flights/certify_chua_saddle.py) gives a unique fixed point $p(\beta)$ of $P_\beta$ in the certified box of radius $10^{-8}$ near $(0.235875625158,-0.444585854717)$. Both the strict inclusion and contraction are checked. The multipliers and determinant there obey

$$
-1.725208<\lambda<-1.725207,\qquad -3\times10^{-9}<\nu<-10^{-9},
\qquad 2\times10^{-9}<\lambda\nu<4\times10^{-9}.
$$

In $(u,s)=V^{-1}((y,z)^{\mathsf T}-p(\beta))$ let $(F,G)$ denote the centered map. The matrix $V$ is fixed, with exact decimal entries. No exact diagonalization is needed. On $|u|,|s|\le7\times10^{-8}$ the following bounds hold.

| Quantity | Upper bound |
|---|---:|
| $F_u$ | $-1.7247$ |
| $\lvert F_s\rvert$ | $0.00025$ |
| $\lvert G_u\rvert$ | $0.00047$ |
| $\lvert G_s\rvert$ | $0.00027$ |
| Absolute values of state Hessian entries | $4300$ |
| Absolute values of centered parameter derivatives | $0.00019$ |

The verifier intersects the direct state derivative enclosure with the value at the origin plus the state Hessian bound integrated over the segment to the argument. For the parameter derivatives it uses vanishing at the centered origin and the mixed Hessians. The [graph-transform inequalities](../../docs/chua-infinity-certificate.md#3-bounds-on-the-exact-invariant-manifolds) now apply to $P$. The stable graph $u=\chi(s,\beta)$ and unstable graph $s=\psi(u,\beta)$ pass through zero. Their slopes, second state derivatives and first parameter derivatives have absolute bounds $0.001$, $3000$ and $0.0003$, respectively. Here are the outward-rounded upper estimates after one graph transform.

| Estimate | Unstable | Stable |
|---|---:|---:|
| Slope | 0.000273 | 0.000146 |
| Contraction in graph values | 0.000271 | 0.580 |
| Curvature | 1451 | 2501 |
| Parameter derivative | 0.000191 | 0.000285 |

Both transformations cover the required graph domains. Thus iteration from zero graphs and smooth dependence of the invariant manifolds give the stated bounds for the exact graphs.

## A return to the stable graph

Starting at $(u,s)=(a,v)$, take 22 iterates of $P_\beta$ and call the centered result $(U,S)$. Test

$$
|a-a_0|\le10^{-14},\qquad |v|\le6\times10^{-11},\qquad
|\beta-\beta_0|\le5\times10^{-14}.
$$

This includes $v=\psi(a,\beta)$ by the slope bound. The first iterate already has $|u|>8.87\times10^{-8}$ and the final $|S|$ is below $1.1\times10^{-11}$. The [composition](../../research/chua_flights/chua_interval_connection.py) encloses second derivatives in moving linear frames. Numerical QR only chooses the frames. Changes of frame and inversions use ball arithmetic. Centered Taylor bounds are intersected with direct enclosures.

Consider the normal gap
$$
g(a,\beta)=U(a,\psi(a,\beta),\beta)
 -\chi(S(a,\psi(a,\beta),\beta),\beta).
$$
The [shared verifier](../../research/chua_flights/certify_chua_homoclinic_tangency.py) includes the graph values and derivatives in every sign test, using the [gap formulas](../../docs/chua-infinity-certificate.md#4-a-global-return-of-the-exact-unstable-graph).

| Test | Certified bound |
|---|---:|
| $g$ on the lower $\beta$ face | $<-8.5\times10^{-14}$ |
| $g$ on the upper $\beta$ face | $>8.5\times10^{-14}$ |
| $g_a$ on the lower $a$ face | $<-0.041$ |
| $g_a$ on the upper $a$ face | $>0.041$ |
| $g_{aa}$ throughout | $(4.7,4.9)\times10^{12}$ |
| $g_\beta$ throughout | $(2.086,2.088)$ |

There is a unique interior minimum for each parameter. Its value has derivative $g_\beta>0$ and changes sign. At its unique zero both $g$ and $g_a$ vanish. The nonzero second derivative proves quadratic contact, since the iterated transverse return is a local diffeomorphism and preserves regular curves. The positive parameter derivative gives a generic unfolding. The departure and arrival tests put the two tails on the local unstable and stable graphs, proving a nontrivial homoclinic connection. Uniqueness concerns this box and this excursion.

## From 22 returns to any number of local turns

The `sections` table in [the certificate](certificate.json) covers the local square and consecutive excursion states numbered 0 through 21. For every $P$ step in the table the two halves have the following strict bounds.

| Section point | Range of $y$ |
|---|---|
| Upward point at the start of $P$ | $(0.235,0.238)$ |
| Signed image after one $H$ | $(0.239,0.241)$ |
| Excursion position 19 | $(0.23675,0.23676)$ |
| Excursion position 21 | $(0.237,0.238)$ |
| All other upward points, including local ones | $(0.235,0.2362)$ |

On any closed concatenation of these pieces, central inversion gives a different physical cycle. Indeed its upward points correspond to the signed intermediate hits, which are disjoint from all original upward points. With a single excursion the upward point above $0.237$ occurs exactly once. Therefore the cycle is primitive, regardless of the number of local steps.

Suppose there are $N=22+k$ upward returns, with $k\ge0$ local steps and one excursion. Start at position 19, mark it C, then use L for a smaller signed section value of $y$ and R for a larger one. All intermediate hits are R. The only other upward hit above the C threshold is at position 21. Hence the full threshold code is
$$
\mathtt{CRLRRR}(\mathtt{LR})^{N-3}.
$$
This is the signed section code of the [word model](../../docs/chua-word-prediction.md), distinct from the outward crossings of the equilibrium levels.

For each half the [extremum check](../../research/chua_infinite_components/chain.py) covers every flight by 256 normalized time cells. A cell either excludes zero speed or has strict acceleration of a fixed sign, with the same sign across contiguous unresolved cells. The endpoint and neighboring speed signs thus determine the exact count. The successive counts are $(2,1,1,1,0)$ for each half. Every exterior flight exceeds $1.5$ in signed coordinates at midflight and has just one extremum. This proves one outward mark per exterior flight. Consequently each primitive single passage has $5N$ maxima of $x$, $8N$ switches and cyclic outward word $(LLRR)^N$. Its partner has the same counts and the same cyclic word.

## Replay

From the repository root with Python 3.12 and assertions enabled, run

~~~sh
python -m pip install -r research/requirements/certificate.txt
python research/chua_torus_saddle/verify.py > /tmp/torus-contact.json
python research/chua_torus_saddle/verify.py --digits 90 > /tmp/torus-contact-90.json
python research/chua_torus_saddle/locate.py
python -m unittest discover -s research/chua_torus_saddle
~~~

Both precision runs passed. The [locator](../../research/chua_torus_saddle/locate.py) independently reconstructs the tangent-line seed from rounded guesses for the two coordinates. Its residual plays no role in the sign proof. As a negative control, append `--shift=1e-12` to the verifier. That shifted box fails the lower parameter face test. The tests also compare the composed Hessian with directional differences and the return determinant with the integrated divergence and ratio of section speeds. The interval calculation depends on Python and FLINT/Arb. The accompanying arguments have not been formalized in a proof assistant.
