# One β window for every setting of the other controls

Together with [251 further charts](../chua-classical/README.md) the results below cover 380 layers.

**129 global layers admit a complete width calculation on the entire four-parameter box.** The nine charts below and [120 repeated itineraries](#repeated-itineraries) satisfy the same single-window theorem. Choose any

$$9\le\alpha\le9.015,\qquad -1.30\le h_0\le-1.27,\qquad 2.57\le h_1\le2.58.$$

Here $h_i=\alpha(1+m_i)$ and $\gamma=0$. Each layer below gives exactly one open interval in $14\le\beta\le14.7$ and exactly one cycle of that layer at each interior β, modulo phase. Its lower boundary has signed half-return multiplier $-1$ and its upper boundary has $+1$. The endpoints vary analytically with the three controls. These statements concern the named layers. Other layers can coexist at the same parameters.

For instance the E12 interval on the classical scan is approximately $(14.48330874671138,\ 14.48346628161321)$. At $(\alpha,h_0,h_1)=(9.015,-1.30,2.58)$ the same global layer gives $(14.54698056153395,\ 14.54714595289332)$. Its width increases from about $0.000157535$ to $0.000165391$.

| Layer | Classical width, rounded | Uniform positive lower bound | Uniform upper bound |
|---|---:|---:|---:|
| E01 | 0.00001422990528 | 0.000000873 | 0.00002978 |
| E08 | 0.00003995052348 | 0.000002563 | 0.00007613 |
| E10 | 0.00042162083849 | 0.000025355 | 0.001221 |
| E11 | 0.00001603775099 | 0.000000614 | 0.00006926 |
| E12 | 0.00015753490183 | 0.000006916 | 0.00093253 |
| E13 | 0.00016352118841 | 0.000010434 | 0.00038300 |
| K11 | 0.00000997814060 | 0.000000305 | 0.00004234 |
| S01 | 0.00012072785615 | 0.000006358 | 0.00038148 |
| S02 | 0.00001990458688 | 0.000001275 | 0.00004035 |

[Classical endpoint enclosures](classical.json) · [Uniform bounds](widths.json) · [Separating the nine layers](BARRIERS.md) · [How E09 gives multiple windows](../chua-global-width/README.md)

## Calculate your own interval

Use the [solver setup](../chua-separation/README.md#replay) through generation of `/tmp/chua-roots.json`, then run from the repository root with assertions enabled.

~~~sh
python research/chua_join/window_at.py --roots /tmp/chua-roots.json --id E12 --controls 9.015 -1.30 2.58
~~~

Omit `--id` to compute all nine. Omit `--controls` for $(9,-9/7,18/7)$. The [calculator](../../research/chua_join/window_at.py) takes decimals or fractions and solves both neutral shooting systems. It certifies each solution by interval contraction and checks membership in the correct chart using the exact supplied controls. The reported width is the interval difference of the two enclosures before rounding. The fixed precision implementation reports failure if it cannot certify an answer. The theorem below gives uniqueness independently of a Newton starting guess.

## Why this is the full layer

Use the [isolating chart proof](BARRIERS.md). It places the entire layer inside a continuous graph over $(s_1,s_2,s_3,s_4)$, with the first three normalized controls fixed on each β scan. The fourth determines a flight time $T=T_0+c_4s_4$, where $c_4\ne0$. Let $B_m$ be the matching Jacobian with closing variation multiplied by $m=\pm1$, bordered by the actual β column and duration row. The [width verifier](../../research/chua_join/widths.py) proves invertibility for **both** signs on **every** cell. Put

$$
 B_m W_m=e_{\rm last},\qquad
 g_m=(W_m)_{\rm last}=\frac{\det A_m}{\det B_m}.
$$

The upper left block is $A_m$. As in the face proof, $g_m=0$ exactly when $M_m=1-m\operatorname{tr}P_s+\det P_s=0$ for the signed half return $P_s$. Also $X_T=W_+$ and $\beta_T=g_+$.

The logarithmic volume change is strictly negative on each cell by interval summation of duration times divergence, hence $-1<D=\det P_s<0$. At $s_4=-1$ we know $M_-<0$ and at $s_4=1$ we know $M_+<0$. Their sum is $2(1+D)>0$. Each margin therefore has at least one zero on every scan.

**One crossing per margin.** If the enclosure of $g_m$ contains zero, check its derivative *at all possible zeros*. Differentiate the bordered solve along $V=W_+$. At a zero, the last coordinate of $W_m$ vanishes. The term differentiating the β column thus drops out, even though that column moves. Writing $U_m$ for the state part of $W_m$, solve

$$
 B_m Y=-\binom{(\partial_X A_m[V])\,U_m}{0}.
$$

Then $g_{m,T}=Y_{\rm last}$ at every zero. The code differentiates the modal rows, including their eigenvalue dependence on β, and applies the same quadratic predictor and interval residual test to each linear solve. For each sign and chart all candidate cells give the same strict derivative sign. Two crossings in the same direction would require another crossing or a nonsimple zero between them. Thus each margin has exactly one zero. Every zero of $g_+$ has negative derivative in $T$.

Call the corresponding fourth coordinates $\sigma_-$ and $\sigma_+$. Since the sum of the margins is positive, $\sigma_-<\sigma_+$. Exactly the points between them are strict sinks. The two boundary functions are analytic by the implicit function theorem. Interpolating linearly between them identifies the stable parameter set in this chart with $[-1,1]^3\times(0,1)$, which is connected. All these points are primitive by the sign test in the isolating chart. Their image contains the starting orbit and the entire layer lies in this chart, so the stable image equals that layer.

**Projection and width.** On the stable interval $d\beta/ds_4=c_4g_+>0$, because the crossing of $g_+$ in increasing $T$ has negative derivative. The map projects one-to-one onto this interval of β. In particular

$$
 W=\beta(\sigma_+)-\beta(\sigma_-)
   =|c_4|\int_{\sigma_-}^{\sigma_+}|g_+|\,ds_4 .
$$

For the uniform upper bound, discard a cell only if a verified sign puts it outside the stable interval. Multiply the remaining spans by their upper bounds for $|c_4g_+|$ and sum. For the lower bound use a second short certified interval of radius $0.045$ in $s_4$, centered at $-0.117$ for E12 and zero otherwise. At each control cell check its attachment to the original graph at one point, extending equality by continuity and local uniqueness. Both signs there imply stability throughout this short interval. Multiply its span by the lower bound on $|c_4g_+|$. Finally take the extreme bounds over all control cells, rounding outward on a decimal grid. The bounds are deliberately conservative. The endpoint solver gives much tighter values for a chosen control triple.

## Repeated itineraries

The same argument applies to the [120 repeated symmetric charts](../chua-symmetric/README.md#a-complete-width-formula-on-120-layers). The [cubic interval proof](../chua-symmetric/INTERVAL.md#one-stability-window-on-every-fiber) replaces the quadratic enclosures. There is one extra issue. A repeated list of signs alone need not describe the least period.

The stable part of each chart is connected by the argument above, and the number of traversals of a primitive orbit is locally constant there. To see this, suppose a recorded period contains $k$ traversals. Near the shorter primitive orbit, its return and its $k$th iterate both have unique locally continuing fixed points on a transverse section, since the eigenvalues have modulus below one. These fixed points coincide. The continued shorter period stays primitive locally, as seen on a sufficiently small return section. Thus the multiplicity persists. The design witness has multiplicity one, which proves primitivity throughout the stable part.

[Classical intervals for the 120 layers](../chua-symmetric/classical.json) and [uniform upper bounds](../chua-symmetric/widths.json) are available. For example, the S03 and S05 cards correspond to S08_CRLLR and S08_CRLRR. The classical widths are respectively $7.569247949\times10^{-6}$ and $4.872397331\times10^{-5}$. Both layers retain a single stability interval as the three other controls move through the box.

After [regenerating the cubic enclosures](../chua-symmetric/README.md#replay-the-repeated-itineraries), query the same two layers with the [repeated-window calculator](../../research/chua_join/repeated_window_at.py).

~~~sh
python research/chua_join/repeated_window_at.py /tmp/symfinal --id S08_CRLLR S08_CRLRR --controls 9.015 -1.30 2.58
~~~

Both calculators support `--decay`. Let $\rho$ be the dominant full-period transverse multiplier in modulus. The optional fields enclose the positive leading coefficients in $1-\rho\sim c_-(\beta-\beta_-)$ at the lower end and $1-\rho\sim c_+\sqrt{\beta_+-\beta}$ at the upper end. These are [local asymptotic laws](../chua-symmetric/INTERVAL.md#different-approaches-to-the-two-ends). The coefficients describe the loss of attraction as a control drifts toward the boundary.

## Replay

First replay the [barrier certificates](BARRIERS.md#replay) for the phase, physical flights, face signs, gluing and anchored identities. Then run the additional derivative tests and the nine classical queries.

~~~sh
python research/chua_join/widths.py --roots /tmp/chua-roots.json --jobs 4 >/tmp/widths.json
diff -u results/chua-join/widths.json /tmp/widths.json
python research/chua_join/window_at.py --roots /tmp/chua-roots.json >/tmp/classical.json
diff -u results/chua-join/classical.json /tmp/classical.json
~~~
