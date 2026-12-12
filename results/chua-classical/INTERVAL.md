# Windows for direct and inverted returns

This calculation covers 251 charts. Three start at the original orbits S08, S11 and E05. The other 248 are critical words outside the [120 shorter inverted charts](../chua-symmetric/INTERVAL.md) and the [21 doubling charts](../chua-doubled/README.md). There are 230 direct returns and 21 inverted returns in this file set.

The [line run](line-widths.json) fixes $\alpha=9$, $h_0=-9/7$, $h_1=18/7$. The [box run](full-widths.json) allows all three to vary in their closed atlas ranges. In both runs the fourth coordinate specifies a flight duration $T$. The final widths at the classical settings come from [enclosures of both neutral endpoints](windows.json). The field `upper` in the C++ reports is a coarser integral bound, valid throughout the corresponding run.

## Return convention

Use the [modal equations and polynomial contraction proof](../chua-symmetric/INTERVAL.md) with $N$ groups of four flights and $s=(-1)^N$. For the three original orbits set $N=1$. The last section state equals $s$ times the first. The orbit has $12N+1$ unknowns including $\beta$. In this dataset $N\le22$. The sign of $s$ determines how the transverse return $P_s$ enters stability.

| $s$ | Closure after $4N$ flights | Full transverse multipliers from those of $P_s$ | Power $k$ |
|---|---|---|---|
| $+1$ | Direct | Unchanged | 1 |
| $-1$ | Apply central inversion | Squared | 2 |

In this set, the fields `lower_sign` and `upper_sign` in [windows.json](windows.json) and [query.py](../../research/chua_classical/query.py) refer to $P_s$. The [combined index](../../research/chua_layer_atlas/window_index.py) converts them to the full-period multipliers in its `neutral` field.

For either sign the determinant $D_s$ and Schur margins are

$$
\ell=\sum_i(-1-h_i)t_i,\qquad
D_s=s\exp\ell,\qquad
M_\sigma=1+D_s-\sigma\,\mathrm{tr}(DP_s),\quad \sigma=\pm1.
$$

Here $P_s$ denotes the map and $D_s=\det DP_s$. The factor $s$ follows from the ambient determinant of the final transformation. The flow direction has multiplier one. The verifier proves $\ell<0$ throughout, so $|D_s|<1$ and the strict inequalities $M_+>0$, $M_->0$ exactly characterize attraction. In the direct case complex conjugate multipliers in the interior are allowed.

In each bordered matrix $J_\sigma$ the closing section **variation** has sign $s\sigma$. Its underlying **state** retains the sign $s$. This applies both to the matching equations and to their directional derivative in [the width verifier](../../research/chua_symmetric/widths.hpp). In particular even $N$ also needs a changed variation for $\sigma=-1$.

## How to verify a window

[Generate floating-point predictors](../../research/chua_classical/chart_seeds.py) for each run. With `--full` the code fits a duration affine in the three normalized controls to neutral times near the eight corners. It adjusts the range for three sharply curved charts. The linear fit and the corner values carry no proof weight. The checker verifies the entire closed domain, including the interiors of its cells. Without the flag the seed has zero coefficients on all three controls.

[Compile the checker](../../research/chua_symmetric/boxes.cpp) with `-DCHUA_CLASSICAL_LINE` only for the line. In this build $\alpha$ is exactly 9 and the two rational slopes are enclosed by enlarging their rounded binary64 values by $2^{-42}$. In the box build the three affine parameter ranges are unchanged. Each build checks that its seed has the corresponding pattern of coefficients. Keep assertions enabled and use the [floating-point requirements](../chua-symmetric/INTERVAL.md#binary64-padding) in both builds.

On every cell the polynomial calculation proves regularity of $J_\sigma$ and checks every possible zero of $g_\sigma=(J_\sigma^{-1}e_m)_\beta$. The signs of $g_\sigma'$ at those zeros agree across the chart for each $\sigma$. Thus there is at most one neutral point of either sign on a fiber. For the line, the verified endpoint solves and their membership in the chart establish existence. [Transfer to the box](../../research/chua_classical/full.py) compares the two verified solutions at one common duration with the same classical controls. Invertibility makes equality open on the overlap by local uniqueness, and continuity makes it closed. This places both neutral points on the box sheet. Each regular crossing persists locally and cannot leave through either duration face, where the C++ test excludes both signs. The set of controls admitting each crossing is therefore open and closed in the connected control box. The two crossings cannot coincide since $M_++M_->0$.

The independent [physical tests](README.md) check gluing and exclude premature switches. A strict primitive marker fixes the stable side between the two crossings. Primitivity persists throughout this connected interval family by local uniqueness of the periodic point with its return time retained. Since $g_+=d\beta/dT$ has its only zero at $T_+$, with $g_+'(T_+)<0$, the interval projects bijectively to the open interval between the two endpoint values. Its width is

$$
W=\beta(T_+)-\beta(T_-)=\int_{T_-}^{T_+}g_+(T)\,dT>0.
$$

The limits are oriented. This describes the specified layer on each fiber, allowing different layers to coexist there.

## Full-period decay

Let $\rho$ be the larger modulus of the transverse multipliers over one full period. For the coefficient calculation in [decay.py](../../research/chua_join/decay.py) put $D_\pm=D_s(T_\pm)$, and take primes in $T$. The two predictions on the strict side are

$$
\begin{aligned}
1-\rho &\sim
\frac{k|M_-'(T_-)|}{(1-D_-)|g_+(T_-)|}\,(\beta-\beta_-),\\
1-\rho &\sim
\frac{k|M_+'(T_+)|}{1-D_+}
\sqrt{\frac{2}{-g_+'(T_+)}}\,\sqrt{\beta_+-\beta}.
\end{aligned}
$$

The endpoint multipliers of $P_s$ are $\sigma$ and $\sigma D_\sigma$. They are real, distinct and separated in modulus. Hence near the endpoint, if $\lambda$ tends to $\sigma$, then $M_\sigma=(1-\sigma\lambda)(1-\sigma D_s/\lambda)$. This gives $1-\rho\sim k M_\sigma/(1-D_\sigma)$. The remaining factors follow from the regular derivative at $T_-$ and the quadratic maximum at $T_+$. A direct crossing at $-1$ and an inverted crossing at $-1$ have different full-period multipliers. The latter gives $+1$ after squaring.


### Numerical check

After the [two replay runs](README.md), request the same quantity from one direct return and one inverted return.

~~~sh
python research/chua_classical/query.py /tmp/clproof --arcs /tmp/classline \
  --id S11_CRLL E05_CRL --decay
~~~

At the classical settings the coefficients multiplying the two powers are as follows, rounded for display.

| Chart | $k$ | Width | Linear coefficient near $\beta_-$ | Square-root coefficient near $\beta_+$ |
|---|---:|---:|---:|---:|
| S11_CRLL | 1 | $4.18461560 \times 10^{-6}$ | $241242.58382$ | $968.98069$ |
| E05_CRL | 2 | $6.58132375 \times 10^{-5}$ | $32160.71106$ | $469.12108$ |

The powers describe approach to the endpoints. Using either expression across the whole interval would require a separate remainder estimate.
