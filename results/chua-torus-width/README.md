# Predicting the width of a Chua window from knot genus

[Choose a knot](https://griboedow.github.io/research/chua-gpu-atlas/results/chua-torus/README.html#torus) · [Window table](../chua-torus-windows/windows.json) · [Initial states](BASIN.md) · [Uniform checks](../../research/chua_torus_width/verify_width.py)

Use the classical line $\alpha=9,\ m_0=-8/7,\ m_1=-5/7,\ \gamma=0$. Consider the [alternating family](../chua-torus/README.md) with $N$ upward returns, $5N$ voltage maxima and two opposite members. Write $W_N$ for the width in $\beta$ of its open interval of strict attraction. Each member has the same width.

For **every integer $N\ge47$**, put $k=N-22$ and let $\beta_N$ be **any** point of the closed window. The [asymmetric saddle](../chua-torus-saddle/README.md) has a quadratic tangency at $\beta_*$, with ordinary unstable multiplier $-\lambda_*$. Then

$$
\boxed{\begin{aligned}
2.46604\cdot10^{-8}
&<(\beta_N-\beta_*)(-\lambda_*)^k<2.46638\cdot10^{-8},\\
2.00970\cdot10^{-13}
&< W_N\lambda_*^{2k}<2.01031\cdot10^{-13},\\
330.37 &< W_N/(\beta_N-\beta_*)^2<330.57.
\end{aligned}}
$$

Here $\beta_*\approx14.30791557170643124847653495374$ and $\lambda_*\approx1.72520725588177857670282195556$. Using the middle coefficients with the **exact** multiplier gives relative errors under **0.007%** in the displacement and **0.016%** in the width. [The calculator](../../research/chua_torus_width/bounds.py) includes the rounding uncertainty in both constants. The displacement estimate locates the window. It can miss its interior by many window widths. Use a [verified launch](BASIN.md) for a setting that attracts.

## How topology enters

The [knot calculation](../chua-torus/README.md) gives $T(p,\pm q)$ with $p=\lfloor N/2\rfloor$ and $q=N$ for odd $N$, $q=N-1$ for even $N$. The [torus knot genus formula](https://arxiv.org/abs/1508.01455) gives the ordinary and smooth slice genera

$$
g=\frac{(p-1)(q-1)}2=\left\lfloor\frac{(N-2)^2}{4}\right\rfloor,
\qquad \boxed{N=2+\lceil2\sqrt g\rceil}.
$$

Indeed $g=(p-1)^2$ at $N=2p$ and $p(p-1)$ at $N=2p+1$. The inverse is exact on this series. Check the forward formula as well if starting from an arbitrary integer genus. This is a relation **within the selected family**. The atlas contains many other windows with repeated genera, even unknots of very different widths.

The [local passage limit](../chua-infinite-components/SCALING.md#2-the-two-small-cross-derivatives) also gives actual limits here. Use the ordinary upward return in place of the earlier signed return and the 22-step excursion below. The analytic passage contractions, uniform transversality, $|\lambda\nu|<1$ and nonzero curvature and splitting speed required there hold by the saddle certificate and the bounds below. With the notation of that proof the singular coordinate is $X$, the gap is $g_{\rm gap}$ and the limiting coefficient is $C_*=2\mathcal L_X^2/(\partial_\beta g_{\rm gap}\,\partial_{XX}g_{\rm gap})$ at contact. In particular

$$
W_N\sim C_*\lambda_*^{-2(N-22)},\qquad
\boxed{W(g)\sim C_*\lambda_*^{40}\exp(-4\log(\lambda_*)\sqrt g)} .
$$

The second equivalence uses $N-2-2\sqrt g\to0$, including on odd indices. Thus $W_{N+1}/W_N\to\lambda_*^{-2}\approx0.33598311$. Increasing $p$ by one **on the same parity** multiplies the width asymptotically by $\lambda_*^{-4}\approx0.11288465$. The leading cost in decimal places is $4\log_{10}(\lambda_*)\sqrt g\approx0.9473651\sqrt g$ to round a center safely. The exact minimum number for some admissible decimal depends on the position relative to the decimal grid.

## Reproduce

From the repository root with Python 3.12, assertions enabled and [CPU dependencies](../../research/requirements/certificate.txt), run

~~~sh
python research/chua_torus_saddle/verify.py > /tmp/torus-contact.json
python research/chua_torus_width/verify_width.py
python research/chua_torus_width/target.py 62
python research/chua_torus_width/launches.py --jobs 3 > /tmp/launches.json
cmp /tmp/launches.json results/chua-torus-width/launches.json
python -m unittest discover -s research/chua_torus_width
~~~

The following proof reuses the [two-endpoint method](../chua-finite-width/README.md#2-local-passage-of-any-length) with new coordinates, derivative bounds and a different return. All domains and constants in this proof refer to the second tangency.

## 1. Excursion and local turns

Take the saddle coordinates of [the contact certificate](../chua-torus-saddle/README.md). Write the local upward map as $(F,G)$, the unstable and stable graphs as $s=\psi(u)$ and $u=\chi(s)$. They have slope bounded by $L=0.001$ and second derivative bounded by 3000 in the square of radius $\delta=7\cdot10^{-8}$. The saddle is centered separately at each parameter. Throughout $|\beta-\beta_0|\le5\cdot10^{-14}$, with [exact decimal centers](../chua-torus-saddle/center.json) $a_0,\beta_0$,

$$
F_u<-1.7247,\quad |F_s|<0.00025,\quad |G_u|<0.00047,\quad |G_s|<0.00027 .
$$

Fix $u_k=X$, $s_0=Y$ with $|X|\le5.147\cdot10^{-8}$ and $|Y|\le1.1\cdot10^{-11}$. Write $f(X,Y,\beta)=u_0,\ l(X,Y,\beta)=s_k$. Solving $F(u,s)=u'$ for $u$ and substituting in $G$ contracts the whole string in the sup norm on the square of radius $0.8\delta$. In fact $|s_i|\le L\delta$ by the bound on $G$ and the initial ordinate. The local stable segments from $Y$ and the unstable segments back from $X$ satisfy the same strip bound.

Cover the strip by 32 squares of radius $\delta/32$. The [interval checks](../../research/chua_torus_width/verify_width.py) give state Hessians bounded by 1000, $|G_{uu}|<140$, and mixed state-parameter derivatives bounded by 350 there. At the center $|G_u|<10^{-9}$. Write $m=1.72469$, $B=0.000271$. The unstable multiplier $-\lambda(\beta)$ has $m<\lambda<1.727$, $|\lambda'|<1400$ by differentiating the invariant slope equation at zero. In particular $|\psi'(0)|<10^{-9}$. The graph transform gives $|\psi''|<51$, hence $|\psi(X)|<7\cdot10^{-14}$.

The first endpoint derivatives of every string coordinate are bounded by one. The maximum absolute parameter derivative is bounded by $350\delta(1+L)/0.724<4\cdot10^{-5}$, since the centered map has zero parameter derivative at zero. For any second derivative involving an endpoint, the corresponding bound is $\max(4000,4000\cdot4\cdot10^{-5}+700)/0.724<6000$. These follow from the recurrences at a largest derivative, using $1.7247-1-0.00025>0.724$ and $1-0.00047-0.00027>0.724$. The same bounds hold for the semi-infinite strings defining $\psi(X)$ and $\chi(Y)$ at these endpoints, by taking suprema in the contractions.

Applying the [slope recurrences and product estimate](../chua-finite-width/README.md#2-local-passage-of-any-length) gives
$$
|f_Y|,|l_X|\le L,\quad |l_Y|\le B^k,\quad |f_X|\le m^{-k},
\qquad |f_X(-\lambda)^k-1|<0.000042 .
$$
For the last bound, the sum of $|u_i|+|s_i|$ for $i<k$ is below $7.11\cdot10^{-8}$. The sum of deviations of the transported slopes from $\psi'(0)$ is below $0.00105$. The product error follows by summing absolute relative factor errors and bounding the product between $1-z$ and $(1-z)^{-1}$ for sum $z<1$. The estimates hold for any $k\ge1$. With $X_s$ the terminal abscissa on the stable graph from $Y$ we have $|X_s|\le L |Y| B^k$, $f(X_s,Y)=\chi(Y)$ and
$$
|l(X,Y)-\psi(X)|\le B^k(|Y|+L\delta m^{-k}).
$$

For the 22-step excursion $(U,S)$ restrict $|X-a_0|\le1.8\cdot10^{-17}$ and $|v|\le1.4\cdot10^{-13}$. Its input is $(X,v)$, its output is in the incoming chart. Direct composition gives $|S|<1.1\cdot10^{-11}$ and

| Output | Absolute $X$ derivative | Absolute $v$ derivative | $\beta$ derivative |
|---|---:|---:|---:|
| $U$ | $<0.00019$ | $<6\cdot10^{-9}$ | $(2.08674885,2.08674893)$ |
| $S$ | $<0.00028$ | $<6\cdot10^{-9}$ | $(-6,6)10^{-8}$ |

The normal second derivative is $4.76817\cdot10^{12}<U_{XX}<4.76842\cdot10^{12}$. The other second derivatives of $U$ are bounded by $8\cdot10^8$ and those of $S$ by $2\cdot10^8$. Integration from the decimal center gives $U$ of signs $-,+$ and magnitude above $1.04\cdot10^{-13}$ on the two $\beta$ faces. On the two $X$ faces $U_X$ has signs $-,+$ and magnitude above $3.3\cdot10^{-5}$.

## 2. Closing the cycle and measuring its width

For $k\ge25$ solve $Y=S(X,v)$ and $v=l(X,Y)$ by contraction at fixed $X,\beta$. The preceding estimates give inclusion and contraction ratio at most $6\cdot10^{-9}B^k$. Define
$$
P=U(X,v)-f(X,Y),\qquad
g_{\rm gap}=U(X,\psi(X))-\chi(S(X,\psi(X))).
$$
Here $P$ denotes the residual. In [the saddle calculation](../chua-torus-saddle/README.md) the same letter denotes the upward return. Both residuals retain the $\beta$ face signs, since $|f-\chi|\le m^{-k}|X-X_s|<6.23\cdot10^{-14}$ and $|\chi|\le L|Y|$. The mean value formula between $X_s$ and $X$ gives
$$
\left|\frac{(g_{\rm gap}-P)(-\lambda)^k}{X}-1\right|<0.000043.
$$
The extra error before normalization is bounded by $(1+L)6\cdot10^{-9}B^k(|Y|+L\delta)$ in addition to the term for $X_s$.

Use [the substitution derivatives](../chua-finite-width/README.md#3-closing-the-orbit), with $l$ here replacing the terminal ordinate function there. The function `closure()` in the verifier bounds each first and second correction. In particular $P_X$ and the gap derivative are both negative at the left face and both positive at the right, with magnitudes above $3.1\cdot10^{-5}$. Both $\beta$ derivatives belong to $(2.086708,2.086789)$ and both second $X$ derivatives differ from $U_{XX}$ by less than $2\cdot10^6$ at the corresponding arguments. Both minima in $X$ are unique. The zero of the gap minimum lies within the original certified box and so is the same tangency.

For the full return let $D,\tau$ denote determinant and trace. Write $q_s=\tau/(1+D)$ and prescribe $|q_s|\le1.1$. Direct differentiation of the local passage as in [the first family](../chua-finite-width/README.md#4-finding-the-entire-strict-interval) gives, with $\Delta=U_X S_v-U_v S_X$,
$$
D=\Delta l_Y/f_X,\qquad
R=\frac{f_X+\Delta l_Y}{1-l_Y S_v},\qquad
\Psi=P_X-(q_s-1)R=0 .
$$
Here $|D|<10^{-90}$, $|R(-\lambda)^k-1|<0.000043$ and $|R_X|,|R_\beta|<7000$. Thus $|(q_s-1)R|<2.6\cdot10^{-6}$ preserves the derivative face signs. We have
$$
4.76816\cdot10^{12}<\Psi_X<4.76843\cdot10^{12},\qquad
|\Psi_\beta|<8.1\cdot10^8 .
$$
Solve $\Psi=0$ uniquely for $X$, then solve $P=0$ uniquely for $\beta$, since along this curve $dP/d\beta=P_\beta-P_X\Psi_\beta/\Psi_X>2$. The Schur inequalities are exactly $|q_s|<1$. The verified count of [one distinguished section visit and five maxima per return](../chua-torus-saddle/README.md#from-22-returns-to-any-number-of-local-turns) proves primitivity and excludes an identification with the inverse orbit. The exact identity
$$
\frac{d\beta}{dq_s}=\frac{(1-q_s)R^2}{\Psi_X P_\beta-P_X\Psi_\beta}
$$
gives strict monotonicity up to the fold. The endpoints have multipliers $-1$ and $+1$ in increasing order of $\beta$. Local uniqueness in the interior and loss of strict attraction at both ends give the maximal open interval on this branch.

At the fold $\min_X P=0$. Bound the difference of the two minima by the range of $P-g_{\rm gap}$ and use the derivative bounds on the gap minimum. Integrating the last identity gives $W_N<2.02\cdot10^{-13}m^{-2k}$, so $|\beta_N-\beta_*|<2.47\cdot10^{-8}m^{-k}$. Hence the product deviation for $(\lambda_*/\lambda(\beta_N))^k$ is below $10^{-9}$ by $k\cdot1400\cdot2.47\cdot10^{-8}m^{-k-1}$ and the product inequality above. Substitution in the fold and integrated derivative bounds gives the three inequalities at the top. The verifier checks the arithmetic in `prediction()`.

## 3. Certifying the reference decimals

The final check in `anchor()` uses three finite shots with $\ell=26$ local steps on either side of the excursion at the exact decimal `BETA`. Start at $(u,0)$ with $u$ equal to `SHOT` or displaced by $\pm10^{-63}$. Denote the outgoing abscissa by $X$, the excursion output by $(U,S)$ and the final abscissa by $t$. Then $U=f_\ell(t,S)$ and the initial excursion ordinate is $l_\ell(X,0)$. Thus
$$
g_{\rm gap}(X)=t\lambda^{-\ell}(1+\theta)+E,\qquad
|\theta|<0.000043,\quad |E|\le10^{-12}(B/m)^\ell .
$$
Indeed $|S|\le1.1\cdot10^{-11}$, so replacing $f_\ell(0,S)$ by $\chi(S)$ costs at most $L|S|(B/m)^\ell$. Replacing $l_\ell(X,0)$ by $\psi(X)$ costs at most $(1+L)6\cdot10^{-9}L\delta(B/m)^\ell$. The even $\ell$ accounts for the positive power sign.

Both side gaps exceed $10^{-102}$ while the central magnitude is below $10^{-105}$. The three abscissae are ordered, with side distances below $1.5\cdot10^{-57}$ from the central one. The interior minimum is bracketed. Taylor's inequality at that minimum with curvature below $4.769\cdot10^{12}$ and parameter derivative above 2 bounds the error in `BETA` by $5\cdot10^{-102}$. The corresponding error in `LAMBDA` is below $8\cdot10^{-99}$, including the saddle and eigenvalue calculation. The longer printed decimals in the code are rational centers, not a claim that every digit is determined.
