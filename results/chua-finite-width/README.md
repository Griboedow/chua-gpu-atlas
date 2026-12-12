# Chua circuit window widths from signed period 54 onward

On the lossless Chua line $\alpha=9$, $m_0=-8/7$, $m_1=-5/7$, vary only $\beta$. From the upward section $x=0$, follow the orbit to its next downward crossing and invert the state. Call this signed first return $H_\beta$. The ordinary upward return is $H_\beta^2$.

**For every integer $p\ge54$** there is a strict window of least signed period $p$ with one excursion along the [certified homoclinic connection](../../docs/chua-infinity-certificate.md). Put $n=p-27$. Write $\lambda_*<0$ for the unstable multiplier of the signed saddle return at the tangency $\beta_*$. For **any** parameter $\beta_p$ in the closed window and its full width $W_p$,

$$
\boxed{\begin{aligned}
2.21089\cdot10^{-8}
&<-(\beta_p-\beta_*)\lambda_*^n<2.21155\cdot10^{-8},\\
2.79589\cdot10^{-14}
&<W_p\lambda_*^{2n}<2.79754\cdot10^{-14},\\
57.16&<\frac{W_p}{(\beta_p-\beta_*)^2}<57.24.
\end{aligned}}
$$

Using the middle of each coefficient interval gives relative error below **0.015% in the distance** and **0.03% in the width**, with the exact multiplier. The [calculator](../../research/chua_finite_width/predict.py) includes the uncertainty in both $\beta_*$ and $\lambda_*$. Their approximate values are $14.30635909996145981536765450616$ and $-1.64724976337590061222$. Use the full enclosures in the code for long periods.

| $p$ | Physical orbit | Upward returns $N$ | Peaks per orbit | $\beta_p-\beta_*$ | $W_p$ |
|---|---|---:|---:|---:|---:|
| 54 | Inversion pair | 27 | 135 | $(3.10547\pm0.00047)10^{-14}$ | $(5.51617\pm0.00164)10^{-26}$ |
| 55 | Centrally symmetric | 55 | 275 | $(-1.88524\pm0.00029)10^{-14}$ | $(2.03291\pm0.00061)10^{-26}$ |
| 151 | Centrally symmetric | 151 | 755 | $(-2.92725\pm0.00044)10^{-35}$ | $(4.90121\pm0.00146)10^{-68}$ |

Here $p$ counts signed returns. A label such as P55 in the numerical catalogue counts peaks. In particular P55 does **not** mean $p=55$.

The location interval encloses the whole window and can be many orders of magnitude wider than the window itself. Its midpoint need not be attracting. The threshold is sufficient. Earlier periods, other excursions, coexisting attractors and widths in other parameter directions require separate analysis. The [asymptotic result](../chua-infinite-components/SCALING.md) also proves convergence of the normalized coefficients. The estimates here bound them at each finite index.

## Select a peak count and compare widths

Ask for $5N$ peaks with any integer $N\ge27$. Take $p=2N$. This gives two asymmetric partners at the same settings. For odd $N\ge55$ take $p=N$ as well to obtain a symmetric orbit. Each has $N$ upward zero crossings, outward word $(LLRR)^N$, and [exactly $8N$ switches throughout its layer](../chua-global/ITINERARY.md). Here $N$ counts upward returns. Only the switch count and outward word in this list are asserted globally.

**Example.** Choose 275 peaks. Both alternatives have 55 upward crossings and 220 outward marks. The symmetric window at $p=55$ has width near $2.033\cdot10^{-26}$. The pair at $p=110$ has width near $2.915\cdot10^{-50}$. The former is between $6.970\cdot10^{23}$ and $6.980\cdot10^{23}$ times wider. Both settings below are certified, including the displayed tolerance. [Try another peak count in the calculator](https://griboedow.github.io/research/chua-gpu-atlas/results/chua-global-width/README.html?p=55#global-width).

This contrast grows exponentially. Put $\Lambda=\lambda_*^2$. Dividing the finite bounds on the coefficients gives, for any $p,q\ge54$,

$$
0.9994\,\Lambda^{q-p}<\frac{W_p}{W_q}<1.0006\,\Lambda^{q-p}.
$$

Apply this with $p=N$ and $q=2N$ for the same peak count. With $q=p+1$, direct division of the original bounds gives $0.36831<W_{p+1}/W_p<0.36876$. These windows are disjoint. Opposite parities lie on opposite sides of $\beta_*$. Between indices $p$ and $p+2$, the ratio of the largest possible new distance to the smallest old distance is at most $(2.21155/2.21089)/\Lambda<0.369$.

Consequently even the **combined width of the entire tail** is predictable. Count each parameter interval once, irrespective of how many partners it carries. For $r\ge54$ put $A_r=\Lambda^{27-r}/(1-\Lambda^{-1})$. Summing the geometric bounds gives

$$
2.79589\cdot10^{-14}A_r <
\left|\bigcup_{p\ge r} I_p\right| <
2.79754\cdot10^{-14}A_r.
$$

Here $I_p$ is the single-excursion interval proved below. For $r=54$ this union has length between $8.7329\cdot10^{-26}$ and $8.7382\cdot10^{-26}$. Other families can add stability outside the union. The [inverse solver](../../research/chua_finite_width/design.py) returns both choices when available and exposes `ratio(p,q)` and `tail(r)`.

~~~sh
python research/chua_finite_width/design.py 275
python research/chua_finite_width/design.py 755 --interior
~~~

## Choose a parameter inside the window

Each row gives a **closed interval of strict attraction** $[c-r,c+r]$ covering more than **99.4%** of its respective window. Use all the decimal digits. Ordinary double precision cannot resolve the endpoints.

| Signed period | Center $c$ | Radius $r$ |
|---|---|---|
| 54 | `14.30635909996149086997507799731496087` | `2.7442950e-26` |
| 55 | `14.306359099961440962970093833529701516` | `1.0113742e-26` |
| 110 | `14.306359099961459815367654528734860124148153027131053298922261` | `1.4500132e-50` |
| 151 | `14.306359099961459815367654506161478212865103338673841095125323913038377157384657` | `2.4383539e-68` |
| 302 | `14.3063590999614598153676545061614782421375498810690370659597011531958273691141046928781087383398152820994674294518849234749074684522589556934216072` | `8.4283330e-134` |

[Download the exact settings](settings.json). The [interior calculator](../../research/chua_finite_width/interior.py) accepts any signed period $p\ge54$. It uses multiple shooting to propose a candidate, then encloses three separate trajectories to prove inclusion. The coverage guarantee applies to each successful run. A numerical solve or an interval check can fail, in which case that run gives no interior certificate. The uniform width theorem above is independent of convergence of this optional computation.

## Reproduce the result

Run from the repository root with Python and the CPU certificate dependencies.

```sh
python -m pip install -r research/requirements/certificate.txt
python research/chua_finite_width/predict.py 54
python research/chua_finite_width/verify.py
python research/chua_finite_width/interior.py 54
python research/chua_finite_width/interior.py 55
python research/chua_finite_width/interior.py 151
python -m unittest discover -s research/chua_finite_width
```

The predictor uses only `python-flint`. The [verifier](../../research/chua_finite_width/verify.py) checks interval inequalities using Arb, verifies crossings throughout the excursion, and brackets the tangency by three 79-step trajectories. The proof below extends these finite checks to every $n\ge27$. This is a computer-assisted argument with analytic steps.

## 1. The excursion and local graphs

Use the [fixed decimal coordinates and graph bounds](../../docs/chua-infinity-certificate.md#2-a-certified-saddle-and-local-coordinates). In saddle-centered coordinates $(u,s)$ the signed return $(F,G)$ fixes zero. On $|u|,|s|\le\delta=10^{-7}$,

$$
F_u<-a,\quad |F_s|\le b,\quad |G_u|\le c,\quad |G_s|\le d,
\qquad (a,b,c,d)=(1.6469,0.00035,0.00024,0.00032).
$$

State Hessian entries have modulus at most $M=1500$, with $|G_{uu}|<800$. Mixed state and parameter derivatives are bounded by 205 and centered parameter derivatives by $2\delta\cdot205$. The unstable graph $s=\psi(u)$ and stable graph $u=\chi(s)$ have slopes at most $L=0.001$, second derivatives at most 2000 and parameter derivatives at most $\Gamma=0.0001$ in modulus. Set $m=1.64689<a-bL$, $B=0.000321>d+cL$.

At zero the interval calculation gives $|G_u|<10^{-8}$ and $|F_u|<1.649$. For $r=\psi'(0)$, invariance gives $r\lambda=G_u+G_s r$, $\lambda=F_u+F_s r$. Thus $|r|<10^{-8}$, $m<|\lambda|<1.65$, and

$$
|r_\beta|\le\frac{205(1+L)^2}{m-d-Lb},\qquad
|\lambda_\beta|\le205(1+L)+b|r_\beta|<210.
$$

Using the improved $G_{uu}$ bound in the unstable graph transform gives

$$
|\psi''|\le\frac{800+M(2L+L^2)+LM(1+L)^2+(d+Lb)2000}{m^2}<300.
$$

Consequently $|\psi(X)|<9\cdot10^{-13}$ for $|X|\le7.46\cdot10^{-8}$.

Write $(U,S)=H_\beta^{27}(X,v)$ in these coordinates. Use the [original decimal centers](../chua-layer-infinity/connection-center.json) $a_0,\beta_0$ and the smaller box

$$
|X-a_0|\le2\cdot10^{-17},\qquad |v|\le10^{-12},\qquad
|\beta-\beta_0|\le4\cdot10^{-14}.
$$

The verifier checks each new saddle enclosure against the [original uniqueness box](../chua-layer-infinity/local-certificate.json), then recomputes the enclosed composition on this smaller excursion box. In particular $7.45837888\cdot10^{-8}<-X<7.45837891\cdot10^{-8}$ and $|S|<2\cdot10^{-13}$.

| Output | $X$ derivative, absolute | $v$ derivative, absolute | $\beta$ derivative |
|---|---:|---:|---:|
| $U$ | $<0.00065$ | $<10^{-8}$ | $(3.37296530,3.37296540)$ |
| $S$ | $<0.00057$ | $<10^{-8}$ | $(-3\cdot10^{-8},3\cdot10^{-8})$ |

$U_{XX}$ is in $(2.120092,2.120234)10^{13}$. The other entries of its Hessian have modulus below $1.1\cdot10^9$, with $|U_{Xv}|<1.74\cdot10^8$. All entries for $S$ have modulus below $10^9$. At the center $|U|<2\cdot10^{-36}$ and $|U_X|<10^{-27}$. Integrating the derivatives from the center gives two uniform face estimates. On the lower and upper $\beta$ faces $U$ has signs $-,+$ and $|U|>1.34\cdot10^{-13}$. On the lower and upper $X$ faces $U_X$ has signs $-,+$ and $|U_X|>0.00020$.

## 2. Local passage of any length

Prescribe $u_n=X$, $s_0=Y$ and put $f(X,Y,\beta)=u_0$, $k(X,Y,\beta)=s_n$. The [two-endpoint contraction](../chua-infinite-components/SCALING.md#1-local-passage-with-two-endpoints-prescribed) gives a unique smooth passage in $|u_i|,|s_i|\le0.8\delta$ for endpoints in that square.

First derivatives of all passage coordinates in either endpoint have modulus at most 1. Indeed, if the largest derivative $D$ exceeds the endpoint bounds, the differentiated recurrences force $aD\le D+bD$ or $D\le(c+d)D$. For a parameter derivative add $2\delta\cdot205$ on the right, with both endpoint derivatives zero. This yields $D\le\Gamma$. For a second derivative involving an endpoint, the additive term is at most $\max(4M,4M\Gamma+2\cdot205)$. Dividing by $\min(a-1-b,1-c-d)>0.646$ gives the common bound 10000.

For fixed $Y$ transport the slope $m_i=ds_i/du_i$ forward. For fixed $X$ transport $t_i=du_i/ds_i$ backward. With derivatives taken at step $i$,

$$
m_0=0,\quad A_i=F_u+F_s m_i,\quad m_{i+1}=(G_u+G_s m_i)/A_i,
\qquad
t_n=0,\quad t_i=\frac{t_{i+1}G_s-F_s}{F_u-t_{i+1}G_u}.
$$

Both slopes stay within $[-L,L]$. It follows that

$$
k_X=m_n,\quad f_Y=t_0,\qquad
f_X=\prod_{i<n}A_i^{-1},\quad k_Y=\prod_{i<n}(G_s+G_u t_i),
\qquad |f_X|\le m^{-n},\quad |k_Y|\le B^n .
$$

Follow the local stable orbit from $(\chi(Y),Y)$ to terminal abscissa $X_s$, and the local unstable orbit back from $(X,\psi(X))$ to initial ordinate $Y_u$. Then

$$
|X_s|\le L|Y|B^n,\qquad |Y_u|\le L|X|m^{-n},\qquad
f(X_s,Y)=\chi(Y),\quad k(X,Y_u)=\psi(X).
$$

In particular $|k-\psi(X)|\le B^n(|Y|+L\delta m^{-n})$.

For $|X|\le7.46\cdot10^{-8}$, $|Y|\le2\cdot10^{-13}$ let $U_0=\sum_{i<n}|u_i|$ and $S_0=\sum_{i<n}|s_i|$. Summing the recurrences gives

$$
(a-1)U_0\le |X|+bS_0,\quad (1-d)S_0\le |Y|+cU_0,\quad
Z=U_0+S_0<1.16\cdot10^{-7}.
$$

Subtract the slope equation at zero from the forward recurrence. The state variation contributes at most $M(1+L)^2(|u_i|+|s_i|)/m$ per step. Hence

$$
\sum_{i<n}|m_i-r|\le\frac{L+M(1+L)^2Z/m}{1-(d+Lb)/m}<0.0012,\qquad
\sum_{i<n}|\lambda/A_i-1|\le \frac{M(1+L)Z+0.0012b}{m}<0.000107.
$$

A product of positive factors whose deviations from one have absolute sum $z<1$ lies in $[1-z,1/(1-z)]$. Thus for every length,

$$
0.999892<f_X\lambda(\beta)^n<1.000108 .
$$

## 3. Closing the orbit

Take $n\ge27$. For fixed $X,\beta$ solve $v=k(X,Y,\beta)$, $Y=S(X,v,\beta)$. This map in $Y$ sends $|Y|\le2\cdot10^{-13}$ into itself, since the unstable comparison gives $|v|<10^{-12}$. Its derivative has modulus at most $10^{-8}B^n$. Define the closure residual and the original normal gap by

$$
P(X,\beta)=U(X,v,\beta)-f(X,Y,\beta),\qquad
g(X,\beta)=U(X,\psi(X),\beta)-\chi(S(X,\psi(X),\beta)).
$$

Here and below graph arguments suppress $\beta$. The estimate $|f-\chi(Y)|\le m^{-n}|X-X_s|<1.06\cdot10^{-13}$ implies $P$ and $g$ have signs $-,+$ on the $\beta$ faces. A sharper estimate uses the mean value theorem for $f(X,Y)-f(X_s,Y)$ and the product bound above. The absolute difference between $P-g$ and $-(f-\chi(Y))$ is at most $(1+L)10^{-8}B^n(|Y|+L\delta m^{-n})$ by comparison with the unstable graph. Therefore

$$
0.99989<\frac{(P-g)\lambda(\beta)^n}{-X}<1.00011 .
$$

Write $\rho=1-k_Y S_v$. For $i=X,\beta$ the substituted derivatives are

$$
v_i=(k_i+k_Y S_i)/\rho,\quad Y_i=S_i+S_v v_i,\qquad
P_i=U_i+U_v v_i-f_i-f_Y Y_i.
$$

For $i=X$, $j=X,\beta$, define $A^Z=Z_{ij}+Z_{iv}v_j+Z_{vj}v_i+Z_{vv}v_i v_j$ for $Z=U,S$, and $C^w=w_{ij}+w_{iY}Y_j+w_{Yj}Y_i+w_{YY}Y_i Y_j$ for $w=f,k$. Then

$$
v_{ij}=(C^k+k_Y A^S)/\rho,\quad Y_{ij}=A^S+S_v v_{ij},\quad
P_{ij}=A^U+U_v v_{ij}-C^f-f_Y Y_{ij}.
$$

Apply the same formulas with $k=\psi(X)$ and $f=\chi(Y)$ for $g_\beta,g_X,g_{XX}$. The triangle inequalities in `closure()` give

$$
\begin{aligned}
3.37285&<P_\beta,g_\beta<3.37308,\\
2.12009\cdot10^{13}&<P_{XX},g_{XX}<2.12024\cdot10^{13},\\
|P_{X\beta}|&<2\cdot10^9.
\end{aligned}
$$

On the $X$ faces both $P_X$ and $g_X$ have signs $-,+$ with modulus above $0.00015$. Each function therefore has a unique interior minimum in $X$. The minimum of $g$ increases strictly with $\beta$ and vanishes at the unique tangency in this box. The box is inside the original uniqueness domain, so this is the same $\beta_*$.

## 4. Finding the entire strict interval

The local passage derivative in input and output coordinates is

$$
\begin{pmatrix}1/f_X&-f_Y/f_X\\k_X/f_X&k_Y-k_X f_Y/f_X\end{pmatrix}.
$$

Multiplying by the excursion derivative gives trace $\tau$ and determinant $D=\Delta k_Y/f_X$ for the composite, where $\Delta=U_X S_v-U_v S_X$. Set

$$
R=\frac{f_X+\Delta k_Y}{\rho},\qquad q=\frac{\tau}{1+D}.
$$

Direct substitution gives $P_X=(q-1)R$. In fact $\rho P_X=f_X(\tau-1-D)$. The bounds above give $|\Delta|<10^{-9}$ and $|D|<10^{-70}$, using $B^n|\lambda|^n\le(1.65 B)^{27}$. Differentiating $R$ after substitution gives $|R_X|,|R_\beta|<20000$. The verifier uses $|\partial_i \Delta|<10^{14}$ and $|\partial_i k_Y|,|\partial_i f_X|\le10000(1+|Y_i|)$ here. Also

$$
0.99989<R\lambda(\beta)^n<1.00011.
$$

Prescribe $|q|\le1.1$ and solve $\Psi=P_X-(q-1)R=0$. The face signs persist since $2.1|R|<3\cdot10^{-6}$. Since $\Psi_X>2.12\cdot10^{13}$ there is exactly one $X$ for every $\beta,q$. Along this solution $|P_X|<3\cdot10^{-6}$ and $|\Psi_\beta|<2.01\cdot10^9$. Consequently $dP/d\beta=P_\beta-P_X\Psi_\beta/\Psi_X>3$. The face signs give exactly one $\beta(q)$ as well.

The Schur inequalities for the signed return reduce to $|q|<1$, since $|D|<1$. The endpoints have a signed multiplier $-1$ and $+1$, respectively. Implicit differentiation gives

$$
\boxed{\displaystyle
\beta'(q)=\frac{(1-q)R^2}{\Psi_X P_\beta-P_X\Psi_\beta}.}
$$

The denominator is positive throughout. The open image from $q=-1$ to $q=1$ is the entire maximal strict interval on this branch. Unique continuation in its interior and a neutral orbit at each end preclude extending it as a strict branch.

The $n$ local steps stay in the local square and the first excursion iterate leaves it by the [excursion certificate](../../docs/chua-infinity-certificate.md#4-a-global-return-of-the-exact-unstable-graph). A shorter signed period would divide $p$ and be at most $p/2\le n$, forcing all iterates inside. For odd $p$ the physical full return squares the signed composite and gives one symmetric orbit with $N=p$. For even $p$ it gives two inverse partners with $N=p/2$. These trajectories are entirely in the original local and excursion boxes, so the [peak and linking proof](../chua-infinite-components/README.md#4-counting-turns-near-the-homoclinic-connection) and [word calculation](../chua-separation/README.md#the-infinite-family) give $5N$ strict voltage maxima, linking pair $(2N,2N)$, $4N$ outward passages and cyclic word $(L^2R^2)^N$.

## 5. Converting to the finite prediction

At the fold $\beta_f=\beta(1)$ we have $\min_X P=0$. The difference $\min_X P-\min_X g$ lies between the extrema of $P-g$ at $\beta_f$. The derivative of $\min_X g$ is $g_\beta$ at its minimum. Thus $-(\beta_f-\beta_*)\lambda(\beta_f)^n$ lies between

$$
\frac{0.99989\cdot7.45837888\cdot10^{-8}}{3.37308}
\quad\text{and}\quad
\frac{1.00011\cdot7.45837891\cdot10^{-8}}{3.37285}.
$$

Integration of $\beta'(q)$ first gives $W_p<3\cdot10^{-14}m^{-2n}$, using $\int_{-1}^1(1-q)\,dq=2$. Hence $|\beta(q)-\beta_*|<2.22\cdot10^{-8}m^{-n}$ throughout the closed window. The sum of the $n$ factor deviations in $(\lambda_*/\lambda(\beta(q)))^n$ is bounded by $n\cdot210\cdot2.22\cdot10^{-8}m^{-n-1}$, decreasing from $n=27$. The product differs from one by less than $10^{-9}$.

Apply this bound to the fold estimate and add at most $W_p|\lambda_*|^n$ for an arbitrary point in the window. To bound that term, inside the integral write

$$
R^2|\lambda_*|^n=|R\lambda(\beta)^n|^2
\left|\frac{\lambda_*}{\lambda(\beta)}\right|^n |\lambda(\beta)|^{-n}.
$$

The same denominator bound as before gives $W_p|\lambda_*|^n<3\cdot10^{-14}(1+10^{-9})m^{-n}$. For the width integrate the derivative again, now enclosing $R\lambda_*^n$ between $0.99989(1-10^{-9})$ and $1.00011(1+10^{-9})$. Bound the denominator using Section 3, $|\Psi_X-P_{XX}|\le2.1\cdot20000$ and $|P_X\Psi_\beta|<3\cdot10^{-6}\cdot2.01\cdot10^9$. These are the substitutions in `prediction()` giving all three displayed enclosures. The same integration gives an internal prediction. For $-1\le q_1<q_2\le1$ the quantity

$$
\frac{4(\beta(q_2)-\beta(q_1))\lambda_*^{2n}}
{(1-q_1)^2-(1-q_2)^2}
$$

obeys the same bounds as $W_p\lambda_*^{2n}$.

## 6. A numerical enclosure of the exact tangency

The [calculator](../../research/chua_finite_width/predict.py) stores exact decimal centers `BETA` and `LAMBDA`. The certified radii are $4\cdot10^{-102}$ for $\beta_*$ and $10^{-99}$ for $|\lambda_*|$. Here is how three finite trajectories suffice to control the two infinite tails.

Set $\ell=26$ and $\beta=$ `BETA`. The [verifier](../../research/chua_finite_width/verify.py) starts at $(x,0)$ for $x=$ `SHOT` and its two neighbors at distance $10^{-63}$. These decimal guesses came from a numerical double root of the terminal abscissa in a finite shooting problem. Their accuracy is checked independently. Follow each trajectory for $\ell+27+\ell$ signed returns, enclosing all flights. Write $(X,v)$ after $\ell$ steps, $(U,Y)$ after the excursion and $t$ for the final abscissa. The first and last passages lie in the local square of radius $0.8\delta$, and $(X,v)$ lies in Section 1's smaller excursion box.

By uniqueness $v=k_\ell(X,0)$ and $U=f_\ell(t,Y)$. The unstable comparison bounds $|v-\psi(X)|$ by $L\delta(B/m)^\ell$. The stable comparison bounds $|f_\ell(0,Y)-\chi(Y)|$ by the same quantity. It follows that

$$
\left|g(X,\beta)-\big(f_\ell(t,Y)-f_\ell(0,Y)\big)\right|
\le1.01\cdot10^{-10}(B/m)^\ell<4\cdot10^{-107}.
$$

By Section 2 the parenthesized difference is $t\lambda(\beta)^{-\ell}$ times a number between $0.999892$ and $1.000108$. The resulting interval for $g$ lies above $10^{-103}$ at the two outside shots and within $\pm10^{-104}$ at the middle shot. Their $X$ coordinates are strictly ordered and span less than $10^{-57}$. Convexity puts the minimum between the outer shots. Taylor expansion from the minimum gives

$$
|\min_X g(X,\beta)|\le10^{-104}+\tfrac12(2.13\cdot10^{13})(10^{-57})^2 .
$$

Divide by the lower bound on $g_\beta$ to obtain the stated parameter radius. The saddle derivative at `BETA` gives the unstable eigenvalue by the quadratic formula. Adding $210$ times the parameter radius proves the stated multiplier enclosure.

## 7. Validating an interior interval

For a fixed $p$ use the same local passage followed by the excursion. At a trial parameter $\beta_t$, start a shot at $(u,y)$, reach $(X,v)$ after $n$ steps and $(U,S)$ at step $p$. All bounds on the local and excursion boxes are checked along the shot. Then $u=f(X,y)$ and $v=k(X,y)$. At fixed $X$ replace $y$ by the exact $Y$ from Section 3. Contraction and the bound on $k_Y$ give

$$
|Y-y|\le\frac{|S-y|}{1-10^{-8}B^n},\qquad
|P(X,\beta_t)-(U-u)|\le
\frac{L+10^{-8}B^n}{1-10^{-8}B^n}|S-y|<0.00101|S-y|
$$

when $S\ne y$, with zero error when $S=y$. Thus a finite shot encloses the true closure residual without requiring exact closure of the second coordinate.

The numerical step in `candidate()` targets $P_X=0$ and $P\approx-4.7165\cdot10^{-14}\lambda_*^{-2n}$, about halfway across the window in $\beta$. The validator checks three rounded shots at the same trial parameter. Order their terminal local abscissae as $X_l<X_c<X_r$. The two outside residuals must strictly exceed the middle value $P_c<0$. Put $h=\max(X_c-X_l,X_r-X_c)$. Strict convexity and Taylor's formula give

$$
P_c-\tfrac12(2.12024\cdot10^{13})h^2\le
P_{\min}=\min_X P(X,\beta_t)\le P_c .
$$

Since $\min_X P(X,\beta_f)=0$ and the derivative of the minimum equals $P_\beta$ at its minimizing point, the mean value theorem gives

$$
d_f=\beta_f-\beta_t \in \frac{-P_{\min}}{[3.37285,3.37308]} .
$$

The complete strict interval is $(\beta_t+d_f-W_p,\beta_t+d_f)$. With the enclosures of $d_f$ and $W_p$, the last three tests in `verify_three()` check the **printed decimal** center and radius, including rounding,

$$
d_f-W_p<c-\beta_t-r,\qquad c-\beta_t+r<d_f,\qquad 2r>0.994W_p .
$$

No accuracy assumption on the initial numerical guess is needed.

### A terminating construction for every signed period

There is also a slower way to choose a guaranteed interior parameter using the bounds above alone. The following bisection argument proves computability for every $p\ge54$. The executable calculator uses the faster three-shot test.

Put $w=2.7\cdot10^{-14}(1.65)^{-2n}<W_p$ and $\epsilon=10^{-5}w$. Find a rational $b_f$ within $\epsilon$ of $\beta_f$ by bisecting the original two $\beta$ faces of Section 1. At each midpoint enclose $\min_X P$ to radius $\epsilon$. If the sign is determined, retain the half containing the zero. If the enclosure contains zero, the exact minimum has modulus at most $2\epsilon$ and its derivative exceeds 3, so that midpoint already works. Otherwise stop once the bracket has radius at most $\epsilon$.

Here is a finite way to perform the inner minimization. We have $|P_X|<0.001$ throughout the box by Section 3, and $P_{XX}>2\cdot10^{13}$. Bisect the two $X$ faces to locate the zero of $P_X$ to distance $500\epsilon$. Enclose $P_X$ to radius $\epsilon$ at each midpoint. If zero remains possible, the current midpoint is within $2\epsilon/(2\cdot10^{13})$ of the minimizer. Otherwise keep the indicated half until the target radius is reached. Enclose $P$ at the resulting point to radius $\epsilon/2$. Allowing for displacement gives the required radius $\epsilon$.

These evaluations admit arbitrary accuracy. The saddle and both local and closing passages use contractions with explicit constants strictly below one. For a contraction of constant $k$, the distance to its fixed point is at most the residual divided by $1-k$. The scalar inverse in the local contraction has derivative denominator bounded away from zero. Each flight is computable by the matrix exponential and a transverse first crossing, which can be isolated by refining time intervals. The formulas for $P_X$ then use finite compositions and divisions with denominators bounded away from zero. Thus arbitrary precision evaluation with decreasing errors suffices, even if a bisection lands exactly on a root.

Finally compute a positive rational $w_0$ within relative error $10^{-6}$ of $2.796715\cdot10^{-14}|\lambda(b_f)|^{-2n}$. The factor estimate of Section 5 still applies at $b_f$, since $|b_f-\beta_*|\le2.22\cdot10^{-8}m^{-n}+\epsilon$. Using this slightly enlarged bound still gives a product error below $10^{-9}$. Therefore $0.99969<w_0/W_p<1.00031$. Both endpoints of

$$
[\, b_f-0.998w_0,\ b_f-0.002w_0\,]
$$

lie strictly between $\beta_f-W_p$ and $\beta_f$, since $|b_f-\beta_f|<10^{-5}W_p$. Its length exceeds $0.994W_p$. This construction needs neither the decimal tangency center to unlimited precision nor convergence of the numerical shooting iteration.
