# A width law for long cycles near the certified connection

Start at the [certified quadratic tangency](../../docs/chua-infinity-certificate.md). Use its signed first return $H_\beta$ from an upward zero crossing of $x$ to the next downward crossing, followed by central inversion. Its ordinary upward first return is $P_\beta=H_\beta^2$. The lossless parameters are $\alpha=9$, $m_0=-8/7$, $m_1=-5/7$. The saddle is fixed by $H_\beta$. At $\beta=\beta_*$ its unstable eigenvalue is $\lambda<0$ with

$$
\Lambda=\lambda^2,\qquad 2.7134317828<\Lambda<2.7134317831.
$$

## Statement

For every sufficiently large integer $p=n+27$ there is a window of attracting cycles that make one excursion through the certified connection and spend $n$ signed returns near the saddle. The least signed period is $p$. Write $W_p$ for the width in β and $\beta_p$ for **any** point of this window. Then

$$
\beta_p-\beta_*=D\lambda^{-n}(1+o(1)),\qquad
W_p=C\Lambda^{-n}(1+o(1)).
$$

The limiting constants obey

$$
-2.212\times10^{-8}<D<-2.210\times10^{-8},\qquad
2.763\times10^{-14}<C<2.831\times10^{-14}.
$$

A prediction which eliminates both $n$ and the eigenvalue is

$$
\boxed{\displaystyle
\lim_{p\to\infty}\frac{W_p}{(\beta_p-\beta_*)^2}=Q,
\qquad 56.53<Q<57.88.}
$$

The [global separation proof](README.md) supplies the count of strict maxima and a topological invariant. The following table uses $N$ upward returns per least full period.

| Signed period | Physical orbit | Peaks | Linking numbers | Side of $\beta_*$ |
|---|---|---:|---|---|
| $p=N$ odd | One centrally symmetric orbit | $5N$ | $(2N,2N)$ | Below |
| $p=2N$ | Two distinct inverse partners | $5N$ each | $(2N,2N)$ each | Above |

Indeed the signed section visits normalize all negative crossings by inversion. If $p$ is odd, after $p$ half returns the physical state is inverted. If $p$ is even it returns directly. Earlier closure or identification with an inverted partner in the even case would give a shorter signed period. An inversion of an orbit into itself acts by a half-period translation by uniqueness and the absence of a fixed point on the cycle.

For every sufficiently large odd $N$, the symmetric and asymmetric windows thus have the same counts, yet

$$
\frac{W_N}{W_{2N}}\sim\Lambda^N.
$$

Within either parity the limiting quotient $W_{p+2}/W_p$ is $\Lambda^{-2}$, between 0.1358195179 and 0.1358195180. These statements concern a specified single-excursion family. The [finite proof](../chua-finite-width/README.md) supplies a sufficient first index $p=54$, uniform error bounds and a constructive interior interval. The asymptotic argument alone does not identify a particular archived orbit. A whole parameter interval can contain other attracting cycles.

### Comparison with finite data

The following numerical check uses the [forecast table](../chua-layer-forecast/forecast.csv). Divide the nominal difference between the upper and lower β events by the squared distance between the marker and the [stored tangency center](../chua-layer-infinity/connection-center.json), using the unshifted columns.

| Record | Event separation | Separation divided by squared distance |
|---|---:|---:|
| P55 | $2.24132\times10^{-7}$ | 55.526 |
| P65 | $3.17590\times10^{-8}$ | 56.484 |
| P75 | $4.39492\times10^{-9}$ | 56.901 |
| P85 | $6.01702\times10^{-10}$ | 57.076 |

This illustrates the scale of the prediction. The limit interval for $Q$ is derived from the invariant graphs and the tangency, independently of these four values. An asymptotic interval need not enclose a finite observation.

## 1. Local passage with two endpoints prescribed

Use the saddle-centered coordinates $(u,s)$ and constants in [the tangency certificate](../../docs/chua-infinity-certificate.md#2-a-certified-saddle-and-local-coordinates). Write the local signed map as $(F,G)$, with the β dependence suppressed. The invariant graphs are $u=\chi(s)$ and $s=\psi(u)$ on $[-\delta,\delta]$, $\delta=10^{-7}$. The verified bounds are

$$
F_u<-a,\quad |F_s|\le b,\quad |G_u|\le c,\quad |G_s|\le d,
\qquad (a,b,c,d)=(1.6469,0.00035,0.00024,0.00032).
$$

All second derivatives in state have magnitude at most 1500. Both graph slopes have magnitude at most $L=0.001$, both second derivatives at most 2000.

Prescribe $u_n=X$, $s_0=Y$ with $|X|,|Y|<0.8\delta$. Solve the $n$ iterations for the intervening coordinates. First solve $F(u,s)=U$ for $u=f(U,s)$. For $|U|,|s|\le0.8\delta$ the image covers $U$ by monotonicity and $|F(0,s)|\le b|s|$. In particular $|f|\le0.8\delta(1+b)/a$. Iterate the simultaneous assignments

$$
u_j\gets f(u_{j+1},s_j),\qquad
s_{j+1}\gets G(f(u_{j+1},s_j),s_j),\quad 0\le j<n .
$$

This maps the sup ball into itself and contracts with constant at most $\max((1+b)/a,c(1+b)/a+d)<0.61$. Thus every finite passage is unique in this ball. The same assignments on forward or backward semi-infinite strings with one endpoint prescribed give the stable or unstable graph by uniqueness. For example, on the stable graph $|G(\chi(s),s)|\le(cL+d)|s|$, and on the unstable graph the inverse contracts by $1/(a-bL)$.

The signed map is real analytic in the state and parameter on a neighborhood of the local square and of each excursion point, by the transverse implicit equations of the flights. The saddle center is analytic by hyperbolicity. We record why the asymptotics below can be differentiated. The compact real domains of the two assignments admit a common small complex neighborhood with derivative row sums below $0.7$ in the two state arguments. The real image lies strictly inside the state interval. A small complex tube around that interval maps into itself by the derivative bound, after taking the parameter tube small enough to use less than the remaining $0.3$ of the radius. The same argument applies on slightly larger real boxes, for instance $0.9\delta$. The contractions are uniform in the string length, including the two semi-infinite cases. Holomorphic iterates started at zero converge uniformly, so all these functions, including both graphs, are holomorphic on smaller fixed tubes. Cauchy estimates on nested tubes apply to each fixed finite order of differentiation. This argument only uses local analyticity along the specified itineraries.

## 2. The two small cross derivatives

At the incoming end use $(u-\chi(s),s)$, at the outgoing end use $(u,s-\psi(u))$. Define

$$
e_n(X,Y)=u_0-\chi(Y),\qquad r_n(X,Y)=s_n-\psi(X).
$$

In these coordinates the passage maps $(e_n,Y)$ to $(X,r_n)$. Let $\lambda(\beta)$ denote the unstable signed multiplier. On smaller endpoint and parameter neighborhoods we have, with convergence of all derivatives of fixed finite order,

$$
\lambda(\beta)^n e_n(X,Y)\longrightarrow \mathcal L(X,Y,\beta),
\qquad r_n=O(0.001^n).
$$

Here is a proof and a formula for the limit. Write $x=u-\chi(s)$, $y=s-\psi(u)$ along the local segment. Invariance gives $x'=A(u,s)x$, $y'=B(u,s)y$ with analytic divided differences. For $A$ take that of $F-\chi\circ G$ in $u$ at $\chi(s)$, and for $B$ that of $G-\psi\circ F$ in $s$ at $\psi(u)$. These formulas are used only along the passage. When varying $s$ between its two values at fixed $u$, the argument of $\psi$ moves by at most $2b\delta$ from $u_{j+1}$, so stays in the chart. The derivatives give $|A|\ge a-Lc$, $|B|\le d+Lb$ and $A(0,0)=\lambda(\beta)$ by the left eigenvector normal to the stable tangent. On smaller complex tubes $|A|>1.6$ and $|B|<0.001$. Consequently $|x_j|=O(1.6^{j-n})$ and $|y_j|=O(0.001^j)$. The change to $(x,y)$ has bounded inverse derivative there, so the sum of the two bounds also controls $|u_j|+|s_j|$.

In the identity

$$
\lambda(\beta)^n e_n=(X-\chi(s_n))
\prod_{j=0}^{n-1}\frac{\lambda(\beta)}{A(u_j,s_j)}
$$

the factors differ from one by $O(1.6^{j-n}+0.001^j)$. Thus the middle product after removing $k$ terms at either end tends uniformly to one as $k$ increases, for all $n\ge2k$. For each fixed index measured from the incoming end the states converge to the forward stable orbit from $(\chi(Y),Y)$, since $x_0\to0$. Measured from the outgoing end they converge to the backward unstable orbit ending at $(X,\psi(X))$, since $y_n\to0$ and the return is locally invertible. This proves uniform convergence of the product, also on smaller complex neighborhoods. Differentiability of the limits follows as above.

For the incoming tail let $s_0=Y$, $s_{j+1}=G(\chi(s_j),s_j)$ and set

$$
A_s(s_j)=F_u(\chi(s_j),s_j)-\chi'(s_{j+1})G_u(\chi(s_j),s_j),
\qquad B_s(Y)=\prod_{j\ge0}\frac{\lambda(\beta)}{A_s(s_j)}.
$$

For the outgoing tail put $f_u^*(u)=F(u,\psi(u))$, $v_0=X$ and $v_j=(f_u^*)^{-1}(v_{j-1})$. The superscript distinguishes this scalar map from the partial derivative $F_u$. Telescoping the last $k$ factors with $X-\chi(\psi(X))$ gives $\lambda(\beta)^k(v_k-\chi(\psi(v_k)))$. Therefore

$$
\mathcal L=(1-\chi'(0)\psi'(0))B_s(Y)\phi(X),\qquad
\phi(X)=\lim_{k\to\infty}\lambda(\beta)^k v_k.
$$

In particular $\phi(X)/X$ and $\phi'(X)$ are respectively the products over $j\ge1$ of $\lambda(\beta)v_j/f_u^*(v_j)$ and $\lambda(\beta)/(f_u^*)'(v_j)$. All factors are positive on the real passage. The bounds in Section 5 ensure $\mathcal L_X>0$ at the tangency.

## 3. Closing the excursion

Write the map of the 27 excursion steps in the two chosen endpoint charts as

$$
(X,r)\mapsto(g(X,r,\beta),h(X,r,\beta)).
$$

The input in the original saddle coordinates is $(X,\psi(X)+r)$. If the output there is $(U,S)$, then $g=U-\chi(S)$ and $h=S$. In particular $g(X,0,\beta)$ is exactly the certified normal gap. At the tangency $(X_*,0,\beta_*)$,

$$
g=g_X=0,\quad g_{XX}>0,\quad g_\beta>0,\quad Y_*=h(X_*,0,\beta_*).
$$

The certificate puts $X_*$ within $10^{-14}$ of $-7.458378892991355\ldots\times10^{-8}$ and $|Y_*|<10^{-10}$. Both endpoints are strictly inside the cross domain. The first excursion iterate has $u>1.22857\times10^{-7}$, outside the local square.

Solve $Y=h(X,r_n(X,Y,\beta),\beta)$ near $Y_*$ by the implicit function theorem. The derivative in $Y$ of the right side tends to zero. With this solution substituted the closure equation is

$$
\Phi_n(X,\beta)=g(X,r_n,\beta)-e_n=0 .
$$

Denote the Jacobian determinant of the excursion by $\Delta=g_X h_r-g_r h_X$. Write $e,r$ for $e_n,r_n$ and use their **partial** derivatives before the substitution for $Y$. Differentiation of the mixed-endpoint passage gives its derivative from input to output,

$$
\begin{pmatrix}1/e_X&-e_Y/e_X\\ r_X/e_X&r_Y-r_X e_Y/e_X\end{pmatrix}.
$$

Here $e_X$ is nonzero for large $n$ by Section 2. Multiplying by the excursion derivative gives trace $\tau$ and determinant $D_n=\Delta r_Y/e_X=o(1)$ for the composite signed return. Prescribe $q=\tau/(1+D_n)$ by imposing

$$
\Psi_n=g_X+g_r r_X-e_Y(h_X+h_r r_X)+h_r r_Y e_X
-q(e_X+\Delta r_Y)=0 .
$$

The pair $(\Phi_n,\Psi_n)$ converges in $C^1$ to $(g(X,0,\beta),g_X(X,0,\beta))$ uniformly for $|q|\le 1.1$. Its limiting Jacobian in $(X,\beta)$ has determinant $-g_\beta g_{XX}\ne0$. Thus for all large $n$ the equations have a unique solution in a common small neighborhood for each such $q$, depending smoothly on $q$. For instance precondition by the limiting inverse and shrink the box so the fixed-point map contracts uniformly into its interior. This proves existence of the entire chart. The two strict Schur inequalities $1\pm\tau+D_n>0$ now reduce to $|q|<1$ since $|D_n|<1$. For odd $p$ the physical full return squares this signed return. Strict attraction is equivalent in either convention.

These solutions have **least** signed period $p=n+27$. The $n$ consecutive local steps stay inside the local square and at least one excursion iterate lies outside. If the orbit repeated a shorter period it would be at most $p/2<n$, forcing every iterate into the square. All return points approach the union of the saddle and its homoclinic orbit uniformly, using the central decay estimates in Section 2 and convergence on the fixed excursion. Hence they enter the neighborhood used for the peak and linking counts in [the component theorem](README.md).

## 4. Width and location

The residual at $(X_*,\beta_*)$ is $O(n|\lambda|^{-n})$ by Section 2, so the uniform inverse bound gives the same order of displacement of $(X,\beta)$ from that point. Consequently $\lambda(\beta)^n/\lambda^n\to1$ uniformly. Expanding $\Phi_n=0$ at the tangency uses $g_X=0$ and yields

$$
\beta-\beta_*=\frac{\mathcal L_*}{g_\beta}\lambda^{-n}(1+o(1)).
$$

A star on $\mathcal L$ or its partial derivative means evaluation at $(X_*,Y_*,\beta_*)$. The derivatives of $g$ in limiting coefficients are at $(X_*,0,\beta_*)$. Differentiating the two closure equations in $q$, their right-hand side is $(0,e_X+\Delta r_Y)^T$ after moving the explicit $q$ term across the equality. The limiting inverse gives

$$
X'(q)=\lambda^{-n}\left(\frac{\mathcal L_{X,*}}{g_{XX}}+o(1)\right).
$$

Direct substitution of $Y_X=(h_X+h_r r_X)/(1-h_r r_Y)$ gives the exact identity

$$
(1-h_r r_Y)\Phi_{n,X}=-e_X(1-\tau+D_n).
$$

Thus $\beta'=-X'\Phi_{n,X}/\Phi_{n,\beta}$ satisfies

$$
\beta'(q)=(1-q)\Lambda^{-n}
\left(\frac{\mathcal L_{X,*}^2}{g_\beta g_{XX}}+o(1)\right).
$$

The remainder in parentheses tends to zero uniformly and the leading coefficient is positive. Each branch is strictly increasing from $q=-1$ to $q=1$. The endpoints are neutral and continuation of this chart beyond either violates strict attraction. Thus the image of $-1<q<1$ is the entire maximal open β interval of this strict branch on the specified transect. Local uniqueness prevents switching to a different continuation at an interior β, and continuity would force a neutral orbit at either endpoint. This width makes no assertion about the projection of a global four-parameter component. Integration yields

$$
D=\frac{\mathcal L_*}{g_\beta},\qquad
C=\frac{2\mathcal L_{X,*}^2}{g_\beta g_{XX}},\qquad
Q=\frac{C}{D^2}=\frac{2g_\beta}{g_{XX}}\left(\frac{\phi'(X_*)}{\phi(X_*)}\right)^2 .
$$

The same argument with another fixed excursion and a different signed return needs the corresponding transverse, analytic and dissipative hypotheses. It makes no prediction of a unique width from peak count alone.

## 5. Bounding the constants

The original [graph and gap bounds](../../docs/chua-infinity-certificate.md) give

$$
3.3728<g_\beta<3.3731,\qquad
2.0956\times10^{13}<g_{XX}<2.1447\times10^{13}.
$$

Take $m=1.64689$, $M=1504$. The scalar unstable derivative has modulus at least $a-bL>m$ and second derivative bounded by $1500(1+L)^2+2000b<M$. The stable normal factor has modulus at least $a-Lc>m$. Its derivative in $s$ has modulus at most $1500(1+L)^2+2000(cL+d)c<M$. Also $|s_j|\le\delta(0.000321)^j$, $|v_j|\le |X_*|m^{-j}$. With

$$
\epsilon=\frac{M|X_*|}{2m(m-1)},\qquad
\eta=\frac{M\delta}{m(1-0.000321)},
$$

the sum of absolute deviations from one of the factors in $B_s$ is at most $\eta$. For $\phi(X_*)/X_*$ it is at most $\epsilon$ by the second derivative remainder at zero, and for $\phi'(X_*)$ it is at most $2\epsilon$. For $X_*\phi'(X_*)/\phi(X_*)$ the factors are $f_u^*(v_j)/(v_j(f_u^*)'(v_j))$. The Taylor remainder based at $v_j$ now gives the sharper sum $\epsilon$. A product of positive factors with deviation sum at most $z<1$ lies between $1-z$ and $(1-z)^{-1}$. Including the factor $1-\chi'(0)\psi'(0)$ adds at most $10^{-6}$ to a deviation sum. Substitution gives the stated intervals, checked by [the verifier](../../research/chua_infinite_components/verify.py).

This is a local derivation of the single-excursion scaling for the certified Chua constants. The general mechanism of sink cascades at quadratic homoclinic tangencies is classical, as discussed in [the earlier report](../../docs/chua-infinity-certificate.md#5-application-of-the-sink-cascade-theorem).
