# An initial condition that actually converges

The [inverse calculation](../chua-torus/README.md) distinguishes two uses of a window. A center gives a large tolerance if $\beta$ drifts. A launch gives a specific decimal $\beta$ and a small set of initial conditions proven to converge at that setting. The two tolerances apply separately.

This page proves the launch test in [target.py](../../research/chua_torus_width/target.py) at every $N\ge47$ for which its interval checks pass. The [finite table](../chua-torus-windows/README.md) uses a separate section test. Use exact decimal data from [the saved runs](launches.json). The state coordinates here are $x=0$, $y>0$, $z<0$ at departure on the saddle side of the excursion. For the mirror reverse the signs of both $y$ and $z$.

## The measured quantities

Use the notation of the [width proof](README.md#2-closing-the-cycle-and-measuring-its-width). Put $k=N-22$, $\sigma=\lambda_*^{-k}>0$, $\eta=(-1)^k$,
$$
C=4.7683\cdot10^{12},\qquad h=\sigma/C,\qquad d=\sigma^2/C.
$$
Here $h$ is a length in the unstable coordinate. Denote the minimum of the closure residual by $P_m=P(X_m,\beta)$.

The numerical step proposes $\beta$ and three initial points $(u,y)$ at entry into the local passage. It solves a multiple shooting problem for a minimum about one quarter of a width below the fold. The interval step starts over at rounded decimals, reconstructs the exact saddle for this $\beta$, follows $k$ local returns to $(X,v)$ and 22 further returns to $(U,S)$, and checks all first hits. Each shot gives $u=f(X,y)$, $v=l(X,y)$. At fixed $X$ the correction from $y$ to the exact solution $Y$ of $Y=S(X,l(X,Y))$ is at most $|S-y|/(1-6\cdot10^{-9}B^k)$. Therefore

$$
|P(X,\beta)-(U-u)|\le 0.00101|S-y|.
$$

The two side shots have larger residual than the middle one. Thus $X_m$ lies between them by strict convexity. For the middle shot $(X_0,v_0)$ the checks and the curvature bound give

$$
|X_0-X_m|<0.02 h,\qquad
|X_0-a_0|<1.5\cdot10^{-17},\qquad
-0.505<P_m/d<-0.495 .
$$

Since the derivative of the minimum in $\beta$ lies in $(2.086708,2.086789)$, dividing $-P_m$ by this interval encloses the displacement to the fold $\beta_f$. The code verifies $W_N/5<\beta_f-\beta<3W_N/10$. Thus $\beta$ is strictly inside the window and the [multiplier transfer bounds](README.md#2-closing-the-cycle-and-measuring-its-width) apply. The other end is $\beta_f-W_N$. Subtracting half the width gives a center estimate. Both endpoints of the separately printed closed tolerance are checked inside the window. Its length exceeds $0.994 W_N$.

## A contracting return

Use coordinates
$$
t=\eta(X-X_m)/h,\qquad z_s=(v-\psi(X))/d.
$$
Consider $-1.6\le t\le0.1$, $|z_s|\le1$. This box is inside the excursion chart since $\sigma<1.21\cdot10^{-6}$ and $|\psi(X)|<7\cdot10^{-14}$. Write
$$
Y'=S(X,v),\qquad f(X',Y')=U(X,v),\qquad v'=l(X',Y').
$$
These equations construct the next departure by one excursion and $k$ local turns. For the abscissa use
$$
H(X,v)=U(X,v)-f(X,S(X,v)),\qquad
f(X',Y')-f(X,Y')=H(X,v).
$$
We have $|H_v|<6.1\cdot10^{-9}$. The ordinate $\bar v$ for the scalar closure satisfies $|\bar v-\psi(X)|\le B^k(1.1\cdot10^{-11}+L\delta)<10^{-6}d$, since $B\lambda_*^2<0.001$ and $k\ge25$. Hence $|H-P|<7\cdot10^{-9} d$. Taylor expansion about $X_m$ gives

$$
\left|H/d-P_m/d-t^2/2\right|<0.00006 .
$$

Indeed $|P_{XX}/C-1|<0.000031$. The passage has $|f_X/(\eta\sigma)-1|<0.000044$. It therefore covers the target uniquely within $h$ of $X$ by the intermediate value theorem. The extra room stays inside $|X-a_0|<1.8\cdot10^{-17}$. The result satisfies
$$
|t'-(t+t^2/2-1/2)|<0.006,\qquad |z_s'|<10^{-6}.
$$
The second bound uses the same $B^k$ estimate as above. The first polynomial has minimum $-1$ and maximum $-0.395$ on the indicated interval. The image lies strictly in $[-1.1,-0.35]\times[-1,1]$ in the scaled coordinates.

Here are derivative details proving contraction on this smaller rectangle. For fixed $Y'$,
$$
|l_X(X,Y')-\psi'(X)|<0.0001\sigma.
$$
Use a forward difference of length $10^{-8}\sigma$ in the local passage domain. The function difference is bounded by $B^k(1.1\cdot10^{-11}+L\delta)$ and the second derivative difference by $6000+51$. Thus the bound follows from twice the value bound divided by the step plus half the second derivative bound times the step. The enlarged abscissa stays below $5.147\cdot10^{-8}$. The same bound with $0.00011$ holds for $\bar v_X-\psi'(X)$ by the closure formula and $|l_Y|\le B^k$.

Differentiate $H(X,\psi(X)+d z_s)$ holding $z_s$ fixed. Its $X$ derivative differs from $P_X$ by less than $10^{-6}\sigma$. In fact $|H_{Xv}|,|H_{vv}|<10^9$ by the excursion and passage bounds, so this difference is at most
$$
10^9(1+L)\cdot1.000001d+6.1\cdot10^{-9}\cdot0.00011\sigma .
$$
Also $|P_X/(\eta\sigma)-t|<0.00005$ and $|Y'_X|<0.00029$ along the input graph. Differentiating the difference of the two $f$ values therefore gives
$$
\left|\frac{\partial t'}{\partial t}-(1+t)\right|<0.001,\qquad
\left|\frac{\partial t'}{\partial z_s}\right|<10^{-7}.
$$
For the first inequality the numerator before division by $f_X(X',Y')$ is $f_X(X,Y')+dH/dX+(f_Y(X,Y')-f_Y(X',Y'))Y'_X$. Bound the last difference by $6000h$ and both $f_X$ factors by the relative bounds above. For the second inequality use $(U_v-f_Y(X',Y')S_v)d$ as the numerator before division by $f_X(X',Y')$ and scaling by $1/h$.

The first derivative row sum is below $0.66$ on the smaller rectangle. The second row sum is at most
$$
\frac{0.0001\sigma}{d}\,h\cdot0.66+
\frac{B^k}{d}(0.00029h+6\cdot10^{-9}d)<0.001 .
$$
Thus the return contracts in the sup norm. Its unique fixed point belongs to the strict branch of the width theorem because $q_s=1+P_X/R$ lies in $(-1,1)$ at that fixed point. The original, larger rectangle is inside its basin.

## The printed decimals

The middle shot gives $v_0=l(X_0,y)$ with $|v_0-\psi(X_0)|<10^{-6}d$. The final test applies $V^{-1}$ to the difference between the entire rounded physical section box and the middle shot. Both component errors are below $0.1d$. The graph has slope at most $0.001$, so these initial states satisfy $|t|<0.021$, $|z_s|<0.101$ and enter the contracting region. This is a guarantee for the exact equations. A finite-step simulation can lose this precision at intermediate times.

For each fixed $N$ there exist decimal data passing the mathematical test. At the fold $P_m=0$. Moving down by half a width makes $P_m<-0.505d$ by the derivative and width bounds. Thus one can first set $P_m=-d/2$, and the face and derivative bounds place its minimum well inside the test box. In detail the bound $|X_m-a_0|<1.5\cdot10^{-17}$ follows by bounding $|P_X(a_0)|$ by $8\cdot10^8\cdot5\cdot10^{-14}+9\cdot10^7\cdot1.4\cdot10^{-13}+10^{-23}+6\cdot10^{-9}\cdot0.00101+1.21\cdot10^{-6}+0.001\cdot0.00029$ and dividing by $4.76816\cdot10^{12}$. Choose side shots displaced by $0.01h$ in $X$, using the exact incoming ordinate for each. These three inputs may be rounded independently. For the ideal shots the fold displacement in units of $d$ lies between $0.23956$ and $0.23964$, and $0.9582<W_N/d<0.9586$. The center tolerance check has more than $0.002W_N$ clearance on each side. The bound $\|V^{-1}\|_\infty<3.115$ leaves room for a physical radius of $0.01d$. All strict tests then persist on open sets of input decimals. One could enumerate rational boxes with increasing precision, refining the reference decimals by the same graph contractions. The implemented fast Newton proposal is fallible. A failed numerical trial supplies no certificate.
