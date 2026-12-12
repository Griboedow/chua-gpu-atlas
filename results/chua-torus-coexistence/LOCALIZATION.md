# Locating infinitely many sinks within prescribed return branches

We need **all** the intermediate iterates of each attracting orbit to stay in known parts of the physical flow. We also want the exceptional part of its itinerary to be rare, with a bound independent of its period. The following analytic reduction gives both. The [knot theorem](README.md) applies it to the [asymmetric Chua saddle](../chua-torus-saddle/README.md).

## Local statement

Let $P_\mu$ be a real analytic family of surface diffeomorphisms on the open domains needed along a saddle fixed point and a complete homoclinic orbit at $\mu=0$. The saddle multipliers $\lambda,\nu$ satisfy

$$
0<|\nu|<1<|\lambda|,\qquad |\lambda\nu|<1 .
$$

Suppose the homoclinic contact is quadratic and the speed of its normal splitting in $\mu$ is nonzero. Both multipliers can be negative. Prescribe any sufficiently small neighborhood of the saddle and open neighborhoods of the one-step branches along the homoclinic orbit.

**Claim.** There is a fixed finite excursion length $L$ such that, for every sufficiently large integer $j$, parameter intervals $I_j$ tending to zero contain sets $E_j$ on which infinitely many strict sinks coexist. Every tail union $\bigcup_{j\ge j_0} E_j$ has Hausdorff dimension at least $1/2$. At each parameter in $E_j$, the supplied sinks use repetitions of $L$ excursion steps followed by $j$ local steps. A least period $d$ in blocks has least $P_\mu$-period $d(j+L)$. All steps are in the prescribed neighborhoods. The same itinerary applies to a single-block sink for other parameters in $I_j$.

In the notation below, with $\lambda_0=\lambda(0)$,
$$
\mu=\frac{s}{D}\lambda_0^{-j}+o(|\lambda_0|^{-j})
\quad(\mu\in I_j),\qquad
|I_j|\sim\frac{4}{|AD|}|\lambda_0|^{-2j}.
$$
The second quantity measures the chosen rescaling interval. It does **not** give the width of a coexistence set or a single stability window. The dimension bound concerns subsets of those shrinking intervals.

## Which theorem is imported?

We use Proposition 1.4 and Definition 1.1 of Berger and De Simoi, [On the Hausdorff Dimension of Newhouse Phenomena](https://doi.org/10.1007/s00023-015-0404-2), Ann. Henri Poincaré **17** (2016), 227–249 ([manuscript](https://arxiv.org/abs/1404.2308)). For a sufficiently small Hénon-like family on the plane
$$
(X,Y)\longmapsto
\big(X^2+a+Y+E(X,Y,a),\ b(X+F(X,Y,a))\big),\qquad -3<a<1,
$$
with small nonzero $b$, small determinant and both remainders small in joint $C^4$ norm, the parameter set giving infinitely many sinks has Hausdorff dimension at least $1/2$. Here $b$ is constant within each family and either sign is allowed by Definition 1.1. We use the result for Hénon-like families directly. Their general main theorem involves genericity for a linearization step. The construction below supplies the required rescaling for these analytic branches without assuming a nonresonance test or perturbing the given circuit family.

**Which dimension bound is needed?** Proposition 1.4 is stated for an individual family. The last step of its proof on p. 238 lets the size of the determinant go to zero. To avoid relying on an exact $1/2$ bound at a fixed nonzero determinant we only use the conclusion along a sequence with $|b_j|\to0$ and errors tending to zero. Lower bounds approaching $1/2$ suffice because the dimension of any tail union dominates the supremum of the dimensions in that tail.

## 1. Local coordinates

Continue the saddle and choose analytic coordinates depending on $\mu$ so that the local saddle map is
$$
p_\mu(x,y)=\big(\lambda x(1+xy\,f_\mu(x,y)),\
                  \nu y(1+xy\,g_\mu(x,y))\big).
$$
Only linearization **on the axes** and of the normal factors **along the axes** is needed.

Here are details of this coordinate choice. Take an analytic eigenbasis and translate the continued saddle to zero. A stable parameterization $k(t)=(0,t)+O(t^2)$ with $p_\mu k(t)=k(\nu t)$ is obtained by iterating $k(t)\mapsto p_\mu^{-1}(k(\nu t))$. On a small complex disk use the supremum norm of the remainder divided by $t^2$. The limiting Lipschitz bound in diagonal coordinates is $|\nu|^2\|Dp_\mu^{-1}(0)\|=|\nu|<1$. The first image of the linear parameterization has bounded remainder in this norm by Taylor expansion. A sufficiently large fixed ball of remainders maps into itself after shrinking the disk, with strict contraction uniform for complex parameters near zero. The uniform limit is joint analytic. Apply the same construction to the inverse map for the unstable parameterization with multiplier $1/\lambda$. The sum of the two parameterizations gives an invertible chart with linear restrictions on both axes.

Write the local map in this chart as $(\lambda x f_0(x,y),\nu y g_0(x,y))$, suppressing $\mu$, so $f_0(x,0)=g_0(0,y)=1$. Make the coordinate change
$$
(x,y)\longmapsto (x\phi(y),y\psi(x)),\qquad
\phi(y)=\prod_{k\ge0} f_0(0,\nu^k y),\qquad
\psi(x)=\prod_{k\ge1} g_0(\lambda^{-k}x,0)^{-1}.
$$
The products converge normally to nonzero analytic functions near zero, since deviations from one have uniform geometric bounds. The Jacobian at the origin is the identity. Substitution makes both multiplicative corrections equal to one on both axes, giving the stated factors $xy$.

## 2. A long local passage

For $j$ local steps prescribe final $x_j=u$ and initial $y_0=v$. Write $q(\mu)=\lambda(\mu)^{-j}$ and $r(\mu)=\nu(\mu)^j$. The remaining endpoints are
$$
x_0=q(\mu)\,U_j(u,v,\mu),\qquad y_j=r(\mu)\,V_j(u,v,\mu),
\qquad (U_j,V_j)=(u,v)+o(1).
$$
Convergence holds on a fixed complex neighborhood, including derivatives of each fixed order on smaller neighborhoods.

Indeed put $x_i=\lambda^{i-j}\xi_i$ and $y_i=\nu^i\eta_i$. Their product has size bounded by $|q(\mu)|\,|\lambda\nu|^i R^2$ on the sup ball $|\xi_i|,|\eta_i|\le R$. Solve the simultaneous equations
$$
\xi_i=u-\sum_{k=i}^{j-1}\xi_k x_k y_k f_\mu(x_k,y_k),\qquad
\eta_i=v+\sum_{k=0}^{i-1}\eta_k x_k y_k g_\mu(x_k,y_k).
$$
The sums and their Lipschitz bounds on that ball are $O(|q(\mu)|)$ by geometric summation. Take $R$ small enough to stay inside the local domain, $|u|,|v|<R/2$, and $j$ large. This is a uniform contraction, also for complex $\mu$ sufficiently close to zero. Use $U_j=\xi_0$, $V_j=\eta_j$ and Cauchy estimates. One can shrink $R$ at the start to make all these local laps as close to the saddle lap as required.

## 3. Centering the excursion

Choose an outgoing point $(s,0)$ and an incoming point $(0,t)$ of the homoclinic orbit in the chart, with $0<|s|,|t|<R/4$. Denote the fixed finite transition $P_\mu^L$ between their neighborhoods by $(G,H)$. At $(x,y,\mu)=(s,0,0)$,
$$
G=G_x=0,\quad H=t,\quad
A=G_{xx}/2\ne0,\quad B=G_y\ne0,\quad C=H_x\ne0,\quad D=G_\mu\ne0 .
$$
Here $BC\ne0$ follows from invertibility, and $D$ measures normal splitting because the local axes have been straightened in each parameter. Moving the two points farther down the corresponding tails preserves quadratic contact and nonzero speed.

For a proposed final unstable coordinate $u$ define
$$
R_j(x,y,\mu;u)=G(x,y,\mu)-q(\mu) U_j(u,H(x,y,\mu),\mu).
$$
A block consists of the excursion followed by the local passage. Its output is $(u,r(\mu)V_j(u,H(x,y,\mu),\mu))$ when $R_j=0$. Determine a center $(\bar x,\bar y,\bar\mu)$ by the three equations
$$
R_j=0,\qquad \partial_x R_j=0,\qquad
y-r(\mu)V_j(u,H(x,y,\mu),\mu)=0,\qquad u=x .
$$
The partial derivative holds $u$ fixed **before** substitution. These equations converge in $C^1$ to $(G,G_x,y)=0$, with invertible Jacobian at $(s,0,0)$ since $AD\ne0$. Thus for all large $j$ a nearby real center exists, by contraction with the limiting inverse Jacobian. Put $q=q(\bar\mu)$, $r=r(\bar\mu)$. The residual at $(s,0,0)$ is $O(|\lambda_0|^{-j})$, so the center displacement is of that order and $q/\lambda_0^{-j}\to1$. Also $\bar y=O(|r|)=o(|q|)$. Expanding the first equation gives $D\bar\mu=s q+o(|q|)$.

## 4. Checking both Hénon remainders

Set
$$
x=\bar x+\frac{q}{A}X,\qquad
y=\bar y+\frac{q^2}{AB}Y,\qquad
\mu=\bar\mu+\frac{q^2}{AD}a,\qquad
u=\bar x+\frac{q}{A}X'.
$$
The parameter image of $-3<a<1$ is $I_j$. On any fixed bounded complex boxes of scaled variables,
$$
\frac{A}{q^2} R_j=X^2+Y+a-X'+o(1).
$$
At the center the constant and linear-in-$X$ terms vanish. The coefficients $R_{j,xx}/2,R_{j,y},R_{j,\mu}$ tend to $A,B,D$, and $R_{j,u}/q\to-1$. The second derivatives involving $u$ tend to zero. All Taylor remainders are uniform by analyticity on fixed unscaled neighborhoods. On a larger bounded $X'$ box containing the range of $X^2+Y+a$ with room to spare, the equation for $X'$ is a contraction after adding the displayed expression to $X'$. It gives $X'=X^2+Y+a+o(1)$.

For the other coordinate, subtract the exact third center equation. We have $r(\mu)/r=1+O(j|q|^2)$, while $H-H(\bar x,\bar y,\bar\mu)=C q X/A+o(|q|)$. Since $V_{j,u}=o(1)$ and $V_{j,v}=1+o(1)$, the result is
$$
Y'=\frac{AB}{q^2}\left(r(\mu)V_j(u,H,\mu)-\bar y\right)
=b_j\big(X+o(1)\big),\qquad b_j=BC\,r/q .
$$
In particular $b_j$ is nonzero and tends to zero by dissipation. Both errors, including the error **after** division by $b_j$, tend to zero in joint $C^4$ on fixed real compact sets, by Cauchy estimates on slightly larger complex boxes.

## 5. Confinement and return to the physical flow

Multiply the two scaled remainders by a smooth cutoff in $(X,Y)$ equal to one on $[-5,5]^2$ and supported inside $[-6,6]^2$. This gives the required global families with uniformly small $C^4$ errors. Their Jacobian determinants divided by $-b_j$ are uniformly close to one, since the nonzero errors have bounded support. Each map is proper, agreeing at infinity with an invertible Hénon polynomial. A proper local diffeomorphism of the plane onto the plane is a covering and hence a diffeomorphism here. Surjectivity follows from its open and closed image.

**Every periodic orbit stays inside the unmodified box.** If $M$ is its maximum absolute $X$, then $|Y|\le |b_j|(M+1)$ everywhere. Evaluating at an iterate with $|X|=M$ gives $M^2\le M+4+|b_j|(M+1)$. For $|b_j|<1/2$ this forces $M<4$ and $|Y|<5$. Thus every iterate of any periodic sink supplied by Proposition 1.4 belongs to the actual return construction. The affine change of parameter for each fixed $j$ preserves Hausdorff dimension. Take $E_j$ to be the image of the infinite-sink set. Since $|b_j|=|BC|\,|\lambda(\bar\mu)\nu(\bar\mu)|^j\to0$, the tail-union bound follows. Every intermediate excursion step is near its prescribed point by finite-time continuity, and all $j$ local steps lie in the prescribed saddle neighborhood by Section 2.

To check the least period, choose a fixed small outgoing neighborhood about $(s,0)$. Its finitely many intermediate excursion images miss it after shrinking, since the connecting orbit never repeats. In the saddle box $|x_{i+1}|\ge(1+\delta)|x_i|$ for some $\delta>0$. The final unstable coordinate tends uniformly to $s\ne0$, so all preceding local $|x_i|$ are bounded away from $|s|$ by a fixed gap for large $j$. Make the outgoing neighborhood narrower than this gap. Visits to it now occur exactly once per block. Distinct block cycles give distinct $P_\mu$ cycles and their block multipliers equal the physical return multipliers over $d(j+L)$ steps.

Finally, at $a=0$ the limiting scaled map $(X^2+Y,0)$ has a fixed point at the origin with both multipliers zero. Its fixed point equation is regular. Continuation gives a single-block strict sink for all large $j$. More generally any fixed real cycle of the scalar quadratic family with multiplier of modulus below one persists in these scaled maps, with its own least block period. This follows by the same implicit function argument and separation of its finitely many points. The required starting $j$ may depend on the chosen cycle.
