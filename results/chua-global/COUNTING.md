# Width from the flow without tracking the endpoints

Pick a β scan in the [four-parameter box](README.md) and an outward crossing count $j$. How much of the scan has a choice of two or more cycles? We can integrate a single function of the flow, with no prescribed switching word, no choice of spectral marker and no prior list of windows.

The idea is to look for returns to the two planes through the outer equilibria. An orbit with $j$ outward passages appears $j$ times. Divide by $j$ to remove the arbitrary choice of a starting point. The formula below measures all cycles at this count, or a chosen component by adding a local filter. For practical continuation of one known branch the [one-dimensional formula](../chua-global-width/README.md) is much cheaper.

## A bounded integral for the number of cycles

At a fixed β put $e=1-h_0/h_1$. For each sign $r=\pm1$ set

$$
X=(re,y,z),\quad u=(y,z,T),\quad
F_r(u)=\Phi_T(X)-X,\quad M=D_X\Phi_T,\quad
A=2-\operatorname{tr}M+\det M .
$$

Use the box $U_j=[-104,104]^2\times[1/8,64j]$ and the kernel
$\kappa_\epsilon(v)=\epsilon^{-3}\prod_{i=1}^3\max(0,1-|v_i|/\epsilon)$,
with unit mass in three dimensions. With the cutoffs below, the number of primitive strict sinks up to phase with $J=j$ is

$$
\boxed{N_j(\beta)=\lim_{m\to\infty}\lim_{\epsilon\downarrow0}
\frac{1}{j}\sum_{r=\pm1}\int_{U_j}
\chi_m\,\alpha |y|\,A\,\kappa_\epsilon(F_r(u))\,du .}
$$

Central inversion partners count separately. The formula needs only the state flow, its first state derivative, and comparisons along finite trajectories. The cutoff order matters.

**Cutoffs.** In the $(x,y)$ plane close the trajectory segment by a straight line from the terminal point to the initial point. Let $d$ be the minimum distance of this closed curve to either $(e,0)$ or $(-e,0)$. Take $\rho$ to be the minimum of the following continuous quantities.

- $d$, $ry$, $104-|y|$, $104-|z|$, $T-1/8$ and $64j-T$.
- The [Schur and period score](CLASSIFICATION.md#1-the-objects) $s$ at $(X,p,T)$.
- $\|\Phi_{T/k}(X)-X\|_\infty$ for all integers $2\le k\le480j$.

When $\rho>0$, set $\chi_m=\max(0,\min(1,m\rho-1))$ if the sum of the clockwise winding numbers around the two points equals $j$. Set it to zero in all other cases. This is continuous, since the winding numbers are locally constant wherever $d>0$. At an exact periodic solution the [crossing theorem](../chua-rotation/README.md) identifies this sum with $J$. Every repetition fails at least one shorter-time test because a nonconstant least period exceeds $2/15$. The sign test $ry>0$ selects outward passages as $\dot x=\alpha y$ on these planes.

**Proof.** On the compact support of a fixed cutoff every root is a primitive sink with a transverse mark. At a root the field vector $f$ is the eigenvector of $M$ for the simple eigenvalue 1. In a basis with first vector $f$, the induced two-dimensional matrix on the quotient has trace $\operatorname{tr}M-1$ and determinant $\det M$. Therefore $\operatorname{adj}(M-I)f=Af$. In particular

$$
\left|\det D_uF_r\right|
=\left|\det\left[(M-I)e_2,\ (M-I)e_3,\ f\right]\right|
= \alpha |y| A>0 .
$$

Here $e_i$ are coordinate vectors. The derivative exists even at a [grazing](../chua-contact/README.md). The regular roots on the compact support are finite. Use disjoint inverse-function neighborhoods and change variables to $F_r$ on each. Off them the residual on the support has a positive minimum if that remainder is nonempty. The inner limit therefore adds precisely $\chi_m/j$ per marked root. Increasing $m$ retains each desired root with weight $1/j$ eventually. Each orbit has exactly $j$ marks, proving the formula. This proof includes the case of no roots.

## From count to width

For the scan interval $I$ the widths with multiplicity and with at least $k$ choices are respectively

$$
W_{\rm sum}=\int_I N_j(\beta)\,d\beta,\qquad
W_{\ge k}=\int_I \min(1,\max(0,N_j(\beta)-k+1))\,d\beta.
$$

In particular $W_{\ge1}$ counts overlapping windows only once. The count is bounded and piecewise constant for fixed $j$ by [finite classification](CLASSIFICATION.md#2-a-discrete-invariant-that-makes-the-problem-finite). One may take the two limits **outside** either integral. For fixed $m$ apply the same inverse function argument jointly in $(\beta,u)$ with output $(\beta,F_r)$. Finitely many such open sets cover the compact set of supported roots, and the Jacobians have positive lower bounds after shrinking the patches. This bounds the integrals in $u$ uniformly in β as $\epsilon$ tends to zero. Dominated convergence applies first, then monotone convergence in $m$.

For **one global layer** multiply $\chi_m$ by a second cutoff. Take the union $O$ of ambient open chart neighborhoods of its roots containing only roots of that layer, which exist by [local uniqueness](CLASSIFICATION.md#1-the-objects). Use the factor $\min(1,m\,\operatorname{dist}((X,p,T),O^c))$ in the relative domain. Equivalently use increasing finite unions of open chart interiors obtained from the groups of a seed in [successive graphs](CLASSIFICATION.md#4-recovering-exact-labels-from-successive-graphs). Every root is eventually interior to such a chart because the covered grid cell is strictly smaller than the chart. To measure only the window containing a seed, restrict all continuation to the scan first. The same proof now counts just the selected roots.

The unrestricted $J=j$ formula can be evaluated without any component decisions. Selecting one layer requires its chart information. These are exact limits with no general error rate for a finite kernel width.

## Check the normalization

The [verifier](../../research/chua_global/mass.py) reconstructs the 115 peak-search witnesses. It encloses outward hits by time brackets and interval Newton refinement, checking their number against the [independently verified list](../chua-separation/words.json). Starting at each hit it multiplies the affine variational matrices in time order. It also propagates their adjugates in reverse order using $\operatorname{adj}(\exp B)=\exp((\operatorname{tr}B)I-B)$. The identity

$$
\operatorname{adj}(M-I)=\operatorname{adj}M+M+(1-\operatorname{tr}M)I
$$

avoids loss of precision for long cycles. The direct determinant enclosure is intersected with this second evaluation, and $\det M$ with the exponential of the integrated divergence. The test compares $\alpha|y| A/(j|\det D_u F_r|)$ against $1/j$ at each mark. The [replay](mass.json) covers all **7,298 marks**. Each of the 115 total contributions encloses one. For the two longest crossing lists, K173 and K201, a second contraction at 270 decimal digits verifies tighter section boxes inside the original witness before multiplying the matrices. The check tests the local change of variables. It does not approximate the whole integral over $U_j$.

Use the [peak reconstruction dependencies](../chua-separation/README.md#replay) and run from the repository root with assertions enabled.

~~~sh
python research/chua_global/mass.py --id K3 K75
python research/chua_global/mass.py --jobs 4 > mass.json
~~~
