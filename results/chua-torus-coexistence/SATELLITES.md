# A single saddle inside the simultaneous satellite knots

The [coexistence result](README.md) gives infinitely many attracting knots at one circuit setting. There is also a common geometric structure. In each sufficiently long [return construction](LOCALIZATION.md), as soon as a cycle makes two or more blocks in its least period, there is a **saddle cycle at the same parameters** whose knot is a common companion. The orbits making $d>1$ blocks are satellites with winding number $d$. In particular the infinite collection can be chosen to consist of satellites with the same companion, and with unbounded winding numbers.

On the classical parameter line the companion is the explicit torus knot
$$
C_j=T\bigl(\lfloor N_0/2\rfloor,-(2\lceil N_0/2\rceil-1)\bigr),\qquad N_0=j+L .
$$
It has $5N_0$ voltage peaks and genus $N_0^2/4+O(N_0)$ as $j\to\infty$. Its complexity can be made arbitrarily large before asking for the simultaneous sinks. The solid torus below is a geometric neighborhood. We do not assume its boundary is invariant under the flow.

## A one-block saddle at the very same parameter

Use the [scaled return](LOCALIZATION.md) with its cutoff and write it as
$$
T=(T_1,T_2)=(X^2+a+Y+E,\ b(X+F)).
$$
The joint $C^4$ errors and $|b|$ are small. Every periodic point lies in $[-4,4]^2$. The scalar equation $h(X)=T_2(X,h(X))$ has a unique solution for each $X$ by contraction, and its first two derivatives are $O(|b|)$ by implicit differentiation. Therefore
$$
W(X)=T_1(X,h(X))-X
$$
has $W''=2+o(1)$ and $W(\pm4)>0$, uniformly on the parameter interval.

Take a periodic orbit $(X_i,Y_i)$ of least period $d>1$, with indices read cyclically. Set
$$
V=\sum_i |X_{i+1}-X_i|,\qquad S=\sum_i|Y_i-h(X_i)|.
$$
We have $V>0$, since constant $X$ would force constant $Y$ by contraction. By the defining equation of $h$,
$$
S\le\|\partial_Y T_2\|_\infty S+\|h'\|_\infty V,
\qquad S=O(|b|)V.
$$
If $W(X_i)\ge0$ at every visit, summing the negative increments gives
$$
V=2\sum_i(X_i-X_{i+1})_+\le2\|\partial_Y T_1\|_\infty S.
$$
This is impossible for sufficiently small $|b|$. Thus $W$ has two distinct zeros in $(-4,4)$. At the larger zero $W'>0$ and
$$
\det(I-DT)=-(1-\partial_Y T_2)W'<0.
$$
One real multiplier exceeds 1, and the other has modulus less than 1 by the small determinant. This fixed point is a saddle in the region on which $T$ agrees with the physical return. In particular it gives a one-block saddle in the actual flow. There are only two fixed points of the block map at this parameter. Removing any one-block sinks therefore leaves infinitely many of the coexisting sinks.

## Identifying the companion

Choose the local box in the [rescaling](LOCALIZATION.md) strictly inside the certified square of radius $7\times10^{-8}$ in the saddle coordinates $(u,s)$. The fixed $L$ steps are the [certified 22-step excursion](../chua-torus-saddle/README.md#a-return-to-the-stable-graph) plus as many steps on the unstable and stable tails as needed to place its endpoints in this small box. These extra tail steps are strictly in the certified square by the local invariant graphs and contraction towards the saddle in their respective time directions.

At the contact the departure has $|a-a_0|<10^{-14}$, $|\beta-\beta_0|<5\times10^{-14}$ and $|v|\le .001|a|<6\times10^{-11}$. Thus $|u|=|a|<5.147\times10^{-8}$ at departure. The arrival after 22 steps has $|s|<1.1\times10^{-11}$. All these bounds are strict. On any fixed compact set of scaled inputs the $L$ physical steps converge uniformly to the corresponding homoclinic segment. The extra tails therefore remain in the square, the same strict excursion and endpoint bounds hold, and all $j$ local steps stay in the small box. This applies to every block used here, including the saddle's.

Read the saddle orbit starting at the certified departure. It makes precisely one such excursion followed by $k=N_0-22$ local steps. For all sufficiently large $j$ we have $k\ge1$. The [order theorem](../chua-torus-order/README.md#setting-and-result) now gives the formula above, without any condition on stability. For a multiple-block orbit the same estimates put every normalized section point in the [common return disk](../chua-torus-geometry/README.md), since the [disk inclusion checks](../chua-torus-order/README.md#separation-away-from-the-saddle) apply separately between consecutive departures.

## Constructing the solid torus

Write $D$ and $U$ for the closed disks in the scaled section centered at zero with radii 7 and 100. Here use the **original** return over $j+L$ steps, without any cutoff, denoted by $B$. The rescaling estimates on fixed compact sets give $B(D)\subset\operatorname{int}U$ for all large $j$. For instance on $D$ we have $|X'|\le 49+3+7+o(1)$ and $|Y'|=o(1)$. Both the starting and returning section points of every periodic orbit under consideration are in $\operatorname{int}D$.

The proof of least period in the [localization argument](LOCALIZATION.md#5-confinement-and-return-to-the-physical-flow) works uniformly for the compact set $D$ of initial data. No intermediate upward hit belongs to $U$, which shrinks to the outgoing point in the physical section. Thus the whole block from any point of $D$ makes its **first** return to $U$ at the indicated end. The section images and hitting times are smooth, the map $B$ embeds $D$, and all block times $\tau(z)$ have a positive minimum.

Take a short flow box $U\times[-h,h]$ at the section with $2h<\min_D\tau$. Follow each $z\in D$ from flow time $h$ up to time $\tau(z)-h$. These trimmed segments give an embedded cylinder diffeomorphic in the $C^1$ sense to $D\times[0,1]$. Indeed, a coincidence between two interior points would give an earlier visit to $U$ by following backward to whichever start is nearer. Equal elapsed times force equality of starts. The derivative has full rank by transversality and invertible flow transport, and compactness supplies the global embedding. The cylinder misses the open flow box, since any point in that box has a visit to $U$ within less than $h$ time in one direction. Its ends are $D$ at time $h$ and $B(D)$ at time $-h$ of the box.

Join the ends inside the box. From time $-h$ to zero expand $B(D)$ to $U$ through nested disks, then shrink $U$ to $D$ from zero to $h$. Such an expansion is just a foliation of the closed planar annulus between two strictly nested smooth disk boundaries by parallel circles. One can use constant collars at both ends and a short interval of constant full disk around zero. The union is an embedded disk bundle over a circle, orientable as a three-dimensional region of space, hence a solid torus. Equivalently, the return identification is a disk homeomorphism preserving orientation, isotopic to the identity by the boundary isotopy and Alexander trick. Corners can be smoothed away from the periodic orbits.

All chosen orbits follow this tube. In the box their section point belongs to $\operatorname{int}B(D)\cap\operatorname{int}D$ and stays inside every intervening disk. In the cylinder the increasing coordinate is normalized elapsed time along the block. Each block gives one positive passage through a meridional disk. The one-block saddle is a core, since a section of the disk bundle in its interior can be moved to the central circle by fiberwise contraction in a product trivialization. Every $d$-block orbit is a closed $d$-strand braid inside the same torus. No choice of framing changes the winding number.

## Why the satellites are genuine

The [quadratic knot estimates](README.md#from-turns-to-knot-invariants) depend on the block itinerary and primitivity, regardless of stability. For the saddle they give
$$
g(C_j)=\tfrac14(j+L)^2+O(j+L)
$$
since only $L$ laps are exceptional. In particular the companion $C_j$ is nontrivial for all large $j$. For $d>1$, the braid has nonzero winding and cannot be a core. More explicitly, the torus boundary admits no compression outside, since an essential simple closed curve on it bounding an exterior disk would have to be a longitude by linking number. It would cobound an annulus with the core, forcing an unknot. A compression inside disjoint from the braid is also impossible. It would represent a meridian disk with algebraic intersection $\pm d$ with the braid. Finally, a product region from the torus to a small tubular boundary of the braid would force the braid to generate the solid torus homology and have absolute winding one. Thus this is a satellite decomposition with an essential torus in the knot exterior.

One further prediction follows from the [satellite formula for the Alexander polynomial, equation (4)](https://arxiv.org/abs/1806.11151). For each such knot $K$,
$$
\Delta_{C_j}(t^d)\ \text{divides}\ \Delta_K(t)
\quad\text{in }\mathbb Z[t,t^{-1}].
$$
The missing factor depends on the braid pattern in a preferred zero-linking framing. The divisibility statement does not require identification of that pattern.
