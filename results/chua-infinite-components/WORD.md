# Read the linking word from the voltage alone

**Theorem.** For every primitive strict sink in the full [lossless atlas box](README.md), the [ordered linking word](../chua-separation/README.md) is exactly the cyclic sequence of outward crossings of $|x|=e$, where $e=1-h_0/h_1$. Write $R$ at $x=e$ with $\dot x>0$, and $L$ at $x=-e$ with $\dot x<0$. There are no inverse letters. In particular

$$
\operatorname{lk}(\Gamma,L_+)=\# R,\qquad
\operatorname{lk}(\Gamma,L_-)=\# L,\qquad
J=\#R+\#L.
$$

This identifies the topological invariant with an observable count on **all** strict sinks. Equality of words need not imply equality of components. The proof uses the sink-specific [period theorem](../chua-rotation/README.md) and [bounds relative to the separating plane](../chua-rotation/LINK.md).

## Strategy

Work on the right, with $\nu=(1,143/200,53/100)$. Deform the reference loop $L_+$ inside $\nu X>0$, staying disjoint from the chosen sink $\Gamma$, to the boundary of a disk in $x=e$. This disk catches precisely the outward crossings there with positive orientation. Apply central inversion and reverse the loop for the left disk.

The word is computed by closing each excursion of $\Gamma$ into one open half-space by a path in the separating plane. This closure misses the entire homotopy. Its linking number is thus the signed intersection count with the disk. In particular the order is preserved. The [plane bound](../chua-rotation/LINK.md) places every outward hit in the corresponding open half-space. One may perturb the separating plane slightly to make the decomposition transverse, retaining all disk intersections and the compact homotopies on their respective sides.

Use $H=e-1$, $u=\ell X$, $\rho=\ell E$ and $Z$ from [the loop construction](README.md#2-reference-loops). A nonconstant periodic orbit has $|u|<\rho$ strictly, since equality in the past integral would require the clipping function to be constant on the full cycle. Recall the outer eigenvalues $-R,A\pm i\Omega$, with $3.9<R<4$, $0<A<0.2$, $2.97<\Omega<3.13$. In formulas $R$ denotes the rate. Put

$$
B=R+A,\quad
g(t)=1-e^{-Bt}\left(\cos(\Omega t)+\frac{B}{\Omega}\sin(\Omega t)\right),\qquad
j(t)=e^{-At}\frac{\sin(\Omega t)}{\Omega}.
$$

## The disk in the equilibrium plane

Use coordinates $w=\dot x=\alpha y$, $\delta=\rho-u$ on $x=e$. Following the outer affine flow backward for time $s$ gives

$$
e-x(-s)=\delta e^{Rs}g(s)+w j(s).
$$

For $0<s\le0.47$ both $g$ and $j$ increase strictly. Indeed $g'=e^{-Bs}(B^2+\Omega^2)\sin(\Omega s)/\Omega$ and $j'=e^{-As}(\cos(\Omega s)-A\sin(\Omega s)/\Omega)>0$. Also $e^{Rs}g(s)$ increases strictly for **all** $s>0$. Up to $\pi/\Omega$ use $g'\ge0$. Thereafter $e^{-Bs}<0.021$ gives $Rg>|g'|$ directly.

Set $d_*=0.651$, $a=0.08$. The [interval calculation](../../research/chua_infinite_components/bridge.cpp) brackets the unique solution $b$ in $(0.44,0.47)$ to $d_*g(b)=H$. Construct a boundary arc starting from $E$. Use $t$ for the backward time to $x=1$ and $d=\delta e^{Rt}$ for the deficit on that section.

| Piece | Range | $d$ | $w$ |
|---|---|---|---|
| 1 | $t$ decreases from infinity to $b$ | $H/g(t)$ | $0$ |
| 2 | $t$ decreases from $b$ to $a$ | $d_*$ | $(H-d_*g(t))/j(t)$ |
| 3 | $t=a$ | decreases from $d_*$ to zero | $(H-dg(a))/j(a)$ |

Return to $E$ on $\delta=0$. Piece 1 moves along $w=0$ with increasing $\delta$. Piece 2 increases both $w$ and $\delta$. Piece 3 increases $w$ while decreasing $\delta$. These form a simple boundary. Each backward trajectory in the table has strictly decreasing voltage up to its hit of $x=1$ by the derivative inequalities. The limiting hit as $t\to\infty$ is $Z$, as also follows from the speed below.

**Which points does it catch?** Every outward hit of a sink on $x=e$ has $\delta>0,w>0$. Let $s$ be elapsed time from the actual outward switch, with deficit $d_0<0.65$ and speed $v_0<31/8$. Necessarily $s>a$. For $0\le \tau\le a$ write $C=e^{A\tau}\cos(\Omega\tau)$ and $S=e^{A\tau}\sin(\Omega\tau)/\Omega$. The outer velocity

$$
Rd_0 e^{-R\tau}-(A^2+\Omega^2)(d_0-H)S+(C+AS)(v_0-Rd_0)
$$

is below 5, using $0.96<C+AS<1.04$, $0\le S<0.09$ and $0.492<H<0.506$. Thus $x$ cannot gain $H$ by time $a$. Restarting the estimate at any interior touch of $x=1$ also works, since the speed there vanishes and the deficit has only decreased. Therefore $x(-a)>1$ in coordinates based at the hit, so $\delta e^{Ra}g(a)+w j(a)<H$. This is strictly below the line of piece 3 and implies $w<H/j(a)$.

For the range of $w$ on piece 2 let $t$ be its corresponding time. If $s\ge t$, then $\delta=d_0 e^{-Rs}<d_* e^{-Rt}$. If $s<t$, the equation $H=d_0 g(s)+w j(s)$ contradicts $H=d_*g(t)+w j(t)$ by strict monotonicity on $[0,b]$. Thus the hit lies strictly inside the disk in all cases. No other hits are inside, since $w>0$ there. There are no tangencies on $x=e$ by the period theorem. The boundary goes clockwise in $(w,\delta)$ and this coordinate system reverses $(y,z)$ orientation. The disk therefore has normal in the positive $x$ direction. Every point of the disk lies in $\nu X>0$ by the boundary check below and linearity.

## Sliding the boundary to the diode plane

Transport the three boundary pieces backward along the specified outer arcs to $x=1$. The section curve starts at $Z$, has terminal deficit zero, and consists of initial states with deficits $d$ and speeds

$$
v=Rd+d e^{-Bt}\left[-R\cos(\Omega t)
+\frac{AB+\Omega^2}{\Omega}\sin(\Omega t)\right]+w j'(t).
$$

For piece 1 this simplifies to $RH+d e^{-Bt}(B^2+\Omega^2)\sin(\Omega t)/\Omega$. Each arc is disjoint from the sink by uniqueness and disjointness of its endpoint on the disk boundary. The strip is continuous up to the limiting arc from $Z$ forward to $E$ along the stable eigenline. To see this, parametrize the arcs by $x\in[1,e]$. At every $x<e$ use continuous dependence and positive speed. As $t\to\infty$ and $x\to e$ the forward time from $x=1$ tends to infinity by convergence on bounded times to the stable trajectory. At elapsed time $\tau$ on piece 1 the real mode and both oscillatory coordinates are $O(e^{-R\tau})$, from the backward formula and $t\ge\tau$. This gives convergence to $E$ at the corner.

The verifier checks $\nu X>0$ along the strip using the identity of [the plane bound](../chua-rotation/LINK.md), the explicit speed and $x\ge1,\ \dot x\ge0$. After elapsed time $1/2$ use $d e^{-R\tau}\le d_* e^{-R/2}$. The strip's terminal arc at $d=0$ stays in $u=\rho$. Thus, up to closing paths in the convex set $\{u\ge\rho,\ \nu X>0\}$, the disk boundary is homotopic to the section curve from $Z$ followed by a return from $E$ to $Z$.

## Sliding the section curve to the reference loop

For each point $Y$ on the section curve, follow the **middle affine extension** $X(s)=\exp(-sA_{h_0})Y$ backward until $u=\rho$. The verifier gives, up to that first hit,

$$
x(s)<1\ (s>0),\qquad \nu X(s)>0,\qquad
x(s)\le-1\ \Longrightarrow\ \rho+u(s)>1/16 .
$$

Indeed it checks these inequalities through a slab with $u>\rho$, using $x'<0$ near the start in backward time. At $u=\rho$ the derivative $u'=R\rho(1-x)$ is strictly positive for $s>0$. The hitting time is continuous, including at the terminal point $d=0$ where it tends to zero. At that endpoint $x'(0)=-v<0$, so $u>\rho$ immediately in positive backward time.

Whenever $x<-1$ replace $x$ by $-1$ **keeping $u$ and $\nu X$ fixed**. These three linear coordinates are independent since $\ell_y=-R\ell_z$ and both last entries of $\nu$ are positive. This gives a continuous strip. At $x=-1$ an outward switch or touch is impossible by $\nu X>0$ and [the plane bound](../chua-rotation/LINK.md) after inversion. An inward switch is impossible by the [inward deficit bound](../chua-rotation/README.md), since $\rho+u>1/16$. In the open middle region, a collision with the sink would propagate by uniqueness to the section curve or the most recent $x=-1$ boundary. Both have been excluded. The whole modified strip therefore misses the sink.

Its only remaining edge outside $u\ge\rho$ is the modified backward path from $Z$. Here is why it gives the original reference loop. In [the backward integral formula](README.md#3-uniform-control-of-the-backward-branch) multiply the correction term by $\lambda\in[0,1]$. This interpolates continuously from the middle extension to the true flow. The same one-sided Volterra bounds apply uniformly. [The escape check](../../research/chua_infinite_components/escape.py) also verifies $\rho+u>1/10$ whenever $x\le-1$, using the accumulated integral loss through the current time cell. Hence no such point can belong to the sink by the plane bound. This also permits undoing the replacement of $x<-1$ by $-1$ along this edge with $u,\nu X$ fixed. In the middle use uniqueness as before. Each interpolated path ends at $s=8/5$ with $u>\rho$ and stays in $\nu X>0$. For the middle extension the part after the first $u=\rho$ stays above it since $x<1$. Closing paths in the convex upper region are interchangeable. This completes the homotopy to $L_+$ with its specified orientation.

## Reproduction

First replay [the loop verifier](README.md#reproduction), [rotation proof](../chua-rotation/README.md#reproduction) and [plane bound](../chua-rotation/LINK.md#reproduction). Then run

~~~sh
g++ -std=c++17 -O3 -ffp-contract=off -fopenmp research/chua_infinite_components/bridge.cpp -o /tmp/bridge
OMP_NUM_THREADS=7 /tmp/bridge > /tmp/bridge.csv
cmp /tmp/bridge.csv results/chua-infinite-components/bridge.csv
~~~

OpenMP is optional. [The replay](bridge.csv) took 19,959 final parameter boxes and 6,031,776 seed tests including subdivisions. The [interval program](../../research/chua_infinite_components/bridge.cpp) uses the [same arithmetic](../chua-rotation/README.md#coverage-and-arithmetic) as the rotation verifier. It evaluates exponentials by reducing the absolute argument to at most $1/8$ and summing through degree 14 with error below $10^{-20}$. For sine and cosine it uses the rotation verifier's series at the argument midpoint and first-order Taylor bounds with the quadratic remainder. For $t\ge2$ in piece 1 use $|g(t)-1|<0.002$ and $|v-RH|<0.004$ directly. Middle-flight enclosures use [the same three-mode basis](README.md#3-uniform-control-of-the-backward-branch), with real amplitude $k+b_{\rm sec}v-md$ from [the section formulas](../chua-rotation/README.md#coordinates-of-one-pair), where $b_{\rm sec}$ denotes the section coefficient. The verifier checks the strips for all parameter cells, including the end faces.
