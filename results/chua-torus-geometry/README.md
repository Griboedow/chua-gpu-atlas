# From the first return to a signed braid in Chua's circuit

Two ordered lists of section hits determine the spatial knot for every orbit confined to the disk below. The disk need not contain the entire return image. The result uses one spatial argument and one interval calculation, independent of the number of strands or of their minimum separation.

[Disk certificate](disk.json) · [Verification code](../../research/chua_torus_geometry/disk.py) · [Finite braid tests](../chua-torus-diagrams/README.md) · [Arbitrary periods](../chua-torus-order/README.md)

## Read the braid on a single plane

Fix $\gamma=0$, $\alpha=9$, $m_0=-8/7$, $m_1=-5/7$. At each transverse crossing of $x=0$ invert the three state coordinates if $y<0$, so that the representative always has $y>0$. Use

$$
\binom{a}{b}=R\binom{y}{z},
\qquad R=\begin{pmatrix}-.664&-.2\\1.68&-1\end{pmatrix},
\qquad \det R=1.
$$

Let $D$ and the parameter interval be

$$
-.072661\le a\le-.066924,\qquad
.840810\le b\le.840859,\qquad
14.307912\le\beta\le14.307922.
$$

Call the first crossing of $x=0$ after one right-lobe visit, followed by inversion, $H(a,b)=(a',b')$. Odd symmetry lets us use $H$ again after every visit. The [interval proof below](#how-the-disk-was-verified) gives the following properties on the entire product.

- All visits pass through the regions middle, right, middle, right, middle. In the open arc $x>0$. All five terminal sections are transverse first hits.
- Every such arc is unknotted as a proper arc of the right half-space.
- The return has negative determinant and the twist bound
  $-0.46<\partial a'/\partial b<-0.12$.

**Braid rule.** Take any finite collection of disjoint periodic orbits whose normalized hits all lie in $D$, each traversed once. Sort the upward and downward hits separately by increasing $a$. From the upward to the downward list draw the positive permutation braid realizing the actual successor correspondence. From the downward to the next upward list draw the negative permutation braid. Close the product. This gives the oriented spatial link in $(x,y,z)$ coordinates. Each permutation braid crosses each pair at most once, with the specified sign. Endpoints of the same rank can be identified with the same standard position by moving within the contractible set of configurations in that order.

For tied projections, replace $a$ by $a+\epsilon b$ with the same generic, sufficiently small $\epsilon$ at every hit. For any one finite collection only finitely many slopes give a tie. The twist remains strict by compactness, since the maps extend across the boundary by transversality. Under a shear the domain becomes a parallelogram, still convex. No lower bound uniform in the period on how small a shear suffices is required.

## Why the physical tube gives a braid

Write $(x,y)=(r\sin\theta,r\cos\theta)$ with $r>0$. The right half of the orbit goes from $\theta=0$ to $\theta=\pi$ in the cylinder with coordinates $(\theta,r,z)$. It need not advance monotonically in $\theta$. This coordinate frame is positively oriented, with Jacobian $r$. To give each cross section plane coordinates, first replace $r$ by a smooth increasing coordinate onto $\mathbb R$ which equals $r$ on the compact range of the endpoint disks. Then apply a linear map $L_\theta$ of positive determinant. Choose a smooth path from $R$ to $E R E$ on the first half, constant near its ends, where $E=\operatorname{diag}(1,-1)$. On the second half put $L_{\theta+\pi}=E L_\theta E$. This loop has zero winding since reflection negates winding. For example, after polar retraction to rotations the second angle increment is the negative of the first. Thus its frame contributes no full twist to ordinary braid closure about the $z$ axis. At the ends of the first cylinder the physical section coordinates are $(a,b)$ and $(a',-b')$. Central inversion advances the angle by $\pi$ and acts by $E$ on the plane coordinates.

For $q\in D$, follow the orbit for a fraction $t\in[0,1]$ of its first-hit time. This embeds $D\times[0,1]$ in the right cylinder. Two intersecting arcs would have the same previous upward hit by uniqueness and the first-hit property. A self-intersection would give a periodic trajectory entirely inside the positive half-space, contradicting its endpoints. Transversality and invertibility of the flow make the embedding regular. The flow and its first derivatives match through switches since the vector field is continuous. The two end parametrizations of the tube in these coordinates are the identity and
$$
F(q)=(a',-b').
$$

**Framing lemma.** For an embedded tube with an unknotted proper core as here, any finite collection of its strands has, relative to the endpoints, the same tangle as a model tube with the same parametrized ends and unknotted core, up to a common integer number of full twists. This integer can be chosen independently of the collection of strands.

To see this, fix an interior label $p$. In the abstract tube contract each strand label from $q$ to $p+\delta(q-p)$ on the first collar, leave it there in the middle, and undo the contraction on the last collar. The contraction factors stay positive. This is an isotopy fixing the ends. One can first make both tubes products on short end collars, using their transversality there. In detail the nearby sections are graphs over the angle, and their embeddings can be made constant near the ends by slowing the angle dependence to zero. The initial reparametrization by angle on these collars does not change the strands. The two collar contractions then agree exactly, including the final one in the coordinates $F(q)$.

Align the two middle cores rel collars. This is possible since each is a boundary-parallel arc with the same two endpoints in a ball. A boundary-parallel disk slides it to a push-off of an arc on the boundary sphere, where any two simple arcs joining those points are isotopic rel endpoints. The slide and isotopy extend to the ball fixing the boundary. In physical coordinates the slide can keep the interior in $x>0$ with fixed endpoints at $y\ne0$. Such a compact isotopy stays a positive distance from $x=y=0$, so all operations fit in a large compact polar cylinder. The caps of the middle cylinder are the inner ends of the collars. Equivalently straighten the cores first with identical short straight pieces at both ends.

In a transverse frame on the common core, the thin strands in the middle are given, up to isotopy, by the label derivative at $p$ applied to $\delta(q-p)$. Indeed one can graph them over core phase for small $\delta$ by transversality. After projection along the core tangent the derivative is invertible. The error is uniformly $o(\delta)$, while the linear images of any two of the finitely many labels stay at least a positive constant times $\delta$ apart. Straight interpolation therefore has no collision. The small nonlinear end corrections can be retained identically on both tubes by cutting the interpolation off inside the common product collars. The two derivative paths in $\mathrm{GL}^+(2,\mathbb R)$ agree at the ends. Their only relative homotopy ambiguity is an integer loop, by polar retraction to rotations. A generator rotates every strand through $2\pi$ together. The integer depends on the framings at the fixed core, independent of the chosen subset of labels. This proves the lemma.

Use the model tube described next for the right lobe and its image under inversion for the left lobe. If the right lobe has the extra full twists of the lemma, the left one has the opposite number, since $E$ reflects the frame. Both halves have the same number of strands. Full twists commute with braids, as can also be seen by rotating a whole path of configurations. The two corrections therefore cancel. This step uses the geometry of **both** halves.

## A quarter turn and two vertical motions

The signed map $H$ is one-to-one on $D$ by backward uniqueness. Its determinant is negative. The transition between the two $x=0$ sections reverses transverse orientation since $\dot x=9y$ changes sign, while the flow preserves ambient orientation and central inversion on the two section coordinates has determinant one. Hence $F$ preserves orientation.

The following path of plane embeddings starts at the identity and ends at $F$. Its graph in the cylinder gives a model tube with an unknotted core, since every core is a graph over the angle.

1. Interpolate vertically from $(a,b)$ to $(a,-a')$. This is injective because $-a'$ increases strictly in $b$ at fixed $a$.
2. Rotate counterclockwise through $\pi/2$, arriving at $(a',a)$.
3. Interpolate vertically from $(a',a)$ to $(a',-b')$.

The last interpolation requires global ordering, including on disconnected level sets of $a'$. For two inputs having equal $a'$ and increasing $a$, join them by a straight segment in the convex input disk. Its image under $F=(X,Y)$ is a simple analytic arc, with $X=a'$ and $Y=-b'$. Every vertical tangent points upward because at $dX=0$ one has

$$
\frac{dY}{da}=-\frac{\det DF}{X_b}>0.
$$

If the whole arc is vertical we are done. Otherwise there are finitely many intersections with the common vertical line, by analyticity on a neighborhood of the segment. Between two consecutive intersections the arc lies strictly to one side. Close this subarc by a vertical segment on the line. If the arc lies on the right, its upward tangent at its rightmost point makes the Jordan curve counterclockwise. If on the left, its upward tangent at its leftmost point makes it clockwise. In either case the closing segment goes down. Thus the endpoints occur in increasing height. Applying this to all consecutive intersections proves the required global order. The strict derivative inequality also gives local regularity throughout interpolation.

Only the middle motion has crossings in horizontal projection. Its horizontal coordinate is $a\cos t + a'\sin t$ for $0\le t\le\pi/2$. Exactly the pairs with reversed order cross, once each, with positive sign. In the positive frame (angle, horizontal, height), the overpassing strand at a crossing has the smaller horizontal velocity since the derivative of the rotated horizontal coordinate is minus the height. The determinant of the projected overpass and underpass tangents is therefore positive. Simultaneous crossing times can be split by an arbitrarily small perturbation preserving these simple pairwise crossings. Reflection gives the negative permutation braid in the other half. This proves the braid rule.

## How the disk was verified

The [verifier](../../research/chua_torus_geometry/disk.py) partitions the $a$ range into 512 closed cells, retaining the whole $b$ and $\beta$ ranges. Each of the five flights contributes three variables, its time and its terminal $y,z$. Its terminal $x$ is specified. The 15 residuals match each affine flow endpoint to the next section point. The interval Newton check at the center encloses an exact solution of these matching equations. A separate path test below establishes first hits.

Write $C,J$ for enclosures of the residual Jacobians with respect to the 15 variables and the three inputs $(a,b,\beta)$, respectively. Put $U$ equal to the inverse of the midpoint nominal state Jacobian. In a symmetric displacement box $p$ about the exact central solution and with input offsets $\Delta$, the code verifies

$$
M=I-UC,\quad Q=-UJ,\quad
\|M\|_\infty<0.95,\qquad Q\Delta+Mp\subset\operatorname{int}p.
$$

This is a uniform contraction by the mean value formula. The derivative vector $w$ with respect to $b$ solves $w=Q_{\cdot b}+Mw$ at the solution. A second strict box inclusion encloses this fixed point. Its last two entries give the signed derivative after applying $-R$. In every cell the first component is strictly between $-0.46$ and $-0.12$.

For a fixed nominal flight time $t$ use the block exponential for the first two derivatives with respect to $\beta$. In coordinates scaled by $\operatorname{diag}(3,1,4)$ the region matrices and their $\beta$ derivatives have infinity norms at most $8$ and $1/4$. For an offset $\delta\beta$, put $d=t|\delta\beta|/4$. The degree-two error in the exponential and degree-one error in its derivative are bounded in original coordinates by

$$
4e^{8t+d}d^3/6,\qquad t e^{8t+d}d^2/2,
$$

respectively. These follow by majorizing the power series termwise, with factor four for undoing the scaling. At time offset $h$ the short exponential is treated through degree four with norm remainder $e^{\|Ah\|}\|Ah\|^5/120$. Its $\beta$ derivative has norm at most $|h|\exp(\|A\| |h|)$ by the integral formula for the derivative and $\|A_\beta\|=1$.

For the path test combine adjacent cells by interval hulls. Check the sign of $\dot x$ within $1/16$ time unit of either endpoint by propagating from that endpoint. The middle region also requires strict separation from the opposite boundary of the positive middle half. In the remaining time range, cells of length $1/64$ verify $0<x<1$ or $x>1$ directly. Thus every flight is the intended first flight throughout, including at the boundary of $D$.

### Why there is no hidden knot in a lobe

Use the [S08 seed](S08.json) from the short symmetric orbit. The code repeats the normalized shooting proof and [interval isotopy](../../research/chua_layer_atlas/ISOTOPY.md). Its exact polygon hash must match the [S08 diagram](../chua-extended-knots/diagrams.json) that reduces to a single circle. There is one upward and one downward crossing per period. The last central segment of the signed record travels from $x=-1$ to $x=+1$, and the code encloses its upward crossing.

A spanning disk of this unknot can be made transverse to the compactified cutting plane. Their intersection consists of one arc joining the two crossings and possibly circles. Remove circles by surgery, taking a circle bounding a disk on the cutting sphere free of the joining arc and other intersections. Replace the subdisk it bounds on the spanning disk by a slight push-off of that disk on the sphere. The remaining intersection arc cuts the spanning disk into two disks, proving boundary-parallelism on both sides.

The code joins the upward hit and its parameter to an interior point of $D$ at the central parameter by a straight segment in $(a,b,\beta)$. It verifies 128 subintervals by the same shooting and path tests. Each resulting right-lobe arc is proper and embedded, with endpoints in the disjoint regions $y>0$ and $y<0$ of the boundary. This isotopy transports boundary-parallelism. Every other arc of the disk certificate is reached by a path in the connected product of $D$ and its parameter interval. No stability assertion for the interpolating arcs is needed.

## Replay

From the repository root with Python 3.12 and the [certificate dependencies](../../research/requirements/certificate.txt), run

~~~sh
python research/chua_torus_geometry/disk.py | diff -u results/chua-torus-geometry/disk.json -
python -m unittest discover -s research/chua_torus_geometry
~~~

The [S08 diagram replay](../chua-extended-knots/README.md#replay) checks the referenced knot simplification. The numerical procedure proposes central flight times in floating point. Acceptance uses interval arithmetic. The reduction from a disk to permutation braids is a mathematical argument, separate from the interval checks.
