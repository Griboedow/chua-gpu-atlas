# How much can an excursion change a knot diagram?

Consider a long Chua orbit following the same saddle cycle for most of its returns. A single projected crossing of the saddle then contributes a whole grid of crossings. Additional crossings occur when nearby strands turn around each other. To use the resulting writhe to bound knot genus we must control both the effect of excursions and the number of circles after oriented smoothing. The bounds below are uniform even when the smallest separation between strands tends to zero.

[Application to simultaneous attracting cycles](../chua-torus-coexistence/README.md)

## A diagram estimate

Fix a primitive regular periodic orbit $C$ in three-dimensional space. Orient it by the flow. Suppose a knot $K$ is split into $n$ successive arcs. Of these, $m$ are complete laps close to $C$, and $e=n-m$ are exceptional. Assume the following conditions.

1. In a thin tube about $C$, each complete lap runs once in the positive direction from a common phase cut to the same phase cut, with its position and tangent close to those of the core. It is an open strand, with no obligation to close after that lap. We allow a small shift of the cuts along the trajectory.
2. Every arc, local or exceptional, is a concatenation of at most $L$ analytic flight pieces. These pieces come from a fixed finite collection of real analytic formulas on compact boxes with analytic extensions to open neighborhoods. The initial data, parameters, and endpoints of the time intervals can vary between pieces. The curves $K$ and $C$ are embedded, regular and $C^1$, with $C$ also a finite concatenation of such pieces.

Choose a regular planar diagram of $C$ as below. Write $w_C$ for its writhe, the sum of the signed crossings. A sufficiently close regular diagram of $K$ means one taken in a sufficiently close viewing direction. Let $w$ be its writhe and $s_D$ its number of Seifert circles, obtained by smoothing all crossings according to orientation. Then

$$
\boxed{\quad
|w-m^2 w_C-w_{\rm same}|\le C_0 n e,\qquad
s_D\le C_0(n+ne).
\quad}
$$

Here $w_{\rm same}$ is the signed count of crossings between different local strands at the same phase, defined below. The constant $C_0$ and how close the local laps have to be are fixed independently of $K,n,m,e$. The total number of crossings in this diagram is at most $C_0 n^2$. No effective numerical value of $C_0$ is required.

For Chua's circuit the analytic formulas follow directly from the homogeneous affine solution $\exp(tA)X$. On a compact neighborhood of a saddle and a homoclinic orbit in a return section, suppose every one-step return has finitely many transverse switches, with first hits transverse as well. Finitely many such open return charts cover that compact set. They give a common time bound, a common bound on the number of pieces and compact bounds on states, also for nearby parameters. Shifting section cuts a little along the flow still allows these bounds after enlargement. The application uses one **physical** lap of the saddle. If it takes several section returns, group those returns first.

## Choosing a view and cutting the laps

Use a positively oriented orthonormal frame for the picture plane and height. Positive height points toward the viewer. Let $\pi$ project onto the plane, and use crossing sign $\operatorname{sign}\det(v_{\rm over},v_{\rm under})$ with projected oriented tangents. The core projection is an immersion with only transverse double points. After fixing this view one may vary it in a small neighborhood. The core crossing signs and their number persist.

For completeness, these regular views are dense for the curves in question. The directions of tangents form a finite union of piecewise smooth images of intervals and have area zero. Off the diagonal the unit secant map of an embedded $C^1$ curve is $C^1$ from a two-dimensional manifold to the sphere. Its critical values have area zero by Sard's theorem in equal dimensions. At a regular direction its preimages are isolated pairs with independent projected tangents. They stay away from the diagonal when the direction is not tangent, hence are finite. Triple points can also be excluded. Indeed, for three distinct points $X_i=X(t_i)$ on a common viewing line write

$$
X_3=(1-u)X_1+uX_2.
$$

The derivatives of this vector equation in $t_1,t_2,u$ have rank three because $u\ne0,1$ and the first two projected tangents are independent. The implicit function theorem locally leaves just $t_3$ free. Directions of such triples therefore lie in a countable union of $C^1$ images of intervals. This proves the assertion and permits choosing a regular view of each $K$ arbitrarily close to the fixed one for $C$.

Parametrize the core by $\theta\in\mathbb R/\mathbb Z$. Let $N(\theta)$ be a smooth planar vector field approximating the left unit normal to $\pi C$ closely enough to satisfy $\det((\pi C)',N)>0$. For nearby views one can project the same field again. With $\nu$ the positive unit height vector use the coordinates

$$
X=C(\theta)+aN(\theta)+b\nu.
$$

They are right handed on a sufficiently thin tube. The positive determinant and compactness give local inverse charts, and embeddedness of $C$ gives global injectivity for a small tube. Using a smooth transverse field avoids differentiating the tangent of $C$ at a diode switch. On each small phase interval the projected coordinates $(\theta,a)$ are a planar chart. Parametrize the local laps on $0\le\theta\le1$ by their transverse coordinates $(a_i,b_i)$. A phase cut away from core double points can slide slightly to avoid every crossing of the particular finite diagram. The cut near a transverse return of the saddle can replace the original local section by following the flow for a short time. This alters only the ends of the adjacent arcs. Boundaries between successive exceptional arcs can also avoid crossings.

## Writhe of nearby strands

In a local projected chart, a crossing must have the same phase on the two strands and $a_i=a_j$. Use the continuous argument of

$$
(a_i-a_j)+\mathrm i(b_i-b_j).
$$

It never encounters zero by embeddedness, with cuts understood as separate start and end sections of the opened tube. At a crossing the derivative of this argument is $-(a_i'-a_j')/(b_i-b_j)$. Its sign is precisely the diagram crossing sign. For example, when $b_i>b_j$, the ordered determinant has the sign of $a_j'-a_i'$ by the positive Jacobian of the planar chart. Thus $w_{\rm same}$ is the sum over unordered pairs of their signed passages through the vertical line in the difference plane. Consecutive laps can be concatenated for this count. The line has angular spacing $\pi$, so on any one continuous run of a pair the signed count differs from the net change of argument divided by $\pi$ by at most one.

All other crossings between local laps arise from the double points of the core. To see the separation, take disjoint small disks in the projection about the finitely many core crossings. Only the two corresponding phase arcs enter each disk. Off these pairs of phase intervals and a neighborhood of the diagonal the projected core points have a positive minimum separation by compactness. Near the phase diagonal the local chart argument applies, including across the phase cut. The two sides of the cut have disjoint phase interiors near the cut, so this introduces no extra crossing. In each disk the two core branches meet transversely with a positive height gap. For sufficiently close local laps, each of the $m$ strands following one branch crosses each of the $m$ strands following the other exactly once with the core sign. In plane coordinates along the two branch directions they are graphs with small slopes, crossing the same small rectangle from opposite sides. Existence follows from the endpoint order and uniqueness from the product of the slope bounds being less than one. The continuation of the overpass is fixed by the height gap. This counts $m^2$ crossings per core crossing, including crossings within individual laps.

## A uniform bound for the exceptional pieces

Even almost coincident flight pieces have a uniform bound on the number of transverse projected crossings. To prove this, take two of the analytic flight formulas $F_p(t)$, $G_q(u)$ and include the projection, parameters and time limits as variables. The set of pairs of allowed times satisfying

$$
\pi F_p(t)=\pi G_q(u),\qquad
\det(\pi F_p'(t),\pi G_q'(u))\ne0
$$

is definable in the real field with restricted analytic functions. Every point in each time fiber is isolated by the inverse function theorem. This includes self-comparison of one formula, where the diagonal cannot contribute. [O-minimality of the restricted analytic structure, Theorem 3.27](https://math.berkeley.edu/~scanlon/papers/ominaoscanlon.pdf) and [uniform finiteness of components, Theorem 3.12](https://arxiv.org/pdf/2611.32426) give a single bound on the number of pairs in each fiber. This argument only invokes compact-time flight formulas, even when total orbit periods diverge.

The bound times $L^2$, maximized over formula choices, bounds the crossings of any two arcs, as well as self-crossings of an arc. Endpoints counted twice are harmless. At most $ne$ unordered arc pairs with repetitions have at least one exceptional arc. This proves the error bound for $w$ and the overall $O(n^2)$ crossing bound.

## Why smoothing does not leave quadratically many circles

Separate the local projected strands into finitely many regions along the core diagram. Take a small crossing region for each double point and narrow strips along the remaining embedded edges, subdividing the strips as needed. Place a transverse cut at each interface, away from the crossing centers. Each local strand passes each corresponding interface once per traversal of that part of the core. This follows by transversality, $C^1$ closeness and the positive separation from the other core arcs outside the crossing regions. The cuts can be moved slightly so they avoid the finite set of diagram crossings. Include the phase cut among them. This costs $O(m)$ marked points.

In each region a linear coordinate in the picture plane strictly increases on every oriented local strand there. For edge strips this follows by subdivision. At a core crossing the two oriented tangent directions are nonparallel, so their two unit directions have a sum with positive dot product against both. The same choice works on a small neighborhood and for sufficiently close strands. At any crossing of two local strands in a region the oriented smoothing can be drawn with this coordinate still increasing. Indeed both strands are increasing graphs and the smoothing keeps their transverse order instead of swapping it. Choose the smoothing disks disjoint and away from interfaces and cuts.

Mark the endpoints of every exceptional arc and the entry and exit points on both strands of each smoothing disk involving an exceptional arc. These cost $O(e+ne)$ further marks. Every oriented circle containing such a smoothing or an exceptional piece meets a mark. Any remaining circle without marks would consist solely of local pieces in a single region, with a strictly increasing coordinate all the way around. That is impossible. The number of Seifert circles is therefore bounded by the number of marks. This gives the second estimate, with the same uniformity as the first.

The constants above use only fixed flight bounds, a regular view of the core, and strict inequalities on finitely many local projection charts. In particular they can be held fixed while shrinking a homoclinic neighborhood to force rarer excursions.

## Two different orbits

For two disjoint oriented cycles $K_1,K_2$, use subscripts on the counts above and choose one regular projection of the link. The secant argument also works on a disjoint union of circles. Let $w_{12}$ count only crossings between the two orbits and let $w_{12,{\rm same}}$ count the equal-phase ones between their local laps, both with signs. Then

$$
\left|2\operatorname{lk}(K_1,K_2)-2m_1m_2w_C-w_{12,{\rm same}}\right|
 \le C_0(n_1 e_2+n_2 e_1).
$$

Indeed $2\operatorname{lk}=w_{12}$. At a core double point one can take the overpassing strand from either orbit. This produces $2m_1m_2$ crossings per core crossing. The equal-phase calculation is unchanged, with all $m_1m_2$ mixed pairs. The remaining pairs involve at least one exceptional arc and satisfy the same uniform bound.

## A sharper upper bound when the core is unknotted

For the unknotted saddle one can choose an especially useful diagram. Assume $C$ is an unknot with two distinct negative transverse multipliers and all its switches are transverse. We work with a continuous piecewise affine flow as above. Write $\kappa$ for the number of signed half turns of a transported Floquet eigenline in the zero-linking framing over one lap. This integer is odd. There is a fixed orientation-preserving change of ambient coordinates, polynomial on the compact region used for the flights, with the following properties in sufficiently close viewing directions and for all nearby circuit parameters.

* The core projects without crossings. Each local strand is a graph in the polar angle about the diagram axis.
* Every crossing between local strands has the sign $\epsilon=\operatorname{sign}(\kappa)$.
* The exceptional bounds and the Seifert circle estimate above still hold.

Consequently, if $c(K)$ denotes the minimal crossing number, then in these coordinates

$$
c(K)\le |w_{\rm same}|+C_0 n e .
$$

This construction is for a bound on the knot type. It does not claim that a projection of the original voltages has few crossings.

### Flattening the core and specifying a target motion

Use a compactly supported ambient isotopy taking the $C^1$ unknot to a counterclockwise circle. Here the unknot is taken in the $C^1$ knot category, or equivalently one can smooth the regular diagram without changing its crossing data. This uses [Blatt's isotopy extension theorem and local stability, Theorem 1.2 and Corollary 1.5](https://www.instmath.rwth-aachen.de/Preprints/blatt20090825.pdf). Smooth the terminal ambient diffeomorphism in $C^1$, for example by convolution of its displacement from the identity. A sufficiently close approximation is still an ambient diffeomorphism isotopic to it. Composed with the original inverse, the change from the identity has derivative norm less than one, and straight interpolation preserves invertibility.

In the resulting smooth coordinates the core is $C^1$ close to a round circle. Use $s$ for increasing polar angle divided by $2\pi$ and $z$ for the pair (negative planar radius, height). These coordinates are right handed. The reference curve is $(s,z_0(s))$. The frame has zero linking since the projection is simple and a nearby radial push-off has disjoint projection. Time can be replaced by $s$ near the core. Write the transverse system as $z'=f(s,z)$, at the reference parameters. It is continuous, locally Lipschitz and smooth on each closed flight piece in the sense of smooth extensions from either side. Its transverse variational matrix $L$ satisfies

$$
L'=J L,\qquad J(s)=D_zf(s,z_0(s)),\qquad L(0)=I
$$

on the smooth intervals. The matrix $L$ is continuous across switches since the vector fields on their two sides agree there. In particular the derivative of the switching time is multiplied by the difference of those fields. Choose the initial cut away from a switch. Choose a positive-determinant matrix $A$ so that $A L(1) A^{-1}=-D$ with $D$ positive diagonal.

We need a matrix path $T$ from $I$ to $-D$ along which every nonzero vector turns strictly in direction $\epsilon$. Let $R_\phi$ denote rotation through $\phi$. First interpolate linearly from $I$ to $R_{\epsilon\pi/2}D$. The signed determinant of the image of $v$ and its derivative in the interpolation parameter is $v^{\mathsf T} D v$ after multiplication by $\epsilon$. In particular no nonzero vector collapses and the orientation of the matrix stays positive. Then use $R_{\epsilon\phi}D$ with $\phi$ increasing from $\pi/2$ to $|\kappa|\pi$. The eigenbasis direction $e_1$ has now turned by exactly $\kappa\pi$.

Finish the interpolation before the first switch. On each part choose piecewise smooth increasing speeds bounded away from zero. On tiny intervals around the finitely many switches the pure rotation speed may be made as large as desired. This costs a fixed small fraction of its total angle by shrinking the intervals. The ranges of $T,T^{-1}$ are independent of this choice.

### A closed frame with a strict angular margin

Put $B(s)=T(s) A L(s)^{-1}$, so $B(0)=B(1)=A$. This loop of invertible positive-determinant matrices has degree zero. Indeed $L(s)A^{-1}e_1$ and its image under $B(s)$ both turn by $\kappa\pi$. For a loop of matrices the difference of these angle changes is $2\pi$ times its degree. This follows by retracting the loop to rotations, since during the retraction the endpoints of the transported vector remain negative multiples of one another. Hence $B$ contracts to the identity through such loops.

Away from finitely many junctions,
$$
\epsilon\,\det\big(Bv,(B'+BJ)v\big)>0\quad (|v|=1).
$$
Indeed $B'+BJ=T' A L^{-1}$, so this is the strict rotation of $T$ applied to $A L^{-1}v$. The lower bound is uniform on the smooth pieces. We require this property also for differences of two nearby trajectories straddling a switch. Let $M$ bound all transverse Jacobians of the extended neighboring flight formulas in the tube and for nearby parameters. During the fast rotations, for *any* matrix $Q$ with $\|Q\|\le M$,

$$
\epsilon\,\det(Bv,(B'+BQ)v)
\ \ge\ \phi' |Bv|^2 - 2M |Bv|\,\|B\| \qquad (|v|=1).
$$

The uniform bounds on $B$ and $B^{-1}$ allow the right side to be strictly positive with a fixed margin on those small intervals. This deals with the jump in the transverse Jacobian, including times when nearby strands use opposite sides of the switch.

Smooth the periodic loop $B$ by a narrow convolution. The strict margin persists. In detail the expression is affine in $B'$ at fixed values of $B,v,Q$. Replace $B$ at nearby arguments by its central value with uniformly small error, since $B$ is uniformly continuous and $B'$ is essentially bounded after the speeds have been chosen. Then average the derivatives. Near the switches use the estimate for all $Q$ on slightly smaller intervals. Away from the switches use uniform continuity of $J$ on the remaining pieces, including across the cut. The smoothed $B$ stays invertible and of degree zero. By shrinking the tube and parameter range we obtain a strict uniform margin for the Jacobians $D_z f(s,z)$ of all branches at all points of the tube on their respective sides.

### Realizing the frame and counting crossings

Choose a smooth periodic $z_*(s)$ arbitrarily close in $C^1$ to $z_0(s)$. Change transverse coordinates near the core by

$$
\widetilde z=z_*(s)+B(s)(z-z_*(s)).
$$

This holds on a whole inner tube. For an ambient extension, use a smooth homotopy $B_\tau(s)$ from the identity to the smooth loop $B$. Such a homotopy follows from polar decomposition and a periodic lift of the angle of the rotation part. Integrate the transverse vector field with matrix $(\partial_\tau B_\tau)B_\tau^{-1}$ about $z_*(s)$ using a smooth cutoff supported inside the polar coordinate domain. Take the inner tube small enough that the homotopy there never reaches the cutoff region. One can choose its size uniformly for all sufficiently close $z_*$, since the homotopy is bounded. The resulting ambient diffeomorphism preserves $s$ in the tube. Its core image is still a radial graph.

At fixed $s$ the derivative of the new transverse velocity on a vector $Bv$ is $(B'+B D_zf)v$. Thus its signed determinant with $Bv$ has the required strict sign. This inequality persists on a smaller closed tube after any sufficiently small $C^2$ perturbation of the complete ambient diffeomorphism and a small change of view. To see the uniformity, consider the two smooth extensions of the original velocity at each switch separately. On each closed branch the transverse velocity is obtained by pushing forward the field and dividing by positive angular speed. Its transverse derivative depends continuously on the first two derivatives of the coordinate change, with speed bounded away from zero. A sequence violating the estimate would have a limit on one of the finitely many closed branches, contradicting its strict bound there.

Make the coordinate change polynomial on a compact box containing all the arcs in the original coordinates. This is possible by $C^2$ approximation of its smooth compactly supported displacement on a larger box. Convolve with a Gaussian, then use Taylor polynomials of the resulting entire function, uniformly through second derivatives on that box. Blend the polynomial displacement into the original smooth displacement with a fixed cutoff outside the required box. As in the flattening step, sufficiently close approximation preserves the ambient isotopy class. The polynomial on the flight box keeps all the restricted analytic formulas needed in the crossing bound.

For two nearby strands at equal angle, take their difference $v$ in the final polar coordinates. Their transverse velocity difference is the integral of the transverse derivative applied to $v$ along the segment joining them. One works in a small convex disk at each angle. The formula follows by piecewise differentiation and continuity, using either side along a segment contained in a switching surface. In the final coordinates the switch surfaces are locally analytic, and the same assertion follows from absolute continuity along the segment. Taking the signed determinant with $v$ gives a strictly positive result after multiplication by $\epsilon$. Hence every crossing between local strands has that sign. The estimates for exceptional arcs and smoothing use the same planar charts as before, now with phase given by polar angle and transverse coordinate by negative planar radius. This proves the claimed upper bound.
