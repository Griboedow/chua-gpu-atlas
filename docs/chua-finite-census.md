# A finite census at fixed peak count

For a classification through contacts and changes of peak count, use the [outward crossing count](../results/chua-rotation/README.md) and [finite graph at that count](../results/chua-global/CLASSIFICATION.md). The [margin-based search](../results/chua-effective/README.md) includes grazing cycles. The [unrestricted counting bound](../results/chua-growth/UPPER.md) also covers arbitrarily weak attraction but gives no general stopping rule.

**Scope.** These are mathematical statements and algorithms in principle. A list of successfully checked examples does not constitute a run of the exhaustive algorithm. Use the lossless three-segment Chua equations with $h_j=\alpha(1+m_j)$ in the closed box

$$
9\le\alpha\le9.015,\quad 14\le\beta\le14.7,\quad
-1.30\le h_0\le-1.27,\quad 2.57\le h_1\le2.58.
$$

Fix a positive integer $K$. Count strict local maxima of $x$ on a **least full period**. Consider periodic orbits whose contacts with $x=\pm1$ are all transverse. A sink here means that both transverse full-period multipliers have modulus strictly less than one.

**Finiteness theorem.** For each fixed $K$ the full parameter box has only finitely many connected components of the space of these sink solutions, with phase fixed at an outward switch. There are finitely many knot types. On a line in the parameter box, the set admitting such a sink is a finite union of intervals and points. The number of coexisting such sinks at any one parameter is bounded uniformly over the box by a finite number depending on $K$. The same finiteness of types holds for links of distinct coexisting cycles with a fixed finite list of peak counts.

**Algorithmic consequence under a stated hypothesis.** On a fixed rational parameter segment let $D_K$ be the exceptional set defined below. If $D_K$ contains no interval, then for every rational $\delta>0$ a terminating interval algorithm gives the complete census on closed subintervals whose omitted total length is less than $\delta$. There is no assumption of a chosen multiplier value inside each window. Exact completeness at one fixed rational parameter follows when it lies outside $D_K$. No absence of intervals in $D_K$ is asserted for any particular Chua slice.

## 1. Bounds without reference orbits

The [orbit bounds](chua-orbit-bounds.md) give the following search domain for the full flight count $N$, period $P$ and state $X=(x,y,z)$.

$$
N\le4K,\qquad 2/15<P<23K,\qquad \sup_t\|X(t)\|_\infty<103.
$$

These bounds apply to every nonconstant transverse periodic orbit. They do not require stability. The [rational checks](../research/chua_layer_atlas/time_box.py) verify the constants in the spectral, upper-time and coordinate estimates.

On each flight write the field as $A_h X+b$, with

$$
A_h=\begin{pmatrix}-h&\alpha&0\\1&-1&1\\0&-\beta&0\end{pmatrix}.
$$

Here $b=0$ in the middle and $b=\pm(h_1-h_0)e_1$ outside.

## 2. Why the number of windows and types is finite

Enumerate even $N$ from 2 through $4K$ and $N/2$ signs for the exterior visits. A full flight record has switch points $X_i=(\sigma_i,y_i,z_i)$ and durations $t_i$. The equations are

$$
F_i=\Phi_i(t_i,X_i)-X_{i+1}=0,\qquad
\Phi_i(t,X)=e^{A_i t}X+\int_0^t e^{A_i u}b_i\,du
$$

with cyclic indices. Require positive times, strict region membership throughout each open flight and the prescribed transverse endpoint velocities. Distinct outward section points exclude repetition. The variational correction is the identity at a transverse switch because the field is continuous. The monodromy $M=e^{A_{N-1}t_{N-1}}\cdots e^{A_0t_0}$ has a flow multiplier one. With $T=\mathrm{tr}(M)-1$, $d=\det M$, the sink conditions are $1-T+d>0$, $1+T+d>0$, $1-d>0$.

All functions of times, states and parameters here are analytic on a neighborhood of a compact box. This includes the affine propagator, by using a single augmented matrix exponential. Thus the equations, inequalities, universal quantification over normalized flight times, and the requirement of exactly $K$ strict maxima are definable in the real field with restricted analytic functions. For example, count maxima by quantifying $K$ distinct times on the period circle and requiring that every strict local maximum be one of them. There are only finitely many flight words.

By [Wilkie, *O-minimal structures*, §§3.1 and 4.1](https://smf.emath.fr/system/files/2017-08/smf_ast_326_131-142.pdf), this structure is o-minimal and definable fibers have uniformly bounded numbers of connected components. Projection gives the assertion about parameter lines. Each sink record is isolated at fixed parameters. Indeed, the time derivatives of the terminal section equations are nonzero. After eliminating time increments the linearized cyclic system has a kernel exactly when the section return has an eigenvalue $+1$. A sink excludes this, so the state-and-time Jacobian is invertible. This proves uniform finiteness of the sink count, even before removing the finite choice of start. The same argument applies to the definable space of tuples of disjoint cycles at common parameters.

Rescaling time to one full turn gives a continuous family in the $C^1$ topology of embedded circles. This uses continuity of the field at switches and uniqueness of trajectories. The ambient knot or link type is locally constant, as shown below. It is consequently constant on every connected component of the solution space. Components in the parameter projection alone need not have this property. O-minimal finiteness supplies no numerical stopping test.

## 3. An exact census away from exceptional parameters

For each word form a **compact outer set** of records. Use the equations above, $0\le t_i$, $2/15\le\sum t_i\le23K$, $|y_i|,|z_i|\le103$, closed region membership on the flights, weak endpoint velocity signs (even for zero times) and weak Schur inequalities. The lower period bound removes spurious records with every time zero. Omit the peak count and primitivity tests for this outer set. It may include other peak counts and repetitions. Define $D_K$ by projecting onto the parameters those outer records having at least one of the following defects.

- A zero duration, a zero endpoint speed, or an additional threshold contact inside a flight.
- A zero of both $\dot x$ and $\ddot x$ inside a flight.
- Equality in a Schur inequality.

This conservative set is compact and definable. For compactness, an interior defect moving to an endpoint either collapses a flight or gives zero endpoint speed. For a threshold contact this follows from closed region membership and the vanishing derivative at the interior contact. A nonzero-duration limit with an endpoint defect is already listed. On a line $D_K$ is a finite union of points and closed intervals.

Outside $D_K$ every outer root is regular. Here is a certificate search using arbitrary precision and rational boxes.

1. Enumerate parameter boxes $B$ and rational state-and-time boxes $U$ (allowed to extend beyond the search bounds). Seek a uniform interval Newton or Krawczyk inclusion for $F$ on $B\times U$. For example, with center $c$ and rational matrix $Y$, require $\|I-YF_u(B,U)\|_\infty<1$ and
   $c-YF(B,c)+(I-YF_u(B,U))(U-c)\subset\operatorname{int}U$. This gives one analytic root graph over $B$ and uniqueness in $U$.
2. Certify the open flight conditions by time subdivision, using strict endpoint velocities near switches. Isolate all simple zeros of $\dot x$ by monotonicity and sign changes in disjoint subintervals with rational endpoints. Exclude other zeros by interval signs. Count the maxima and test the strict Schur conditions. For a root on a subdivision boundary choose overlapping test intervals.
3. To exclude a candidate box from the outer set, certify any strict violation, including a nonzero component of $F$, a failed weak inequality, or a point strictly outside the closed flight region at a rational normalized time. Each nonmember admits such a local test.
4. Require the union of certified graph neighborhoods and exclusion neighborhoods to cover the whole search box for every word. Rational rectangular coverage is decidable by common refinement. Use strict interiors relative to the parameter domain. For each parameter patch choose disjoint isolators for the distinct roots of each word. Repetitions are detectable by placing a repeated shorter solution strictly inside a longer isolator and invoking uniqueness. The shorter solution is itself a sink, since the longer return is a power. Distinct primitive starts are separated by a positive distance. Cyclic rotations are matched by the same uniqueness test, with smaller inner enclosures if needed. Deduplicate after these tests.

Search all finite candidate certificates fairly, increasing interval precision. At every parameter outside $D_K$, the outer fiber is compact and discrete, hence finite. The invertible Jacobian gives arbitrarily small successful isolators using approximate point inverses and sufficiently small parameter boxes. All the strict checks persist on a neighborhood. The compact remainder is covered by finitely many exclusions. Thus a successful finite certificate exists in a neighborhood of each such parameter. This proves termination at a fixed rational parameter outside $D_K$, including a negative result if no required sink exists. A compact parameter box disjoint from $D_K$ can be covered in the same manner.

For a rational segment, enumerate finite unions of certified subintervals and stop once the uncovered length is below $\delta$. When $D_K$ contains no interval it is finite. Remove open intervals around these points of total length below $\delta$ and apply compactness to the remainder. This argument proves termination without knowing the points beforehand. It brackets the total parameter length admitting at least one required cycle to error below $\delta$. Small windows can fit inside the omitted set. A connection across a gap, individual endpoint values and bifurcation types require further work. In a parameter rectangle the same volume argument works if the exceptional set has measure zero.

## 4. A terminating alternative with an explicit margin

There is a second guarantee even if $D_K$ contains intervals. Fix rational $\eta>0$. Enumerate the allocation of $2K$ simple extrema among the flights. Introduce their ordered normalized times as additional unknowns and add $\dot x=0$ for each. The Jacobian remains invertible at a regular sink, by the nonzero diagonal derivatives in these extra equations.

Use the following continuous positive tests. Require all durations, gaps between listed normalized times including the endpoints, squared distances between distinct outward hits, and Schur expressions to be positive. For each region boundary take its inward affine distance along the flight and divide out $s$ or $1-s$ for each required endpoint zero, where $s\in[0,1]$ is normalized time. Require the resulting function to be positive on the whole closed interval. Likewise divide $\dot x$ by the product of $(s-s_j)$ over its listed zeros and choose the sign so the desired quotient is positive. Prescribe the transverse signs at both endpoints, with signed speeds included among the tests. Off the equality set use analytic divided differences with the listed nodes and $s$, changing signs as needed. On the equality set these agree with the quotients, including their removable endpoint values. Interval bounds can be obtained from the entire Taylor series or the integral formula for divided differences.

Let $S_\eta$ be the compact set where the equations hold and all these positive tests are at least $\eta$. The same finite-cover search now excludes strict failures of the $\eta$ tests and certifies roots with **all tests strictly above $\eta/2$**. Every point of $S_\eta$ admits a graph neighborhood and every other point admits a strict exclusion from $S_\eta$. Compactness therefore gives a terminating algorithm over the whole rectangle. The returned graphs cover $S_\eta$ and contain only genuine sinks in $S_{\eta/2}$. They may overlap. No parameter gap or unknown genericity assumption is needed for this buffered target. As $\eta$ decreases to zero the union of these outputs exhausts all transverse primitive sinks for which every zero of $\dot x$ is simple. A stationary inflection would violate this condition even if all the strict extrema were simple. This does not give a stage at which one knows all such sinks have appeared.

## 5. Turning a verified orbit into a knot or link diagram

A short argument avoids a smooth tubular-neighborhood assumption. A regular $C^1$ embedded circle $g$ on the unit time circle has $\|g(s)-g(t)\|_\infty\ge c\,d(s,t)$ for some $c>0$, where $d$ is circular distance. For near pairs use a coordinate derivative bounded away from zero in a finite cover. For separated pairs use compactness and injectivity. Both bounds can be certified by interval subdivision. For a link also bound the positive distance between different components.

Approximate $g$ by a rational polygon $P$ on a fine uniform time partition, using vertex errors smaller than the square of the mesh. Its edge velocities converge uniformly on the open edges to $g'$ by uniform continuity. Once the error is less than $c$, the displacement $g(t)\mapsto P(t)-g(t)$ is Lipschitz with constant $L<1$ in the ambient infinity norm. On different components this also follows by taking the displacement sufficiently small relative to their separation. Extend each coordinate of the displacement to all space by $H_j(x)=\inf_y(h_j(y)+L\|x-y\|_\infty)$ over the original curves. This preserves $L$. The maps $x\mapsto x+uH(x)$, $0\le u\le1$, are homeomorphisms by the contraction principle applied to their inverses. They give an ambient isotopy to the polygon. The same estimate proves local constancy for nearby $C^1$ curves. Small rational perturbations allow a generic diagram with exact rational crossing tests.

This is a sufficient certificate to implement. Agreement of sampled diagrams alone does not check the derivative and separation inequalities.
