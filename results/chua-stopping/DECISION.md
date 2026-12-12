# When can the component search stop?

Fix the outward count $j$ in the [global classification](../chua-global/CLASSIFICATION.md). Let $s$ be the minimum of the three Schur margins and $1/T$ there. A **stopping threshold** is a rational $d>0$ such that restricting the strict roots to $s\ge t$ preserves the components for **every** $0<t<d$. Preservation means that inclusion induces a bijection of component sets. A few equal counts on successive grids do not certify this.

| Route | Guarantee |
|---|---|
| [Small counts](README.md) | For $j=1,2$ the space is empty. Take $d=1$. The interval proof has been executed. |
| [Neutral boundary test](#a-finite-test-at-the-neutral-boundary) | A successful finite cover gives an unconditional threshold. A full-rank condition suffices for the cover search to terminate, including at quadratic grazings. |
| [Exact decision](#a-second-route-through-exact-equations) | A general search with sound finite answers. Termination for every $j$ follows under a stated consequence of complex Schanuel. |

The last two rows are mathematical algorithms. The repository has no full-box implementation of either search. No rank or transcendence hypothesis is needed for the small-count result.

For an unconditional [finite cover at a positive Schur margin](../chua-effective/README.md) or an explicit [upper bound even without a margin](../chua-growth/UPPER.md), see the separate counting arguments. The latter bound alone cannot decide when all components have been found.

## A finite test at the neutral boundary

Use all phases and temporarily retain repeated traversals. Count the $j$ passages on the **traversal**. In the compact box $\|X\|_\infty\le104$, $p\in B$, $1/8\le T\le64j$ take the set $K_j$ defined by

$$
F=0,\qquad \det(M-I)=0,\qquad s\ge0,\qquad
\text{exactly }j\text{ outward passages}.
$$

Here $F=\Phi_T(X,p)-X$ and $M=D_X\Phi_T$. The determinant condition excludes equilibria by the [spectral bounds](../../docs/chua-orbit-bounds.md#spectrum). The closed Schur inequalities put both transverse multipliers in the closed unit disk, also for the primitive orbit by taking roots of the multiplier moduli. The [crossing proof extends to this case](README.md#why-two-cases-suffice). At any limit of such traversals, continuity gives the same equations and inequalities. Every equilibrium-level encounter remains simple, so counting on the time circle gives the same $j$. Thus $K_j$ is compact. Its roots are strictly within the state and time cutoffs. The only possible boundary constraints apart from stability are the parameter faces.

### A checkable rank condition

At each neutral root ($s=0$), fix a transverse section away from contacts, leaving two state coordinates, the free circuit parameters and $T$ as variables $z$. A time shift may be used, and a rational section level exists by transversality. Keep ordinary region changes by solving for their transverse times. In a neighborhood of each exterior quadratic touch use the following local description.

Normalize the exterior to $x\ge1$ by odd symmetry. Use homogeneous coordinates for affine flows, with central generator $A_i$. Introduce a start time $m$, duration $u\ge0$ and gap $d\ge0$ with $ud=0$. Let $Y$ be the state arriving at $m$. Use the central flow over $u$, then resume the exterior flow. Impose

$$
Y_x-1=d,\qquad
\left[\frac{\exp(uA_i)-I}{u}Y\right]_x-(h_1-h_0)d=0.
$$

At zero use the power series value $A_i$. The second equation then gives zero **exterior** velocity, since central velocity exceeds exterior velocity by $(h_1-h_0)(x-1)$. For $u>0$ both endpoints are at one. At the reference touch both affine accelerations agree and are strictly positive. They remain positive in a small time window for nearby states. Strict convexity therefore gives exactly the gap or the two transverse switches prescribed by these equations. The same convexity forces every nearby true orbit to use one of these alternatives, with unique event data. Separate windows work for multiple touches. All other contacts are transverse. Outside the chosen windows, strict regional inequalities on compact subintervals persist.

The endpoint residual and the product of flight derivatives extend analytically in the enlarged variables before imposing the event equations. The product gives the true time derivative with respect to the initial state on admissible trajectories, by [continuity of the vector field at switches and the contact estimates](../chua-contact/README.md).

**Sufficient condition.** At every neutral root, with the $u,d$ pairs held fixed at zero, require full row rank with respect to $(z,\text{all }m)$ of the map consisting of

- the three components of $F$,
- the two displayed residuals per touch,
- all vanishing Schur margins,
- the inward distances to all active parameter faces.

For explicit transverse times, add each such time as a variable and its transverse equation as a row. The rank criterion is equivalent by elimination. Leave $\det(M-I)$ out of the map since it vanishes automatically on every nearby nonconstant periodic orbit. For a fixed rational scan retain only its free parameter and the applicable endpoint constraints.

**Why it suffices locally.** The implicit function theorem turns the active margins and face distances into independent coordinates, along with the remaining free variables and the pairs $(u,d)$. Restrict the first coordinates to $[0,c]$, the remaining free ones to intervals and each pair to $[0,c]^2\cap\{ud=0\}$. Inactive inequalities stay strictly positive. Every neutral root now has a neighborhood covered by such a chart. Phase shifts stay in the same score level. The strict part is dense and path connected, because each pair of axes joins at the origin and positive margin coordinates form a box. Moreover, for a sufficiently small rational $a>0$, all roots of score $\ge t$ in the chart can be joined above or at $t$ to a single strict anchor for every $0<t<a$. Choose all active margins at the anchor above $a$, and choose $a$ below the inactive lower bounds. The same property at a strict root follows from the ordinary transverse section chart with a positive score lower bound.

### From local checks to a stopping certificate

The following construction also works whenever suitable charts are supplied by another proof. Require the entire chart to consist of genuine weak roots with count $j$, the strict part to be dense and the indicated paths to a computable anchor. Use a finite family covering $K_j$ by neighborhoods relative to $K_j$.

1. For each chart find its strict anchor and a rational local threshold $a_i$. For **each pair** of anchors certify either a connection in a strict interval graph $G(a,b)$ of the [global construction](../chua-global/CLASSIFICATION.md#3-finite-interval-graphs-at-specified-precision), or separation in a closed outer grid of $K_j$ described below. Keep the positive $a$ of every successful connection.
2. Take $d$ smaller than all $a_i$ and all recorded graph lower bounds, or 1 for an empty cover.

Every strict root at score $\ge t$ connects to its chart anchor at that level for $0<t<d$. If two such roots are connected in the full strict set their anchors cannot be separated in $K_j$, and the certified strict paths between anchors work at this same level. Conversely all these connections are actual strict paths. Each strict component contains an anchor. This proves stabilization. Traversal multiplicity is constant on strict components, so one may now discard repeated ones. Inversion permutes the components and can be applied afterward.

Here is why the finite tests terminate under the stated rank condition.

- **Outer grids.** Subdivide the compact box into closed cubes. Exclude cubes missing the equations or weak inequalities using the [convergent flow enclosures](../chua-contact/README.md). Around any remaining weak root, isolate the simple equilibrium-level hits by sign brackets and strict velocity bounds, with the complement disjoint from the levels. Use a shifted start off the levels and a time interval of length $T$ from that start. This is valid for testing periodic candidates. Reject a certified wrong count. At increasing refinement and precision every limit of retained cubes belongs to $K_j$. Components of the graph of touching retained cubes can therefore certify separation. Locate anchors by refining their enclosures, keeping all cubes they might meet.
- **Cover verification.** Enumerate rational boxes for the implicit charts and rational approximate inverses. Test contraction into the interior in dependent variables uniformly over each closed free box, with margins and face distances as prescribed targets. The divided exponential has convergent interval Taylor bounds also at zero. Verify strict noncontact on the complement of the event windows, correct velocity at transverse windows, and strict convexity in both fields at touch windows. Verify simple equilibrium-level counts throughout the chart. These are strict interval tests after finite time subdivision. The tests apply on both axes at each touch, including their common origin. A small cube of possible weak roots is covered if shifting to the section is transverse and every possible event time, duration, gap, dependent coordinate and free coordinate lies in the prescribed ranges. To bound touch data, bracket the entire possible contact or stationary minimum in a smaller window by strict exterior gaps and opposite velocities at its ends, with positive acceleration in both fields throughout. Its length bounds $u$ and the voltage enclosure bounds $d$. Shrink this window inside the original one as needed. Nonnegativity of the active margins and distances is already known for candidate weak roots. Thus every actual root with a rank chart has an ambient neighborhood of certifiably covered candidates. Contraction boxes exist by invertibility, taking free radii sufficiently small relative to dependent radii. Compactness and the outer grid convergence give a successful finite level by dovetailing refinements and chart searches.
- **Pair tests.** At every point the local strict part is dense, nonempty and connected. There is a unique strict component whose closure contains the point, and this assignment is locally constant on $K_j$. Indeed, a different strict component accumulating there would enter the same connected neighborhood of strict points. The resulting classes are clopen and finite in number by compactness, so distinct classes have positive distance. Fine enough outer grids separate any two such classes, since all retained cubes eventually lie in arbitrarily small neighborhoods of $K_j$. Anchors in the same strict component are joined in some $G(a,b)$ by compactness of a strict connecting path. Run both searches concurrently.

At a symmetry-breaking collision or at a degeneracy of a repeated traversal full rank may fail. In that case this argument supplies no blanket stopping guarantee. Rank is sufficient, and its failure is not evidence that the components connect.

## A second route through exact equations

There is a separate exact search, independent of boundary rank. The following reduction specifies the extra arithmetic assumption needed for its termination argument. It does not attribute decidability to o-minimality alone.

### Precise input and output

For fixed $j$, the set of strict roots in the global proof can be written effectively over the ordered real field with rational constants and just $\exp,\sin,\cos$ restricted to $[-1,1]$. The [simple real and conjugate eigenvalues](../../docs/chua-orbit-bounds.md#spectrum) and projectors on each piece are algebraically specified. The duration bound gives a rational bound on all arguments. Divide by a sufficiently large integer, then apply powering and angle addition. At most $2j+1$ pieces are needed when the starting phase may split a flight. Intermediate-time inequalities enforce the regions, and quantifiers express least period and the passage count.

A decision procedure for this language gives the following outputs.

- Enumerate finite cylindrical cell descriptions with score first, checking compatibility, coverage, disjointness and the recursive continuous graph or band conditions by first-order sentences. Such descriptions exist by cell decomposition. One can quantify a common parameter tuple for the proposed descriptions and select a definable one. For example, in each coordinate choose an endpoint if included, otherwise a midpoint or an interior point of the first interval of the projection, using a unit offset for an infinite end and zero for the whole line. Repeat in the fiber. This gives parameter-free definitions.
- Check cell incidences by the quantified closure test. Search rational $d>0$ until every cell and every nonempty incidence has a witness of score $>d$. The [stabilization proof](../chua-global/CLASSIFICATION.md#2-a-discrete-invariant-that-makes-the-problem-finite) then applies. For computable inputs promised to be strict roots at that count, choose $0<a<b<d$ with $b$ below both scores. A single $G(a,b)$ decides their connection.
- For a rational or parameter-free definable affine scan repeat the decomposition on its intersection with a specified group. Project each connected scan component to the line and specify its endpoints by order formulas. This yields exact definitions and arbitrarily accurate rational bounds for widths, treating overlapping projections by finite interval unions as in the [width formulas](../chua-global-width/README.md). No oracle for arbitrary supplied real constants is asserted.

### Reducing exact decisions to a regular isolated root

Use [Daniel J. Miller, *Characterizing decidability in a quasianalytic setting*](https://arxiv.org/pdf/1008.2789), Definitions 3.11, 10.5, 11.1–11.2 and Theorems 14.22, 16.1. His decision construction is relative to approximation and precision tests for the specified family. The finite restricted analytic family above has effective approximation by Taylor bounds. The precision question asks whether a coordinate vanishes identically on a prescribed nonsingular implicit graph over an open rational box.

In this family the defining equations $P$ are polynomials over $\mathbb Q$ in the coordinates $x_i$ and their lifts $E_i=e^{x_i}, S_i=\sin x_i, C_i=\cos x_i$. Include any rational singleton coordinates as equations. The polynomial derivations

$$
D_i=\partial_{x_i}+E_i\partial_{E_i}+C_i\partial_{S_i}-S_i\partial_{C_i}
$$

differentiate on the lift. For dependent indices $l$ form the invertible Jacobian $A=(D_l P)_l$ with columns indexed by $l$. For each free index $k$ use the tangent derivation

$$
V_k=(\det A)D_k-\sum_l\big(\operatorname{adj}(A)D_kP\big)_lD_l.
$$

It acts on the graph as $\det A$ times differentiation in free coordinate $k$. Starting with the coordinate to be tested, successively adjoin the $V_k$ derivatives of current generators to their polynomial ideal. This stabilizes by Noetherianity and equality of consecutive ideals is decidable by Gröbner bases. At stabilization the ideal is closed under all $V_k$ by the product rule.

Choose a rational point of the free box and append its coordinate equations. This gives an isolated regular square root $x^*$, locatable inside the prescribed box by interval contraction. The coordinate vanishes identically exactly when the final finite generators vanish at the lift of $x^*$. Indeed all successive tangent derivatives then vanish there, so all ordinary derivatives on the graph vanish by invertibility and induction. Analyticity and connectedness give the identity. Conversely an identity forces all these derivatives to vanish. The argument includes a zero-dimensional free box.

### How to certify equality, and where the conjecture enters

This follows the elementary-constant strategy of [Daniel Richardson](https://cs.nyu.edu/~exact/pap/rootBounds/richardson/richardsonSimplified95.pdf). Here is a real semialgebraic certificate specialized to these three functions. Write $P$ now for the square system with isolated root $x^*\in\mathbb R^n$. For a polynomial $R$ in the lifted variables, search in parallel for a strict interval proof of $R\ne0$ and for the following proof of $R=0$.

1. Enumerate integers $0\le r\le n$, integer matrices $L$ of size $n\times r$ of full column rank, and choices of $r$ rows of $P$. Substitute $x=Lu$. By integer addition formulas and clearing positive exponential denominators, all equations become polynomials in $z=(u,E(u),S(u),C(u))\in\mathbb R^{4r}$. Denote the selected polynomials by $Q$.
2. Isolate a regular root of the $r$ selected equations on the analytic lift by rational interval contraction, enclosing $Lu$ inside the original isolator. Enclose the lift in an open rational box with positive exponential coordinates. For $r=0$ simply test $x=0$.
3. By real closed field decision, verify that **every** tuple in this box satisfying $Q=0$ and $S_i^2+C_i^2=1$ satisfies all remaining equations and $R=0$ after substitution.

Success proves equality by uniqueness inside the original isolator. All finite verifications are unconditional. Trials are dovetailed, so a failed isolator search cannot block another guess.

For termination in the equality case choose a rational basis of the span of the coordinates of $x^*$ and rescale it to obtain $x^*=Lu$ with $u_1,\ldots,u_r$ rationally independent. Some $r$ rows have nonsingular derivative on the lift because the square Jacobian at $x^*$ is invertible. The $r$ circle equations and these $r$ selected equations cut out a smooth semialgebraic manifold of dimension $2r$ near $z^*$. The circle differentials are independent, and the selected rows are independent even on the tangent space to the analytic lift.

The extra hypothesis sufficient here is

$$
\operatorname{trdeg}_{\mathbb Q}\mathbb Q(u,e^u,\sin u,\cos u)\ \ge\ 2r
$$

for these basis tuples arising at regular roots. **Complex Schanuel's conjecture** implies it by applying the conjecture to $u_1,\ldots,u_r,iu_1,\ldots,iu_r$, which are rationally independent. No quantitative separation bound is required.

In a small rational box on the smooth manifold, the subset satisfying the remaining equations and $R=0$ contains $z^*$. Its relative boundary has semialgebraic dimension strictly below $2r$ and is defined over $\mathbb Q$. Such a set cannot contain a point of transcendence degree $2r$ or higher. Indeed the projection onto any $2r$ coordinates has empty interior, so by real quantifier elimination it lies in a finite union of zero sets of nonzero rational polynomials. Thus $z^*$ is a relative interior point. A smaller rational box passes step 3. This proves conditional termination without requiring a test of rational independence during the search.

The conjecture is used only to show that a successful finite certificate must exist in the equality case. Unconditional termination of this general exact route, or verification of a sufficient neutral cover for every $j$, remains open here.
