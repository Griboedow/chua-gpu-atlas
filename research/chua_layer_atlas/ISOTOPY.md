# Certifying the knot of a periodic Chua orbit

Given a multiple-shooting seed, `isotopy.certify_polygon` constructs an integer
polygon and proves that its rescaling by $10^{-26}$ is ambient isotopic to
the continuous ODE orbit. The conclusion applies to the periodic cycle
in the validated shooting boxes. It requires no assumption about a symbolic
braid formula.

Run from this directory with assertions enabled and dependencies from
`../chua_word_prediction/requirements.txt` installed.

```sh
python check_isotopy.py /tmp/roots.json --id S08 --id E10 --id E06 --output /tmp/short.json
python check_isotopy.py /tmp/roots.json --normalized --jobs 4 --output /tmp/isotopy.json
```

The input is a JSON array with one record per orbit. Each record supplies
`id`, `beta`, `inv` ($+1$ for direct closure or $-1$ for inversion),
`regions` (alternating signed outer region and 0), `states` (one entry
triple per flight) and `t` (flight durations). Only the $y,z$ seed coordinates
are used. Section coordinates $x=\pm1$ follow from the region sequence.
The default model uses $\alpha=9$, $m_0=-8/7$, $m_1=-5/7$, $\gamma=0$.

Two validation modes are available.

- The default mode proves existence at the printed decimal $\beta$ and
  on the stated tiny interval around it.
- `--normalized` validates the exact multiplier constraint, solving for
  $\beta$ as an unknown. The reported $\beta$ ball encloses the solved
  value. `parameter_radius` concerns the three other parameters.
  The marker defaults to $-\mathrm{inv}/2$ unless `mark` is supplied.

Use `offsets` for decimal increments in $\alpha,m_0,m_1$ from the rational
base in either mode. A supplied `params` field with no `offsets` is rejected
to avoid confusing a floating point approximation with the intended exact
parameters.

The output `status` concerns the interval proof through the polygon.
The fields `knot`, `crossings` and `jones` come from separate diagram software.
`crossings` is the size of the simplified diagram, with no minimality claim.
The script exits nonzero for an unresolved proof or name. The SHA-256 digest
uses the unscaled integer vertex triples as a compact JSON array with no
whitespace, UTF-8 encoded and without a repeated terminal vertex.
Recomputing the inequalities is essential. The digest only identifies the
polygon used by the diagram routine.

## Proof of the polygon certificate

First `enclose.certify` or `validate.normalized` encloses a periodic orbit
with transverse first hits and returns interval witnesses for its exact
entry points and flight times. The lower-level API
`certify_polygon(row, witness=flights)` assumes that its caller has already
obtained this list from a successful validator. The command-line driver
always runs the validator itself.
All tests below use Arb interval arithmetic or exact integers.

Divide every flight into $N$ cells and give each cell a local coordinate
$s\in[0,1]$. A cell of physical duration $h_i>0$ has
$\gamma_i(s)=c_i+\exp(s h_i A_i)(\gamma_i(0)-c_i)$.
The step exponential encloses successive starts. An exponential enclosure
over the full cell bounds the physical velocity
$F_i=A_i(\gamma_i-c_i)\in V_i$. For an inversion closure append the negated
half orbit, using odd symmetry of the vector field. At switching seams use
the validated entry of the next flight. Closure guarantees equality of
the exact endpoints.

Choose polygon points $p_i$ on the decimal grid using the computed
midpoints. Define the straight interpolation, with cyclic indices,

$$
H_i(s,\lambda)=(1-\lambda)\gamma_i(s)+
\lambda((1-s)p_i+sp_{i+1}),\qquad 0\leq\lambda\leq1.
$$

Let $X_i$ enclose both $\gamma_i(0)$ and $p_i$. Coordinate-wise interval
hulls give bounds for every interpolation parameter,

$$
\partial_s H_i\in W_i=\operatorname{hull}(h_i V_i,p_{i+1}-p_i),
\qquad
H_i\in (X_i+[0,1]W_i)\cap(X_{i+1}-[0,1]W_i).
$$

The following tests cover every pair of cells.

1. For every adjacent pair, including the wraparound, some coordinate of
   $\operatorname{hull}(W_i,W_{i+1})$ excludes zero. Strict monotonicity on
   the two cells proves local injectivity including each individual cell.
2. Round the spatial boxes outwards to integers and sweep in $x$. Disjoint
   boxes exclude collisions. For each remaining nonadjacent pair test the
   following necessary conditions for a collision at any common $\lambda$.
3. If $H_i(s)=H_j(u)$, then $H_i(1)-H_j(0)$ is the sum of two displacements
   with nonnegative lengths $1-s$ and $u$. It belongs to
   $[0,2]\operatorname{hull}(W_i,W_j)$. The reverse order gives a second
   necessary condition. In a product $D=qV$, all coordinates must admit
   the same $q$. Intersect the trial scalar interval with $D_k/V_k$ wherever
   $0\notin V_k$, then check all coordinates for overlap.
4. For close parallel cells in the same affine region, use the synchronous
   difference $d(s)=\gamma_i(s)-\gamma_j(s)$. Writing $A$ for the common
   matrix and $M\supseteq\exp([0,1]h_i A)$, variation of constants yields

$$
d'=h_i A d+(h_i-h_j)F_j,\qquad
d\in M(X_i-X_j)+[0,1](h_i-h_j)M V_j.
$$

The second derivative satisfies
$d''=h_i^2 A^2d+(h_i-h_j)(h_i+h_j)A F_j$.
For each coordinate the error from the chord of $d$ is bounded by
$\sup|d''|/8$ on the unit interval. The polygon difference is itself
linear. Expanding the hull of $X_i-X_j$ and $X_{i+1}-X_{j+1}$ by this
coordinate-wise error therefore bounds $H_i(s)-H_j(s)$ uniformly in
$\lambda$. At a collision this difference must belong to both
$[-1,1]W_j$ and $[-1,1]W_i$, by integration from $s$ to $u$ on either
cell. Excluding either product proves separation.

Any undecided pair causes mesh refinement or an unresolved result.
The default search tries 64, 128, 256 and 512 cells per flight. The Python
API also accepts an explicit `samples=N`. No fixed budget guarantees success
for every word.

## Why mesh refinement works for general regular cycles

Consider one fixed periodic orbit of the continuous vector field with
finitely many transverse switches, primitive period and no equilibrium on
the orbit. Uniqueness of flow and primitivity imply that the curve is
embedded. Every point has a time neighborhood on which one signed velocity
coordinate has a strict positive lower bound. Compactness gives a finite
cover and a uniform positive time scale on which this property holds.

Suppose along a sequence of finer meshes the grid spacing and endpoint
enclosure errors are $o(1/N)$ and velocity enclosure errors tend uniformly
to zero. Small adjacent pairs then pass monotonicity. For two nearby
nonadjacent cells in time order, at least one full intervening cell has
duration at least $\min_i T_i/N$, where $T_i$ are the flight durations.
Their endpoint gap in the common increasing coordinate exceeds a positive
constant times $1/N$. The end of the earlier cell minus the start of the
later one is therefore strictly negative in that coordinate, excluding
the nonnegative product in test 3. Pairs far apart in time have a uniform
positive spatial separation by compactness, so test 2 suffices. Thus these
tests are sufficient in the refinement limit under the stated error
hypotheses. The synchronous test speeds up finite meshes on close returns.

The implementation has finite mesh, precision and grid budgets. The
argument neither guarantees a particular budget nor proves the existence
of an orbit for an arbitrary symbolic input.

## Ambient extension

Use the circle with one unit of parameter per cell. The local monotonicity
bounds give a uniform positive lower Lipschitz bound for points within one
unit of each other. For pairs farther apart compactness of the parameter
set and absence of collisions give a positive minimum separation, uniform
in $\lambda$. Thus the family consists of uniformly bi-Lipschitz embeddings.

On the space-time trace $(\lambda,H(s,\lambda))$ prescribe velocity
$P(s)-\gamma(s)$, where $P$ denotes the polygon. This is jointly Lipschitz
because the velocity is Lipschitz on the circle, the inverse embeddings have
a common Lipschitz bound and $H$ is uniformly Lipschitz in $\lambda$.
Extend each velocity coordinate to the ambient space-time by the McShane
extension and multiply by a compactly supported spatial cutoff equal to one
near the trace. Uniqueness of the resulting Lipschitz flow forward and
backward gives an ambient isotopy carrying $\gamma$ to $P$.

Finally `polygon.integer_diagram` takes the certified integer vertices and
uses integer projection and depth tests. `knots.analyze` tries to simplify
the resulting diagram and recognize its summands. A polynomial match alone
does not determine the name. The certificate is local in model parameters
and supplies no existence or uniqueness claim for other layers.
