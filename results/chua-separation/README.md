# Separating Chua families by an ordered sequence of linking numbers

**All 115 published peak witnesses belong to different global components of strictly attracting cycles**, even if centrally inverted partners are identified. The proof allows the number of peaks and diode crossings to change along a continuation. Across all 538 design records the checks distinguish at least **193 components up to inversion**, or **283** when a cycle and its partner are tracked separately. These counts refer to components represented by these witnesses and their partners. The [infinite family](../chua-infinite-components/README.md) provides a separate result on the whole space.

The counts on this page refer to the original invariant set. The [complete sample classification](../chua-global/README.md) uses [additional Jones certificates](../chua-extended-knots/README.md), [opposite partners](../chua-partner/README.md), [symmetric sheets](../chua-symmetric/README.md) and [positive paths](../chua-join/README.md).

[Computed words](words.json) · [Design records](../chua-design/index.json) · [Verification code](../../research/chua_separation/words.py) · [Replay](#replay)

## What is being compared?

Consider the [lossless Chua system](../chua-contact/README.md) on the full atlas box

$$
9\le\alpha\le9.015,\quad 14\le\beta\le14.7,\quad
-1.30\le h_0\le-1.27,\quad 2.57\le h_1\le2.58,
\qquad h_i=\alpha(1+m_i).
$$

A point of the space is a parameter tuple together with a primitive nonconstant periodic orbit, oriented in forward time and taken up to phase. Both transverse multipliers must have modulus less than one. Different components can have overlapping projections onto parameter space. The second version also identifies a cycle with its image under $X\mapsto-X$.

Two closed curves built from the outer equilibria stay clear of every periodic orbit in this box. A cycle winds around each of them an integer number of times. Recording the order of these turns gives a cyclic word in two generators. For example, $L^2R^2$ and $LRLR$ count two turns on each side but differ in their order. The letters encode **linking** and are distinct from symbols for voltage peaks, flights or the critical itinerary of a return map.

| Witness | Peaks | Left, right | Cyclic word | Symmetric |
|---|---:|---|---|---|
| K25 | 25 | 14, 14 | $L^6R^4L^4R^6L^4R^4$ | Yes |
| K29 | 29 | 14, 14 | $L^{14}R^{14}$ | Yes |
| P75 | 75 | 30, 30 | $(L^2R^2)^{15}$ | Yes |
| K75 | 75 | 43, 35 | See [words.json](words.json) | No |
| A01, A04 | 25 | 10, 10 | $(L^2R^2)^5$ | No |
| E09, E12 | 11, 9 | 5, 5 | $L^5R^5$ | Yes |

K25 and K29 are separated by order alone. P75 and K75 already differ in their link counts. For A01 and A04 the words and symmetry agree, yet the Jones polynomials are $1$ and $x^4+x^8-x^{10}+x^{12}-x^{14}$. This proves that equality of the word and symmetry is insufficient for connection. For E09 and E12 even the two polynomials agree. This test leaves their connection undecided.

## How to read the same word from a voltage trace

On the classical transect mark every **upward** crossing of $x=3/2$ by $R$ and every **downward** crossing of $x=-3/2$ by $L$. Work through one full least period. Rotate the letters to the least lexicographic starting point. The [equilibrium-level crossing theorem](../chua-rotation/README.md) shows that the resulting cyclic word is itself a global invariant, using the parameter-dependent levels $\pm(1-h_0/h_1)$ throughout the box. Its length $J$ bounds the full period by $T<64J$ on the entire component.

The two calculations agree on **all 538 records**. The field `outward` from the voltage trace equals `word` from the linking calculation, with $3\le J\le210$. Thus either word yields the same separation counts here. A separate [homotopy proof](../chua-infinite-components/WORD.md) establishes the equality for every strict sink in the full parameter box. A noisy trace or a fragment of a period can miss crossings.

## Why the word survives continuation

### Two disjoint obstacles

Use the [separatrix and slab estimates](../chua-infinite-components/README.md#2-reference-loops). Write $-R$ for the negative real eigenvalue of the right outer linearization and put

$$
E=(1-h_0/h_1)(1,0,-1),\qquad
v=\left(1,\frac{h_1-R}{\alpha},\frac{\beta(h_1-R)}{\alpha R}\right).
$$

The right curve $B_+$ starts at $E+(h_0/h_1)v$ on $x=1$. Follow the flow **backward** for $8/5$ units. Join the endpoint to $E+v$ by a line segment and then return along the stable eigenline. Orient the left curve by $B_-(t)=-B_+(1-t)$ using unit-interval parametrizations. The stable pieces converge to an equilibrium in forward time. The closing segment stays outside the slab containing every periodic orbit. Both obstacles depend continuously on parameters.

With $N=(1,143/200,53/100)$, the right curve has $N\cdot X>0.025$ everywhere and the left has $N\cdot X<-0.025$. Thus the central plane $N\cdot X=0$ separates them. The argument needs only disjointness between a periodic orbit and the obstacles. The obstacles themselves need no knot classification.

### From turns to a conjugacy class

Cut the oriented orbit at visits to the plane. Close each positive-side excursion by a path in that plane and append $R^j$ with $j$ its linking number with $B_+$. On the negative side use $L^j$ with $B_-$. For an orbit entirely on one side use its linking number directly. In the stored words lowercase letters denote inverse generators. Cancel adjacent inverse pairs including across the cyclic seam. Among rotations of the reduced word take the lexicographically least one. This represents a conjugacy class in the free group on $L,R$. The empty word is allowed.

To justify this rule even for arbitrary tangencies to the plane, cover the complement of the obstacles by

$$
U_+=\{N\cdot X>-0.01\}\setminus B_+,\qquad
U_-=\{N\cdot X<0.01\}\setminus B_-.
$$

Their intersection is a convex strip. Subdivide the loop into finitely many closed arcs each in one set, combine consecutive arcs of the same sign and close at changes of sign through the strip. Any two closures in the strip give the same linking number. Inserting a cut inside the strip preserves the word by additivity of linking for each generator. To compare two subdivisions, refine at the union of their changes of sign. Every subarc assigned different signs by the two rules lies entirely in the strip and contributes zero in either case. If the entire loop lies in one set, the same argument applies, with no cut needed. The only remaining choice is the cyclic start.

Compactness leaves each of these finite assignments valid for nearby loops and nearby parameters. The linking numbers are locally constant there by homotopy invariance of degree. This proves local constancy of the conjugacy class and hence constancy on every connected component. Neither transversality to the plane nor a bound on the number of visits is needed. The same proof applies to a deformation of the orbit and obstacles together as long as disjointness and a separating strip persist.

Central inversion reverses ambient orientation and takes each obstacle to the opposite one traversed in reverse. The two signs cancel. The induced operation on a word swaps $L,R$ and $l,r$ and takes the least rotation again. **Time is never reversed.** The exponent sums are the two ordinary linking numbers since the opposite-side excursions close in a half-space disjoint from the obstacle in question.

### Symmetry and knot type

The [contact argument](../chua-contact/README.md) gives local continuation and uniqueness up to phase of a strict sink, including at a diode contact. If a cycle equals its inverse, the two local continuations coincide by uniqueness. A distinct inverse cycle is disjoint and remains distinct nearby. So the symmetry flag is locally constant. The same regularity gives locally constant knot type by stability of compact regular embedded curves under sufficiently small $C^1$ perturbations. Hence the Jones polynomial can separate additional classes. Inversion acts by mirroring the knot.

## The infinite family

For every periodic concatenation in the [neighborhood of the homoclinic connection](../chua-infinite-components/README.md#4-counting-turns-near-the-homoclinic-connection) the word is

$$
(L^2R^2)^N,
$$

where $N$ here denotes the number of upward returns per least period. This includes both parities of the [single-excursion family](../chua-infinite-components/SCALING.md) for all sufficiently large periods.

To see this, use the same deformation of each pair of half returns to the saddle polygon as in the linking proof. The mixed cell enclosures exclude intersection with the right obstacle throughout the deformation. The saddle polygon and its bounding cells are centrally symmetric, so the same exclusions hold simultaneously for the inverted obstacle. The [extra check](../../research/chua_separation/connection.py) verifies the separating half-space on all 306 right obstacle vertices. Convexity preserves it on edges and during interpolation. Exact projection gives the word `LLRR` for one 950-edge saddle polygon. Repeating the polygon $N$ times gives its $N$th power up to conjugacy, with no free cancellation. This use of a multiply traversed comparison loop is valid because the argument requires only disjointness from the obstacles. The finite examples with this word need no assumed membership in the asymptotic sequence.

The same [check](../../research/chua_separation/connection.py) also isolates outward passages before the deformation. In the 950 common cell enclosures, group each consecutive run where $\sigma x-3/2$ may vanish, for $\sigma=\pm1$. The adjacent cells have strict opposite signs of the gap. Throughout each run $\sigma y$ has the required strict sign, so every zero has derivative $9\sigma y$ of that sign. There is exactly one crossing in that run. No cell meets both levels. Each normalized positive half return has two outward right passages, and its inverted half has two outward left passages. The strict guards persist on a sufficiently small neighborhood. Hence **$J=4N$** and the outward word also equals $(L^2R^2)^N$ for these concatenations.

## Counts

Each column gives a lower bound. The first uses only the ordered pair of linking numbers. The next uses the whole word, then the word together with symmetry, then both plus selected Jones polynomials.

| Data | Records | Polynomials | Pair | Word | With symmetry | With Jones |
|---|---:|---:|---:|---:|---:|---:|
| Cards | 34 | 17 | 22 | 24 | 27 | 32 |
| Critical words | 389 | 58 | 33 | 42 | 55 | 92 |
| Peak search | 115 | 0 | 177 | 190 | 190 | 190 |
| Combined | 538 | 75 | 193 | 231 | 244 | **283** |

Here both the published representatives and their inverse partners are included, since the field is odd. With inversion identified the bounds become

| Data | Pair | Word | With symmetry | With Jones |
|---|---:|---:|---:|---:|
| Cards | 20 | 22 | 25 | 28 |
| Critical words | 33 | 42 | 55 | 77 |
| Peak search | 106 | **115** | 115 | 115 |
| Combined | 122 | 156 | 169 | **193** |

For the last column every occupied (word, symmetry) class contributes at least one, or the number of distinct known polynomials in that class if larger. Missing entries never increase the count. In the quotient, canonicalize $(w,J(x))$ jointly with $(\operatorname{swap}(w),J(x^{-1}))$. This prevents inconsistent choices of mirror image. The combined row uses a union because the data sets [overlap](../chua-global/ALIASES.md). The [counting code](../../research/chua_separation/summary.py) checks this directly.

## Interval and integer verification

The 538 witnesses use $\alpha=9$, $m_0=-8/7$, $m_1=-5/7$ and the decimal $\beta$ of each design record. The obstruction to connecting them holds on the entire four-dimensional box. The numerical seeds only initialize the [shooting validator](../../research/chua_word_prediction/enclose.py). At each decimal the code rechecks the primitive period, prescribed symmetry, first crossings, strict Schur inequalities, peak and return counts. The section and parameter radii supplied to the validator are $10^{-62},10^{-85}$ for the cards and critical words, and $10^{-92},10^{-155}$ for the peak search. The initial section sign selects the same partner as the design table.

### Proving the polygonal deformation is safe

All bounds use the maximum norm. On each affine flight, evaluate the orbit by interval matrix exponentials at steps $h<1/25$. The field has Lipschitz bound 15, with $e^{15h}<2$. For the flight starting at $X$ with equilibrium $c$ and linear part $A$, the acceleration over a step is bounded by $2\|A^2(X-c)\|$. Linear interpolation between the exact endpoints has coordinate error at most $h^2/8$ times this bound.

For a flight on side $\sigma=\pm1$, use the same error to enclose $\sigma x-3/2$ over a step by the interval hull of its endpoint values expanded by the chord error. If that interval meets zero, require strict signs at both endpoints and a nonzero interval for the derivative over the whole step. Thus endpoint signs determine whether there is an outward passage. Middle flights cannot reach these levels. For inversion closure append the opposite letters for the second half in the same time order. The proof checks $J>0$ and $T<64J$ directly against each enclosed period, independently of the global theorem.

For the backward obstacle flow with velocity $V$ the acceleration is bounded almost everywhere by $30\|V(X)\|$ on a step from $X$. This follows from the same Lipschitz bound and Grönwall's inequality for the velocity. The line segment from $X$ to $X+hV(X)$ expanded by $15 h^2\|V(X)\|$ therefore encloses the step. If its $x$ interval lies in one affine region use that region's exponential. Otherwise bisect to depth nine, using the first-order enclosure itself at unresolved substeps. The chord error on the full step is at most $15 h^2\|V(X)\|/4$, also through a switch. Straight closing edges have zero curvature error.

The verifier rounds vertices to an integer grid of spacing $10^{-13}$. Each edge receives its chord error plus the larger endpoint uncertainty including rounding, rounded up to grid units. This tube covers the whole pointwise linear homotopy from exact arc to polygon. The obstacle vertices keep the required sign of $N\cdot X$, so the obstacles retain a separating strip during this homotopy. The strip may be shrunk without changing the construction.

Project via the orientation-preserving coordinates

$$
(U,V,W)=(200x+143y+106z,\ y+v z,\ z)
$$

for integer view $v$. Reject noninteracting edge pairs by projected bounding boxes expanded by tube radii times the corresponding absolute row sums. All remaining orbit-obstacle pairs must separate in at least one original coordinate after recursive midpoint subdivision with integer arithmetic. The coordinate gap must strictly exceed the sum of radii. Inconclusive checks force refinement or failure. This proves the homotopy preserves disjointness. For linking, a self-intersection of a single curve during this deformation would be harmless.

### Counting the turns

On the integer polygons count projected crossings with $W_C>W_B$, where $C$ is the orbit and $B$ an obstacle. The closing paths in $U=0$ make no contribution. The Gauss integral with numerator $(C-B)\cdot(C'\times B')$ gives sign $-\operatorname{sign}\det(B',C')$ in projected coordinates at such a crossing. This is the negative of the local degree of the normalized difference $C-B$ at the north pole. The code uses $-B_+$ for the raw left polygon and therefore flips that sign once more for the left generator. Crossing parameters, depth and ordering use exact integers and fractions. A collinear candidate or a crossing at an edge endpoint rejects the view. Simultaneous hits of the same generator commute. Hits of opposite generators occur on opposite sides of the plane.

### Polynomial verification

For [69 selected rows](../../research/chua_separation/diagrams.json), [jones.py](../../research/chua_separation/jones.py) repeats the same fixed-decimal shooting calculation and uses its enclosed flights in the stronger [ambient isotopy certificate](../../research/chua_layer_atlas/ISOTOPY.md). It constructs an [integer diagram](../../research/chua_word_prediction/polygon.py), takes the mirror when the design record chooses the opposite partner, and uses Regina to simplify the classical knot diagram and compute its Jones polynomial with $x=\sqrt t$. The output gives pairs of exponent and coefficient. The SHA-256 digest identifies the integer polygon before optional inversion. This fixed-decimal polygon can differ from a polygon computed at a multiplier marker. The link and word checks do not depend on the diagram software, knot labels or minimal crossing numbers.

Six additional records inherit a polynomial by [certified identity of shooting roots](../chua-global/ALIASES.md), giving 75 known values from 69 direct diagram checks. The `coefficients_from` field identifies the source in these rows. For an inverted partner the code replaces every exponent by its negative and reorders the terms. A05 and its critical word partner have direct computations on both sides. The verifier checks their agreement.

## Replay

From the repository root with Python 3.12 and assertions enabled, use fresh temporary directories. The [obstacle verification](../chua-infinite-components/README.md) supplies the common box estimates used above.

```bash
python -m pip install -r research/chua_word_prediction/requirements.txt
export OPENBLAS_NUM_THREADS=1
g++ -std=c++17 -O3 -fPIC -shared research/chua_peak_search/count.cpp -o research/chua_peak_search/count.so
python research/chua_layer_atlas/seeds.py >/tmp/chua-roots.json
python research/chua_separation/words.py --roots /tmp/chua-roots.json --cache /tmp/chua-words --jobs 4
python research/chua_separation/jones.py --roots /tmp/chua-roots.json --cache /tmp/chua-polys --jobs 2
python research/chua_global/aliases.py --roots /tmp/chua-roots.json > /tmp/chua-aliases.json
diff -u results/chua-global/aliases.json /tmp/chua-aliases.json
python research/chua_separation/summary.py --cache /tmp/chua-words --jones /tmp/chua-polys
python research/chua_separation/connection.py
python research/chua_separation/test_words.py
```

The summary compares the full result with [words.json](words.json). For a short interval check append `--id E09 K25 K29 P75 K75` to the word calculation and omit the polynomial, alias, summary and connection commands. The small test suite checks the sign on a Hopf link, free reduction, geometric rejection and published counts. It cannot replace replaying the interval enclosures.
