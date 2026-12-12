# Jones polynomials for every shared word and symmetry class

[432 polynomials](jones.json) · [423 card and critical-word knot types](#all-423-card-and-critical-word-knots) · [Nine peak knot types](#nine-peak-knot-types) · [Verification code](../../research/chua_extended_knots/punctures.py) · [Earlier word and knot comparison](../chua-separation/README.md) · [Replay](#replay)

The 538 [design records](../chua-design/index.json) and their centrally inverted partners represent **at least 304 connected components** of primitive strict sinks up to phase, or **204 up to phase and inversion**. These bounds use just the cyclic linking word, inversion symmetry and Jones polynomial in the [lossless four-parameter atlas box](../chua-separation/README.md#what-is-being-compared). Equal invariant values leave connectivity undecided. The result counts components represented by these witnesses, with no upper bound on the number of components in the full box.

| Source | Records | Direct polynomials | Lower bound up to phase | Also identify inversion |
|---|---:|---:|---:|---:|
| Cards | 34 | 34 | 32 | 28 |
| Critical words | 389 | 389 | 111 | 86 |
| Peak search | 115 | 9 | 190 | 115 |
| Union | 538 | 432 | **304** | **204** |

The earlier comparison had 75 polynomials and gave lower bounds of 283 and 193. All 75 coefficient lists agree. The 432 published representatives have 14 distinct Jones polynomials. The union counts [shared witnesses](../chua-global/ALIASES.md) once.

The [full comparison](../chua-global/README.md#what-did-the-comparison-prove) decides the remaining pairs with additional tests and gives 514 global layers up to inversion for the same 538 records. The [knot census](../chua-peak-knots/README.md) counts knot types separately.

## Why 432 calculations suffice

For each sink record the oriented cyclic word $w$, a flag $s$ for inversion symmetry and the Laurent polynomial $V(x)$ with $x=\sqrt t$. Inversion gives $(\operatorname{swap}(w),s,V(x^{-1}))$, including cyclic rotation to canonical order. A symmetric sink must agree with its inverse. Count distinct triples, using the lesser of the two triples if inversion is identified.

The calculation includes every card and critical word, plus K4, K5, K6, K7, K10, K11, K13, K15 and K30. Each of the remaining 106 records has a unique pair of word and symmetry among all records even after allowing a swap of letters. If such a record is asymmetric, its inverse already has a different word. The verifier checks both conditions. Consequently **no missing polynomial could further increase either count** for this triple on this catalogue. Other invariants could.

## Which polygon represents the printed setting?

The witnesses are on the classical transect $\alpha=9$, $m_0=-8/7$, $m_1=-5/7$, $\gamma=0$. Each of the 423 card and critical-word records has a [validated shooting box](../chua-robust/README.md) on a closed $\beta$ interval containing the exact multiplier marker and the printed decimal. The marker polygon comes from the marker solution. The [linking word calculation](../chua-separation/README.md#interval-and-integer-verification) used the decimal solution.

To compare them, the verifier repeats the fixed-decimal shooting proof and checks every enclosed switch coordinate and flight time against the same contraction box. The construction of the box in [robust.py](../../research/chua_layer_atlas/robust.py) is independent of which solution is tested for inclusion. Uniqueness and strict stability throughout the interval give a continuous family of primitive embedded cycles between the two orbits. This transports the knot type to the printed setting. The nine peak witnesses use direct [isotopy proofs](../../research/chua_layer_atlas/ISOTOPY.md) at the printed decimals.

The integer coordinates are in units of $10^{-26}$, with implicit closure. The `sha256` field identifies the compact JSON array of triples **before** multiplying every coordinate by `sign` to select the published member. The verifier reconstructs each marker polygon with the original `samples` per flight and compares its digest with the earlier isotopy certificate. In the 15 cases marked `refined`, outer flights longer than three time units are split off at the start of their last six units when longer than six, or last three otherwise. Both pieces use the stated number of subdivisions. A digest identifies data. The geometric proof can be repeated with `--full`.

## Keeping the deformation away from the two vertical lines

At the classical parameters the punctures of the $(x,y)$ projection are $(\pm3/2,0)$. For the pointwise straight-line isotopy from the validated orbit to the integer polygon, the verifier checks exclusion of the two corresponding vertical lines at every phase.

- On a middle flight $|x|\le1$ for the orbit. All polygon vertices on the flight satisfy $|x|<3/2$.
- On an outer flight with sign $\sigma$, the orbit and polygon lie in $\sigma x>0$. This excludes the opposite line.
- Bisect each outer flight or refined piece into dyadic time intervals. On each accepted interval the exact orbit and its polygonal subarc both lie strictly on the same side of one of the planes $x=3\sigma/2$ or $y=0$. The entire interpolation then lies on that side by convexity. Orbit enclosures use [interval exponential propagation](../../research/chua_word_prediction/enclose.py). Polygon subarcs are checked at their vertices and at the exact fractional edge endpoints. The field `checks` counts outer subintervals visited, including subdivisions. The other half of an inversion-symmetric orbit follows by negation.

As an independent sign check, compute every crossing of $x=3\sigma/2$ on the selected polygon by integer arithmetic. Require outward travel exactly when $\sigma y>0$. Reading $L$ on the left and $R$ on the right at outward passages and rotating cyclically recovers both `word` and `outward` from [words.json](../chua-separation/words.json).

The [integer projection](../../research/chua_word_prediction/polygon.py) uses the view number in `projection`. For `sign` equal to $-1$ the computation mirrors the diagram. Regina checks a single classical component, simplifies the diagram and computes the Jones polynomial. Each nonzero term is an exponent and integer coefficient pair in ascending exponent order. Agreement of polynomials alone does not establish isotopy.

## All 423 card and critical-word knots

The [diagram certificates](diagrams.json) confirm **all 423 published names**. The [verifier](../../research/chua_extended_knots/diagrams.py) checks each polygon digest and sign, projects the polygon using integer arithmetic, and simplifies the resulting diagram by Reidemeister moves in Regina. It compares full diagram signatures with reflection and orientation reversal disabled. These signatures encode complete diagrams and can be decoded to repeat the name check separately.

| Records | Type | Verification after simplification |
|---:|---|---|
| 255 | Unknot | Crossing-free circle |
| 79 | $T(2,q)$ | Same diagram signature as the signed standard torus knot |
| 72 | $T(2,-q)\mathbin{\#}T(2,q)$ for $q=3,5$ | Same signature as a connected sum of standard diagrams |
| 17 | $T(p,q)$ for $p=3,4,5$ | Explicit braid conjugacy to the signed standard braid |

For connected sums, the verifier cuts the two standard diagrams between crossings and joins their oriented traversals. It concatenates their Gauss codes, renumbering crossings in the second diagram and keeping all crossing signs. The field `cut` gives the cyclic offset of the second code.

For the 17 higher-index torus knots, let $B$ be the recorded `braid`, $X$ the `conjugator` and $D=(\sigma_{p-1}^{-1}\cdots\sigma_1^{-1})^{|q|}$, since these cases all have $q<0$. The closure of $B$ must reproduce the reduced diagram signature, and the closure of $D$ must reproduce the standard reference. The verifier then compares the reduced images of **every** free generator for $BX$ and $XD$ using [Artin's faithful braid action](../../research/chua_word_prediction/torus.py). Equality proves $BX=XD$, so the closed braids are isotopic. The search for $X$ plays no role in checking this equality.

These are signed knot types. The orientation of the traversal is also harmless for these families. Complex conjugation in both coordinates on the unit sphere in $\mathbb C^2$ preserves ambient orientation and reverses the parametrization of a standard torus knot. Connected sums of invertible knots are invertible too.

## Nine peak knot types

The [diagram certificates](peaks.json) identify all nine peak-search knots in this comparison. K13 and K15 have different peak counts but the same knot. K30 illustrates how little the number of crossings in one projection says about the final type. All 449 crossings disappear during simplification.

| Peak records | Knot | Crossings after simplification |
|---|---|---:|
| K4, K5, K6, K7, K10, K30 | Unknot | 0 |
| K11 | $T(2,-5)\mathbin{\#}T(2,5)$ | 10 |
| K13, K15 | $T(2,-7)\mathbin{\#}T(2,7)$ | 14 |

The symbol $\#$ denotes connected sum. The [verifier](../../research/chua_extended_knots/peak_knots.py) repeats the fixed-decimal shooting and polygon isotopy checks and reads projection 3 by integer arithmetic. Regina simplifies each single-component diagram by Reidemeister moves. For the six unknots it reaches a crossing-free circle. For each of the other three it checks equality of the complete diagram signature against a connected sum built from a standard two-strand torus knot and its mirror. The comparison disables both reflection and orientation reversal. No identification is inferred from the Jones polynomial.

## Replay

From the repository root with Python 3.12 and assertions enabled, first check the counts from the published data.

```sh
python -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1
python research/chua_extended_knots/test_punctures.py
python research/chua_extended_knots/punctures.py --summary
python research/chua_extended_knots/diagrams.py --diagrams-only | diff -u results/chua-extended-knots/diagrams.json -
python research/chua_extended_knots/peak_knots.py | diff -u results/chua-extended-knots/peaks.json -
```

For the interval and polynomial checks, generate the card seeds and run the verifier.

```sh
g++ -std=c++17 -O3 -fPIC -shared research/chua_peak_search/count.cpp -o research/chua_peak_search/count.so
python research/chua_layer_atlas/seeds.py >/tmp/chua-roots.json
python research/chua_extended_knots/punctures.py --roots /tmp/chua-roots.json --jobs 2 --cache /tmp/marker_xyz
```

Append `--id A04 E05_CRLL K11` for a short run. Append `--full` to repeat the marker inclusion and isotopy checks as well. Omit `--cache` to avoid exporting vertices. When supplied, the directory receives `ID.json` with the signed choice still to be applied and `ID.meta` with the sign, mesh, number of checks and digest. The comparison with earlier linking words relies on the [separate word replay](../chua-separation/README.md#replay).

The fast `--diagrams-only` check assumes the archived reductions. To repeat all 423 projections and reductions from a complete polygon export, run

```sh
python research/chua_extended_knots/diagrams.py --cache /tmp/marker_xyz --jobs 4 > /tmp/chua-diagrams.json
diff -u results/chua-extended-knots/diagrams.json /tmp/chua-diagrams.json
```

Replace `--cache /tmp/marker_xyz` with `--roots /tmp/chua-roots.json` to repeat the interval and isotopy proofs in the same run. Append `--discover` to search for projections and conjugators afresh.
