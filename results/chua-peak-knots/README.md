# Which Chua cycles trace the same knot?

The **538 design markers represent exactly 118 knot types**, or **116** if a knot and its mirror count as one. Adding the three intermediate cycles E05_CR, S08_CR and S11_CR gives **541 records** with the same totals. All three are unknots. Including every opposite orbit obtained by inverting the initial state gives **195 knot types**. The [class list](classes.json) groups the selected IDs and gives the two numbers needed to identify the opposite type.

The 115 peak-search markers alone represent **108 types**, even after identifying mirror images. Here is their entire partition.

| Markers | Knot |
|---|---|
| K3, K4, K5, K6, K7, K10, K30 | Unknot |
| K8 | $T(2,5)$ |
| K11 | $T(2,-5)\mathbin{\#}T(2,5)$ |
| K13, K15 | $T(2,-7)\mathbin{\#}T(2,7)$ |
| Other 104 | One distinct nontrivial type per ID |

Each of those 104 individual types has a complete oriented [diagram](diagrams.json). Its marker ID serves as the class label. A separate [complement calculation](../chua-knot-range/README.md#two-tests-of-the-range) identifies K9 with the pretzel knot $P(-2,3,7)$ up to reflection and proves that K21 is nonfibered. Table names, minimal crossing numbers and prime decompositions are not required for the partition. Different knots obstruct continuation of the same regular embedded periodic orbit. A shared knot alone cannot establish that two records belong to one dynamical layer.

[Choose a torus knot of any size](../chua-torus/README.md) · [Infinitely many attracting knot types at one setting](../chua-torus-coexistence/README.md)

## A quick way to tell them apart

For a knot with Alexander polynomial $\Delta(t)$, write $A$ for the odd part of $|\Delta(2)|$. For example, the unknot has $A=1$. K9 has determinant one, just like the unknot. But its $A=599$ proves that it is knotted.

| Marker | Crossings in this projection | Determinant $\lvert\Delta(-1)\rvert$ | $A$ |
|---|---:|---:|---:|
| K3 | 2 | 1 | 1 |
| K8 | 18 | 5 | 11 |
| K9 | 22 | 1 | 599 |
| K25 | 104 | 1 | 42025 |
| K38 | 344 | 331 | 1280389070349436253345569 |

The two invariants ignore reflection and reversal of traversal. A knot's Alexander polynomial is defined up to multiplication by $\pm t^j$. The odd part removes the power of two ambiguity at $t=2$. Equivalently one can work in the dyadic rationals and remove all factors of two from numerator and denominator. The symmetry $\Delta(t^{-1})=\pm t^j\Delta(t)$ gives the same answer when using the opposite crossing convention.

**Here the separation is exhaustive.** The 106 records in [diagrams.json](diagrams.json) have pairwise distinct $A$. Two match previously named knots, K3 and K8. Their identifications follow by diagram simplification. Each of the remaining 104 has $A>1$ and differs from every previously named class.

The [423 card and critical-word diagrams](../chua-extended-knots/diagrams.json) and [nine other peak diagrams](../chua-extended-knots/peaks.json) have 14 verified names. For a torus knot, with $p,q$ positive and coprime, the standard Alexander formula gives

$$
A(T(p,\pm q))=\frac{2^{pq}-1}{(2^p-1)(2^q-1)}.
$$

Connected sums multiply these values. The 14 names give 12 values. The only ties between names are the two handed versions of $T(2,3)$ and the two of $T(2,5)$. The [Jones calculations](../chua-extended-knots/README.md) distinguish both handed pairs. Thus the totals are $14+104=118$ and $12+104=116$. Equalities within a class follow from explicit identifications with the same diagram type. For the [three intermediate windows](../chua-doubled/README.md), the symmetry-breaking child tends once around an unknotted parent and inherits its knot. [The grouping script](../../research/chua_peak_knots/classes.py) checks this accounting.

## What changes under inversion?

The flow commutes with $(x,y,z)\mapsto(-x,-y,-z)$. This map reverses ambient orientation and preserves the time direction. It takes each knot to its mirror. The second number in the [class list](classes.json) is $c_3$, the coefficient of $h^3$ in the Jones polynomial $V(e^h)$ with $V_{\bigcirc}=1$. A mirror replaces $h$ by $-h$. Thus the pair $(A,c_3)$ for the chosen orbit becomes $(A,-c_3)$ for the opposite orbit. For example K35 has $c_3=846$ and its partner has $-846$.

These pairs give a complete test for this finite collection. Every zero $c_3$ here belongs either to an unknot or to an inversion-symmetric orbit. The latter is carried onto itself with a phase shift and is therefore equivalent to its mirror. Among the selected classes, the only equal $A$ with opposite nonzero $c_3$ are the two known handed pairs. Inverting any two equivalent representatives gives equivalent mirrors. This accounts for every equality after adjoining the partners. All other pairs differ in at least one invariant.

The 104 individually labeled classes include 33 symmetric cycles and 71 asymmetric ones with nonzero $c_3$. The named classes supply six more mirrors absent from the chosen records. Thus all opposite orbits together add $71+6=77$ types to the original 118.

### Computing the cubic coefficient without expanding the whole polynomial

The [calculation](../../research/chua_peak_knots/jones3.py) uses the Jones skein relation for a positive crossing, a negative crossing and the oriented smoothing

$$
t^{-1}V_+ - tV_-=(t^{1/2}-t^{-1/2})V_0.
$$

At $t=e^h$ the constant term for a link with $m$ components is $(-2)^{m-1}$, by crossing changes to an unlink. The linear coefficient for knots vanishes by the same argument. Write a knot's expansion as $1+c_2h^2+c_3h^3+O(h^4)$. A two-component link with component knots $P,Q$ and linking number $\ell$ has expansion

$$
-2-3\ell h-\left(\tfrac14+2c_2(P)+2c_2(Q)+3\ell^2\right)h^2+O(h^3).
$$

Indeed, for split components multiply their polynomials by $-t^{1/2}-t^{-1/2}$. Changing a negative intercomponent crossing to positive increases $\ell$ by one. The skein relation changes the linear coefficient by $-3$ and the quadratic coefficient by the sum of the two linear coefficients. These differences determine the expression by crossing changes to a split link.

For a crossing of a knot, the oriented smoothing gives such a pair $P,Q$. Comparing the quadratic and cubic coefficients now yields

$$
\begin{aligned}
c_2^+-c_2^- &=-3\ell,\\
c_3^+-c_3^- &=c_2^++c_2^--2c_2(P)-2c_2(Q)-3\ell^2.
\end{aligned}
$$

Traverse the diagram and change each crossing first encountered underneath. This ends at a descending unknot. For each change, add the displayed difference multiplied by the current crossing sign. The smoothing's linking number is half the sum of the signs on chords interleaved with this crossing. The chords entirely on each side give the two individual subdiagrams.

For a faster quadratic coefficient, sum over all interleaved pairs with exactly one chord first encountered underneath. Multiply the sum of their sign products by $-3/2$. This follows from the first difference equation because a pair with both chords first encountered underneath contributes twice with opposite signs. The code counts pairs using bit sets and exact integers. [Results for all 106 diagrams](jones3.json) use this procedure. The remaining records use the full archived Jones polynomials with variable $\sqrt t=e^{h/2}$.

## From the orbit to the invariant

1. Reconstruct the [peak seeds](../chua-peak-search/peaks.jsonl) at the stored decimal $\beta$. The [shooting proof](../../research/chua_separation/words.py) verifies a primitive attracting cycle with the reported symmetry, maxima and returns. The verifier checks the selected section point against the [design record](../chua-design/index.json).
2. The [interval isotopy](../../research/chua_layer_atlas/ISOTOPY.md) certifies the deformation to a particular integer polygon at scale $10^{26}$, using the [physical time cones](../../research/chua_layer_atlas/FOX75.md). The mesh has 512 subdivisions per flight in 81 cases, 1024 in 21 cases and 2048 in four cases. These 106 polygons contain 8,433,664 vertices in total.
3. [Integer projection](../../research/chua_word_prediction/polygon.py) uses view 3, $(x,y,z)\mapsto(10x-3z,20y+3z,z)$, of positive determinant. Each tuple $(a,b,c,d)$ lists incident edge labels counterclockwise from the incoming lower strand. Labels advance along the time orientation, modulo twice the crossing count. The upper strand exits through $b$ at a positive crossing. The [verifier](../../research/chua_peak_knots/certify.py) checks all 135,382 crossing signs and all oriented edge labels against Regina's conversion. It stores the complete signature with reflection, reversal and diagram rotation disabled. A signature is an encoding of one diagram. Two different encodings can represent isotopic knots.
4. The [exact integer calculation](../../research/chua_peak_knots/alexander.py) assigns one variable to each arc between underpasses. Write $u,v,w$ for the incoming lower, outgoing lower and upper arc variables. The Alexander relations are $tu-v+(1-t)w=0$ at positive crossings and $u-tv+(t-1)w=0$ at negative crossings. These are the two Wirtinger relations after Fox differentiation and abelianization, up to the choice of $t$ or $t^{-1}$. Deleting one row and one column gives the classical knot Alexander minor. Evaluate it at $-1$ and $2$. Eliminate unit pivots by integer row operations, then use an exact FLINT determinant for the remaining block. For K75 the value at $-1$ independently recovers the [Fox determinant 475](../../research/chua_layer_atlas/FOX75.md).

The archive fields `sha256` and `pd_sha256` hash the vertex and crossing arrays respectively, serialized as compact JSON. `signature` reconstructs the oriented diagram via `regina.Link.fromSig`. `alexander_2_odd` is a decimal string because some values have hundreds of digits.

## Replay

From the repository root with Python 3.12 and assertions enabled, check the class counts and then the invariants starting from the saved signatures.

```sh
python research/chua_peak_knots/classes.py | diff -u results/chua-peak-knots/classes.json -
python -m pip install -r research/chua_word_prediction/requirements.txt
export OPENBLAS_NUM_THREADS=1
python research/chua_peak_knots/test_diagrams.py
python research/chua_peak_knots/certify.py --diagrams-only
python research/chua_peak_knots/jones3.py --jobs 2 | diff -u results/chua-peak-knots/jones3.json -
```

For the complete orbit, isotopy and projection checks on these 106 records, run the following. The largest polygon, K173, uses 622,592 vertices. Allow about 2.5 GiB for a large worker. Start with one worker or choose `--jobs 2` if memory permits.

```sh
g++ -std=c++17 -O3 -fPIC -shared research/chua_peak_search/count.cpp -o research/chua_peak_search/count.so
python research/chua_peak_knots/certify.py --id K3 K8 K9 K38 K75
python research/chua_peak_knots/certify.py
```

Add `--cache /tmp/peak-polygons` to keep the verified integer polygons as gzip-compressed JSON. The other inputs to the class count have their own [diagram replay](../chua-extended-knots/README.md#replay) and [intermediate-window replay](../chua-doubled/README.md).
