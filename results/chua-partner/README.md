# Which asymmetric cycles can be connected?

**All 337 asymmetric records are classified.** They represent **328 global layers** if opposite partners are identified, and **656** with both partners included and tracked separately. The distinction holds throughout the [four-parameter atlas box](../chua-global/README.md). These are counts for this sample. The test applies to any asymmetric cycle in the box. Equality of the test values alone does not prove a connection.

[Crossing tables](partner.json) · [Verification code](../../research/chua_partner/mixed.py) · [Tests](../../research/chua_partner/test_mixed.py) · [Replay](#replay)

## A difference you can check in one entry

A01 and `S08_CRLLLLLLLL` have the same [voltage word](../chua-separation/README.md), $(LLRR)^5$, and the same Jones polynomial, $1$. To tell them apart, draw the orbit and its opposite in the $(x,y)$ plane. Use the turns of the voltage word to label their arcs. Count signed crossings where the first orbit goes above the other in $z$. Keep the counts separate for each pair of arc labels, with the merging rule below.

| Selected orbit | Entry $(0,6)$ above | Entry $(0,6)$ below |
|---|---:|---:|
| A01 | 0 | 1 |
| `S08_CRLLLLLLLL` | −1 | −1 |
| A02 | −1 | −2 |

An absent entry in [the data](partner.json) means zero. Central inversion swaps the two columns. Thus A01 cannot reach either partner of `S08_CRLLLLLLLL` through strictly attracting cycles. A02, whose word $(LLRR)^4$ is also preserved by inversion up to rotation, cannot reach its own opposite.

The ordinary linking number of any such pair is zero. Central inversion reverses ambient orientation and exchanges the two components, so the linking number equals its negative. The distribution of crossings among the labelled arcs retains information that cancels in the total.

## Classification of the sample

For each of the 337 records we compare its word and its two crossing tables against another record, and also against the inverse of that record. Matching words up to inversion give 103 groups and leave 4,370 unordered pairs of different records to test. The crossing tables separate 4,361 of those pairs even up to inversion.

- Six remaining pairs are [exact aliases](../chua-global/ALIASES.md), the cards A01 through A06 and their critical word equivalents. The selected members are opposite for A02 and A04.
- Three are [connected at distinct values of $\beta$](../chua-join/README.md). E07 connects to K6, `S11_CRLR` to K10 and E06 to the inverse of K4.

The nine pairs are disjoint. No selected orbit has the same full invariant as its own opposite. This proves the counts $337-9=328$ and $2\cdot328=656$. The [table audit](../../research/chua_partner/test_mixed.py) compares every pair and checks the signs against both sets of connection certificates. Of the 337 words, 259 are unchanged up to rotation by the exchange of L and R. Their two partners are distinguished by the crossing tables.

We publish tables for 264 records. Each of the remaining 73 has a unique word up to inversion and its word differs from its own inverse. The audit checks both conditions before using the counts. Missing data never serve as evidence of a difference.

## The invariant

Work with a primitive strict sink $C=(x,y,z)$ oriented by increasing time in the lossless three-segment circuit. The [equilibrium-level theorem](../chua-rotation/README.md) applies to

$$
\gamma=0,\quad 9\le\alpha\le9.015,\quad 14\le\beta\le14.7,\quad
-1.30\le h_0\le-1.27,\quad 2.57\le h_1\le2.58,\quad h_i=\alpha(1+m_i).
$$

For an asymmetric orbit, $C$ and $-C$ are disjoint by uniqueness of flow. The [local continuation theorem](../chua-contact/README.md) keeps the symmetry flag fixed on a connected component, including at a diode contact. Parametrize the two curves by the same phase circle, starting them at opposite points. Write $e=1-h_0/h_1$. Mark $C$ at the two rays

$$
R:\ x=e,\ y>0,\qquad L:\ x=-e,\ y<0.
$$

The projected curve avoids both tips. All crossings of these rays are outward because $\dot x=\alpha y$ at the levels. Thus the cyclic word $w$ has positive length $J$ and locally persistent marks. The opposite curve has the same mark times with exchanged letters.

Number letters from zero, using indices modulo $J$. Arc $i$ ends at mark $i$ and starts at mark $i-1$. Use the same numbering on the partner. Track a projected crossing at phases $(t,u)$ with $C_{xy}(t)=-C_{xy}(u)$ by its arc pair $(i,j)$, and use the following rule.

**Merge $(i,j)$ with $(i+1,j+1)$ whenever $w_i\ne w_j$.** Take the transitive closure. Indeed, the opposite curve interchanges letters, so this condition says that both next marks use the same ray. A projected crossing passing through that ray changes both indices together.

Split crossings into two tables by the sign of $z(t)+z(u)$, positive first. At a transverse crossing add

$$
\operatorname{sgn}\det\!\left(C'_{xy}(t),-C'_{xy}(u)\right)
$$

to the corresponding merged class. Exchanging $t$ and $u$ leaves the height sign fixed, swaps the indices and reverses the weight. The sum in each table is therefore zero.

### Tangencies and moving cuts

The rule extends to projections with arbitrary tangencies. On the phase torus use the continuous map

$$
F(t,u)=C_{xy}(t)+C_{xy}(u).
$$

On its compact zero set, $z(t)+z(u)$ never vanishes by disjointness. The merged class is locally constant on that set. Away from the marks this follows from continuity. At a zero on a ray, both phases are at marks. For nearby zeros both phases lie before their marks or both lie after, because the two projected points agree and both curves cross the ray strictly outward. The merging rule assigns the same class to either side and to the crossing at the mark. The argument works with moving rays and continuously chosen starting marks on nearby cycles.

Consequently the zero set splits into finitely many disjoint compact sets by merged class and height sign. In disjoint open neighborhoods isolating them, take **minus the Brouwer degree** of $F$ at zero, with the domain oriented by $(t,u)$. The sign gives the displayed determinant at regular zeros. Compactness excludes zeros outside those neighborhoods under small changes of the cycle, and local constancy on the joint zero set keeps each label in its neighborhood. Degree is invariant under that homotopy. This also handles a nonisolated zero set, a crossing of several strands or the diagonal $t=u$. The proof requires only disjointness between the two curves and preservation of the marked ray crossings during an auxiliary deformation.

### Phase and sign conventions in the data

Each merged class is a directed path or a cycle when edges point to $(i+1,j+1)$. Represent a path by its first pair, whose preceding letters are equal. Represent a cycle by $(0,(j-i)\bmod J)$. Store nonzero totals as sorted triples `[i,j,count]`.

For the phase choice consider all rotations of both $w$ and its letter exchange. Keep every shift $k$ attaining the least word in this combined list. Shift both arc indices by $-k$, recompute the path or cycle representatives in that numbering and sort the triples. Keep the lexicographically least list **independently for each height sign**. This normalization may discard some relative phase information and is invariant under changing the initial mark. The original voltage word is still compared using rotations alone. Under inversion the allowed shifts stay the same, both plane coordinates change sign, the determinant stays fixed and the two height tables exchange places. There is no reversal of time.

## The same test from a voltage trace

One exact least period of $x$ suffices. For each ordered pair of phases with

$$
x(t)=-x(u), \qquad \dot x(t)=-\dot x(u)
$$

let $\chi_t$ be $+1$ for an upward crossing of its own level $x(t)$, $-1$ for a downward crossing, and zero at an extremum. Define $\chi_u$ the same way. Use the **second derivative of the sum** to select the table and find the weight,

$$
H(s)=x(t+s)+x(u+s),\qquad
\boxed{\quad d=\operatorname{sgn}H''(0),\qquad
  \text{weight}=d\,\operatorname{sgn}(\chi_u-\chi_t).\quad}
$$

The sign $d=+1$ selects the upper table. Take $\operatorname{sgn}0=0$ in the weight. At a transverse crossing the weight simplifies to $-d\,\operatorname{sgn}\dot x(t)$. At a diode switch the individual second derivatives can fail to exist, but the displayed sum always has a nonzero second derivative there for a crossing of opposite partners. Equivalently, $d$ is the sign of $H(s)$ for all sufficiently small nonzero $s$. The set of phase pairs is finite. Thus the rule also covers tangencies. Finite resolution and noise can obscure the crossings, so the numerical certificates use interval enclosures instead.

### Proof of the voltage rule

The [equations](../chua-contact/README.md) give $\dot x=\alpha y-g(x)$ and $\dot y=x-y+z$ with odd Lipschitz $g$. Equality of the voltages and their derivatives on two strands is equivalent to equality of their $(x,y)$ projections. For the proof let $C,D$ denote the two strands in their actual orientations, here $D=-C$, and write

$$
S=z_C(t)-z_D(u)\ne0,\qquad a=\dot y_C(t),\qquad c=\dot y_D(u).
$$

Then $a-c=S$. Since $H(s)=x_C(t+s)-x_D(u+s)$ satisfies $H(0)=H'(0)=0$, Lipschitz continuity bounds the difference of the two $g$ terms by $O(|H(s)|)=o(|s|)$. Hence $H''(0)=\alpha S$. The height sign therefore uses only the voltage.

Each voltage has a definite leading power through its own level, of order one, two or three. To see the stationary cases, set $v(s)=x_C(t+s)-x_C(t)$ at a zero of $\dot x_C$. Then

$$
v'+q(s)v=\alpha(y_C(t+s)-y_C(t))
$$

with $q$ a bounded divided difference of $g$. Integration gives leading term $\alpha a s^2/2$ if $a\ne0$. Otherwise $\ddot y_C(t)=-\beta y_C(t)\ne0$, since $y_C(t)=0$ together with $\dot x_C=\dot y_C=0$ would be an equilibrium. The leading term is then $\alpha\ddot y_C(t)s^3/6$. The same expansions for the velocity follow by substitution into the equation. This handles stationary crossings on either side of a diode seam.

Suppose $c\ne0$. Near the phase pair the condition $y_C(\tau)=y_D(f(\tau))$ uniquely determines the second phase with $f(t)=u$, $f'(t)=a/c$. Along that graph let $G(\tau)=x_C(\tau)-x_D(f(\tau))$. Subtracting the voltage equations gives

$$
G'+q_1 f' G=(1-f')\dot x_C,\qquad 1-f'(t)=-S/c,
$$

where $q_1$ is another bounded divided difference. The integrating factor tends to one at $t$, and $1-f'$ tends to $-S/c\ne0$. Thus if $x_C(t+s)-x_C(t)$ has leading term $A s^m$ then

$$
G(t+s)=-(S/c)A s^m+o(|s|^m).
$$

In particular, this projected crossing is isolated even when the common voltage derivative vanishes. Change coordinates from $(\tau,\upsilon)$ to $(\tau,v)$ with $v=y_C(\tau)-y_D(\upsilon)$. The coordinate change has orientation $\operatorname{sgn}(-c)$. In these coordinates the map $F=(x_C-x_D,y_C-y_D)$ has form $(B(\tau,v),v)$ with $B(\tau,0)=G(\tau)$. Straight interpolation to $(G(\tau),v)$ keeps exactly the same zeros in a small rectangle. Hence the local degree of $F$ equals $\operatorname{sgn}(-c)$ times the one-dimensional degree of $G$, which gives $\operatorname{sgn}(S)\chi_C$, where $\chi_C$ is the crossing direction on the first strand. Two stationary extrema give degree zero. A stationary cubic on the first strand against an extremum on the second gives degree $\operatorname{sgn}(S)\operatorname{sgn}(A)$.

For a nonzero common voltage derivative, the two strands have equal crossing directions. For zero derivative and $c\ne0$, the second strand has an extremum. In both cases $\chi_C=\operatorname{sgn}(\chi_C+\chi_D)$. When $c=0$ we have $a\ne0$ and exchange the strands. This reverses the local degree and $S$ together. Hence minus the local degree is always $-\operatorname{sgn}(S)\operatorname{sgn}(\chi_C+\chi_D)$. For opposite partners $\chi_C=\chi_t$ and $\chi_D=-\chi_u$, proving the formula. Compactness of the zero set and isolation of every zero imply finiteness.

For two distinct phases on the **same orbit**, the local calculation also holds. Use equal voltages and equal first derivatives, use the difference $x(t+s)-x(u+s)$ for $H$ and replace $\chi_u-\chi_t$ by $-\chi_t-\chi_u$ in the weight. This gives the local sign with the two strands in the stated order.

## From the orbit to an integer calculation

The [verifier](../../research/chua_partner/mixed.py) revalidates the full-period shooting solution at the printed decimal $\beta$ using [the word validator](../../research/chua_separation/words.py). It checks the selected member against the three signed seed coordinates, the peak and return counts and the outward word. Here $e=3/2$. It then uses [interval cells for straight interpolation](../../research/chua_layer_atlas/ISOTOPY.md) between that orbit and an integer polygon scaled by $10^{-26}$. The second curve uses the negative of the same interpolation.

1. The field `samples` specifies the number of cells per flight. For the six records with `aligned`, an exterior flight of duration $t>6$ is split at $t-6$. For $3<t\le6$ it is split at $t-3$. Each resulting piece gets the stated number of cells. Equal time steps near the ends of long flights improve the difference bounds.
2. In every cell whose enclosure can meet a marking ray, require the correct strict sign of $y$ and of the outward voltage derivative throughout interpolation. Both endpoints must stay off that level. Thus the endpoint signs give the exact marks on the same edges all the way to the polygon. Cells strictly on the wrong side in $y$ miss the ray.
3. Sweep the outward-rounded integer boxes of both families in $x$ and retain all candidates overlapping in $(x,y)$. For possible spatial collisions use upper and lower bounds on $z$, then the [endpoint and synchronous difference tests](../../research/chua_layer_atlas/ISOTOPY.md#proof-of-the-polygon-certificate). The endpoint tests use both unit cell time and physical time. In the latter form the sum of two displacements lies in the hull of physical velocities multiplied by a common scalar in $[0,h_i+h_j]$. The synchronous test uses the same affine field after reflection when both cells have the same region label. Any unresolved collision forces refinement or failure.
4. Evaluate projected polygon intersections with exact integer determinants. Reject inconclusive collinearity, intersections at vertices or marks, and zero height gaps. Exchanging phases supplies the second crossing from each unordered pair of cells. Normalize the resulting tables as above.

## Replay

From the repository root with assertions enabled, generate the same seeds as in the [word calculation](../chua-separation/README.md#replay).

```bash
python -m pip install -r research/chua_word_prediction/requirements.txt
export OPENBLAS_NUM_THREADS=1
g++ -std=c++17 -O3 -fPIC -shared research/chua_peak_search/count.cpp -o research/chua_peak_search/count.so
python research/chua_layer_atlas/seeds.py >/tmp/chua-roots.json
python research/chua_partner/mixed.py --roots /tmp/chua-roots.json --cache /tmp/chua-mixed --jobs 3 --replay
python research/chua_partner/test_mixed.py
```

For the three examples append `--id A01 A02 S08_CRLLLLLLLL` to the `mixed.py` command. A full replay checks the complete record set and every stored table against fresh enclosures. Without `--replay` the program searches for a sufficient mesh and can also evaluate other asymmetric records by ID. The quick tests use the published tables, with separate interval replays for the [global ray theorem](../chua-rotation/README.md#reproduction), [words and aliases](../chua-separation/README.md#replay) and [connecting paths](../chua-join/README.md).
