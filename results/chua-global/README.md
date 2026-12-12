# Global layers of attracting periodic orbits in Chua’s circuit

Vary [α, β, m₀ and m₁ within the atlas range](CLASSIFICATION.md#1-the-objects) with γ fixed at zero. Two periodic orbits share a [layer](../../README.md#from-one-orbit-to-a-layer) if you can continuously change one into the other without losing attraction.

The [comparison tool](https://griboedow.github.io/research/chua-gpu-atlas/results/chua-global/README.html#global) decides all 146,070 pairs among 541 records. The original 538 designs and three intermediate branches represent 517 layers up to inversion. Try K25 and K29. Both wind 14 times around each outer equilibrium in the voltage plane. The order of the turns proves they belong to different layers.

[How to classify a layer](CLASSIFICATION.md) · [Width along a branch](../chua-global-width/README.md) · [Width directly from the flow](COUNTING.md) · [Find circuit settings](../chua-design/README.md) · [Test a voltage word](ITINERARY.md) · [Read the equations](../../docs/chua-faq.md#circuit-parameters)

[The knot census](../chua-peak-knots/README.md) gives 118 knot types for these records, 116 up to reflection and 195 after adjoining every inverted partner. The same knot can occur on different layers. Check K13 and K15 for an example.

[Choose a torus knot of any size](../chua-torus/README.md) · [Infinitely many attracting knot types at one setting](../chua-torus-coexistence/README.md)

## The classification in three steps

1. **Count outward passages.** On the classical scan, mark every crossing of $x=1.5$ going up and $x=-1.5$ going down. Write R or L respectively, for one least period. The start of the list is arbitrary. [This voltage code equals the topological linking word](../chua-infinite-components/WORD.md) throughout the box. The length $J$ and cyclic list survive continuous changes of the circuit, even when peaks appear or diode contacts disappear.
2. **Use a finite search domain.** For any fixed $J$ the entire layer has least period $T<59J$, at most $2J$ changes of affine region and $3\le J\le K<31.5J$ voltage maxima. These [bounds](../chua-stopping/README.md) hold on the entire parameter box below. For K25 and K29 the common value $J=28$ bounds both entire layers by $T<1652$.
3. **Separate or connect.** Different cyclic orders imply different layers. Other distinctions include symmetry and the [knot of the orbit](../chua-separation/README.md). For an exact classification refine $J$ by a component of the [finite graph at that count](CLASSIFICATION.md). Graphs obtained with interval bounds eventually give this same partition at each fixed $J$. A chain of certified continuations proves a connection immediately. A [sufficient stopping test](../chua-stopping/DECISION.md) uses the rank of the neutral boundary. Its hypotheses need verification.

A **global layer** counts a connected family of parameter values *together with* a primitive attracting cycle, up to time shift. Both transverse multipliers must have modulus below one. The plots in the original numerical atlas sample projections of such families. At a single setting several cycles can coexist, even [two belonging to one layer](../chua-global-width/README.md).

The results use the three-segment lossless circuit, $\gamma=0$, with $h_i=\alpha(1+m_i)$ and

$$
9\le\alpha\le9.015,\qquad14\le\beta\le14.7,\qquad
-1.30\le h_0\le-1.27,\qquad 2.57\le h_1\le2.58.
$$

Off the classical scan the moving levels are $x=\pm(1-h_0/h_1)$. A path leaving this box is outside the classification. Central inversion means replacing $(x,y,z)$ by $(-x,-y,-z)$ throughout a cycle. The tool can group these partners or track the selected members separately.

## How many layers are there?

**Growth with the crossing count.** The [exponential bounds](../chua-growth/EXPONENTIAL.md) give the order of growth at any fixed positive Schur margin below one. Even a single word can support exponentially many different knots. The simpler linear estimate below counts a particular sequence.

**Countably infinitely many.** [The proof](../chua-infinite-components/README.md) gives infinitely many even after identifying inverse partners. At suitable settings infinitely many distinct layers occur together. Each fixed $J$ contributes only finitely many layers. The original catalogue is a sample.

There is an explicit prediction for a sequence near $\beta_*\approx14.30635909996146$ with $\alpha=9$, $m_0=-8/7$, $m_1=-5/7$. For every integer $N\ge27$ there are two inverse partners with $N$ upward zero crossings, $5N$ peaks and $J=4N$. For odd $N\ge55$ there is also a symmetric orbit at other settings. Their cyclic order is $(LLRR)^N$. [All $8N$ switches and the absence of grazings](ITINERARY.md) follow from this word across each entire layer. Even these matching lists and counts leave room for an exponentially large difference in widths.

**How quickly must the atlas grow?** Let $L(q)$ count global layers up to inversion with $J\le q$. Each is counted only once. The graph theorem makes $L(q)$ finite. The explicit sequence gives at least one layer per sufficiently large $N\le q/4$ and a second one for odd $N$, separated by symmetry. Thus

$$
\liminf_{q\to\infty}\frac{L(q)}{q}\ \ge\ \frac{3}{8}.
$$

Similarly the number of global layers containing at least one orbit with at most $k$ peaks is finite since $J\le K$. Its lower asymptotic ratio to $k$ is at least $3/10$, by taking $N\le k/5$. These are lower bounds. Other sequences can contribute more.

For a cycle making one excursion near the certified homoclinic connection let $\beta_p$ be any point of its window and $p$ its signed period. The [width law](../chua-infinite-components/SCALING.md) is

$$
W_p\sim Q(\beta_p-\beta_*)^2,\qquad 56.53<Q<57.88 .
$$

The stronger [finite result](../chua-finite-width/README.md) gives $57.16<W_p/(\beta_p-\beta_*)^2<57.24$ at **every signed period $p\ge54$**. You can [predict by peak count](../chua-finite-width/README.md#select-a-peak-count-and-compare-widths) and choose a certified interval inside a window. For a different family use the [general formula and overlap calculation](../chua-global-width/README.md). A [verified grazing](../chua-grazing-example/README.md) shows why even a fixed multiplier can select three distinct settings on one branch.

## What did the comparison prove?

**Every pair of the 538 published records is decided.** These orbits represent 514 global layers when central inverses are identified. Keeping the selected members gives 517. Including both partners of each asymmetric record and keeping them separate gives 842. These are counts of layers represented in this sample. The entire box contains infinitely many more.

| Pair | What the proof uses |
|---|---|
| K25 and K29 | Equal winding counts. The cyclic order differs. |
| A01 and A04 | Matching order and symmetry. Different Jones polynomials. |
| A01 and `S08_CRLLLLLLLL` | Matching word and Jones polynomial. A single [crossing with the partner](../chua-partner/README.md) distinguishes them. |
| `S08_CRLLLLLLL` and `S08_CRLLLLRRL` | [Lifts to a cyclic cover](../chua-self/README.md) give residues 396659 and 520103. |
| E09 and E12 | Topological tests agree. An [isolating chart](../chua-join/BARRIERS.md) rules out a connection. |
| S03 and S05 | [Repeated flight sequences](../chua-symmetric/README.md) give different components. |
| A01 and `S08_CRLRRRRRRR` | The same certified orbit at the same parameters. |
| E06 and K4 | One can follow E06 to the inverted K4 at a different β by [strict continuation](../chua-join/README.md). |

| Comparison of distinct records | Separated | Same orbit at the same β | Connected across β | Undecided | Total |
|---|---:|---:|---:|---:|---:|
| Up to central inversion | 144,429 | 19 | 5 | 0 | 144,453 |
| Selected members | 144,432 | 17 | 4 | 0 | 144,453 |

The [337 asymmetric entries](../chua-partner/README.md) represent 328 layers up to inversion. Every one is separated from its own opposite, so counting both partners gives 656. The [201 symmetric entries](../chua-symmetric/README.md) give 186 layers. Symmetry is constant along a strict continuation. This yields $328+186=514$ and $656+186=842$. The 19 aliases and five paths are disjoint pairs, three of which need inversion. All 115 peak-search witnesses are distinct, even up to inversion.

The [CR extension](../chua-doubled/README.md) adds three asymmetric pairs with different outward words. With these additional records the [extended comparison](extended.json) gives **517 layers up to inversion, 520 for the selected members and 848 including every partner**. The table above keeps the original sample fixed for comparison.

### How to check the answer

Use [the comparison index](index.json) with [the code](../../research/chua_global/catalog.py). It combines the [original voltage words](../chua-separation/words.json), [432 verified Jones polynomials](../chua-extended-knots/README.md), partner crossings, lifted diagrams, [identities](ALIASES.md), paths and isolating charts. Comparing two inverse pairs requires using a consistent orientation for every test. Connections require a positive certificate. A regression test removes **all** Jones polynomials and lifted determinants and independently recovers the complete partition by the other methods.

For a new orbit the word, partner and lift tests remain general obstructions. If they agree, one may try to enclose a path or a separating sheet. Neither search is guaranteed to finish on every possible input. The [exact classification](CLASSIFICATION.md) and its [stopping conditions](../chua-stopping/DECISION.md) explain the distinction.

## How many windows on one scan?

Every one of the 541 records has a [certified classical window](SCAN.md). The 517 distinct intervals have **three strict containments**. At the [K38 setting](../chua-quartet/README.md) two pairs of cycles coexist. At another 24 settings two windows meet at a common neutral orbit. Neither open interval includes the shared endpoint.

For [129 symmetric layers](../chua-join/WIDTHS.md) and [251 further layers](../chua-classical/README.md), **exactly one** interval exists for every choice of the other three controls in the box. Throughout each of these 380 layers the peak and upward return counts are fixed. The [E09 example](../chua-global-width/README.md) shows why the one-window conclusion needs a proof for each family.

The historical `beta_slice` field in [comparison.json](comparison.json) retains the first 116 intervals as a regression test. The complete comparison of the represented windows is in [scan.json](scan.json).

## Reproduce the comparisons

Use Python 3.12 from the repository root. Start with one pair or recompute every comparison with the last command.

~~~sh
python research/chua_global/catalog.py K25 K29
python research/chua_global/catalog.py S08_CR K38
python research/chua_global/catalog.py --extended
python research/chua_global/catalog.py A01 A04 --phase-only
python research/chua_global/catalog.py E09 E12
python research/chua_global/catalog.py E06 K4
python research/chua_global/word.py LLRRLLRR
python research/chua_global/catalog.py
~~~

[Pair totals and window audit](comparison.json) · [Source](../../research/chua_global/catalog.py) · [Uncut flow example](CLASSIFICATION.md#5-what-was-executed) · [Contact estimates](../chua-contact/README.md) · [An excluded class of oscillations](../chua-alternation/README.md)
