# Global layers of attracting periodic orbits in Chua’s circuit

Can you change one cycle into another while it keeps attracting? The [comparison tool](https://griboedow.github.io/research/chua-gpu-atlas/results/chua-global/README.html#global) checks 538 published records. Try K25 and K29. Both wind 14 times around each outer equilibrium in the voltage plane. The order of the turns proves they belong to different layers.

[How to classify a layer](CLASSIFICATION.md) · [Width along a branch](../chua-global-width/README.md) · [Width directly from the flow](COUNTING.md) · [Find circuit settings](../chua-design/README.md) · [Read the equations](../../docs/chua-faq.md#circuit-parameters)

## The classification in three steps

1. **Count outward passages.** On the classical scan, mark every crossing of $x=1.5$ going up and $x=-1.5$ going down. Write R or L respectively, for one least period. The start of the list is arbitrary. [This voltage code equals the topological linking word](../chua-infinite-components/WORD.md) throughout the box. The length $J$ and cyclic list survive continuous changes of the circuit, even when peaks appear or diode contacts disappear.
2. **Use a finite search domain.** For any fixed $J$ the entire layer satisfies $T<64J$ for the least period, at most $2J$ changes of affine region and $J\le K<34J$ voltage maxima. These [bounds](../chua-rotation/README.md) hold on the entire parameter box below. For K25 and K29 the common value $J=28$ bounds both entire layers by $T<1792$.
3. **Separate or connect.** Different cyclic orders imply different layers. Other distinctions include symmetry and the [knot of the orbit](../chua-separation/README.md). For an exact classification refine $J$ by a component of the [finite graph at that count](CLASSIFICATION.md). Graphs obtained with interval bounds eventually give this same partition at each fixed $J$. A chain of certified continuations proves a connection immediately. We do not know a general stopping test for the last refinement.

A **global layer** counts a connected family of parameter values *together with* a primitive attracting cycle, up to time shift. Both transverse multipliers must have modulus below one. The plots in the original numerical atlas sample projections of such families. At a single setting several cycles can coexist, even [two belonging to one layer](../chua-global-width/README.md).

The results use the three-segment lossless circuit, $\gamma=0$, with $h_i=\alpha(1+m_i)$ and

$$
9\le\alpha\le9.015,\qquad14\le\beta\le14.7,\qquad
-1.30\le h_0\le-1.27,\qquad 2.57\le h_1\le2.58.
$$

Off the classical scan the moving levels are $x=\pm(1-h_0/h_1)$. A path leaving this box is outside the classification. Central inversion means replacing $(x,y,z)$ by $(-x,-y,-z)$ throughout a cycle. The tool can group these partners or track the selected members separately.

## How many layers are there?

**Countably infinitely many.** [The proof](../chua-infinite-components/README.md) gives infinitely many even after identifying inverse partners. At suitable settings infinitely many distinct layers occur together. Each fixed $J$ contributes only finitely many layers. The original catalogue is a sample.

There is an explicit prediction for a sequence near $\beta_*\approx14.30635909996146$ with $\alpha=9$, $m_0=-8/7$, $m_1=-5/7$. For every sufficiently large integer $N$ there are two inverse partners with $N$ upward zero crossings, $5N$ peaks and $J=4N$. For odd $N$ there is also a symmetric orbit at other settings. Their cyclic order is $(LLRR)^N$. Even these matching lists and counts leave room for an exponentially large difference in widths.

**How quickly must the atlas grow?** Let $L(q)$ count global layers up to inversion with $J\le q$. Each is counted only once. The graph theorem makes $L(q)$ finite. The explicit sequence gives at least one layer per sufficiently large $N\le q/4$ and a second one for odd $N$, separated by symmetry. Thus

$$
\liminf_{q\to\infty}\frac{L(q)}{q}\ \ge\ \frac{3}{8}.
$$

Similarly the number of global layers containing at least one orbit with at most $k$ peaks is finite since $J\le K$. Its lower asymptotic ratio to $k$ is at least $3/10$, by taking $N\le k/5$. These are lower bounds. Other sequences can contribute more.

For a cycle making one excursion near the certified homoclinic connection let $\beta_p$ be any point of its window and $p$ its signed period. The [width law](../chua-infinite-components/SCALING.md) is

$$
W_p\sim Q(\beta_p-\beta_*)^2,\qquad 56.53<Q<57.88 .
$$

This is a limiting coefficient. It is not a finite-period error bar. For a different family use the [general formula and overlap calculation](../chua-global-width/README.md). A [verified grazing](../chua-grazing-example/README.md) shows why even a fixed multiplier can select three distinct settings on one branch.

## What did the comparison prove?

| Pair | What the data show |
|---|---|
| K25 and K29 | Equal winding counts. The cyclic order differs. |
| A01 and A04 | Matching order and symmetry. Different Jones polynomials prove separation. |
| P75 and K75 | Equal peak count. Different symmetry and a [width ratio of about $6.69\times10^{49}$](../chua-contrast/README.md). |
| K5 and K61 | The entire K61 β window lies inside the K5 window. These are different layers. |
| A01 and S08_CRLRRRRRRR | The very same certified orbit at the same parameters. |
| E09 and E12 | The tested invariants agree. Their connection remains undecided by these tests. |

Across the published sample there are **at least 193 global layers up to inversion**. Counting partners separately and including the inverse images gives at least 283. All 115 peak-search witnesses are pairwise separated even up to inversion. These are lower bounds from [finite invariants](../chua-separation/README.md).

| Comparison of distinct records | Separated | Same orbit including permitted identifications | Undecided | Total |
|---|---:|---:|---:|---:|
| Up to central inversion | 138,811 | 19 | 5,623 | 144,453 |
| Selected members | 138,819 | 17 | 5,617 | 144,453 |

The [duplicate check](ALIASES.md) uses complete shooting data. Agreement of computed invariants alone never triggers an equality claim. A missing knot calculation provides no evidence either way. The comparison uses the [stored invariants](../chua-separation/words.json) and [duplicate table](aliases.json). A continuation proof can settle pairs beyond these tests.

## How many windows on one scan?

Take the [115 verified windows](../chua-width/README.md) and [P75](../chua-contrast/README.md) on the classical β scan. Each strict branch is an interval with certified neutral endpoints. Comparing the endpoint enclosures as rationals shows that of the 6,670 unordered pairs exactly one overlaps, by strict containment of K61 in K5. Since these two are globally separated, the sample represents 116 different scan branches up to inversion. Counting distinct inverse partners gives 193 scan branches. The numerical coincidence with the global lower bound above has no counting significance.

## Reproduce the comparisons

Use Python 3.12 from the repository root. Start with one pair or recompute every comparison with the last command.

~~~sh
python research/chua_global/catalog.py K25 K29
python research/chua_global/catalog.py A01 A04 --phase-only
python research/chua_global/catalog.py E09 E12
python research/chua_global/catalog.py
~~~

[Pair totals and window audit](comparison.json) · [Source](../../research/chua_global/catalog.py) · [Uncut flow example](CLASSIFICATION.md#5-what-was-executed) · [Contact estimates](../chua-contact/README.md) · [An excluded class of oscillations](../chua-alternation/README.md)
