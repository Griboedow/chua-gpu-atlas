# Find Chua circuit parameters for a desired orbit

Choose how many peaks you want, which knot to look for and how accurately you can set the circuit. The [interactive search](https://griboedow.github.io/research/chua-gpu-atlas/results/chua-design/README.html#design) returns settings, a starting point for the orbit solver and the evidence for each match.

## Try three designs

| Request | A matching setting | What is guaranteed |
|---|---|---|
| A T(2,5) knot, 25 peaks and 5 returns | A04 at β near 14.307689 | The attracting cycle keeps those properties for independent absolute errors up to 2.18 × 10⁻⁸ in each of four coordinates. |
| 55 peaks, 11 returns and a choice of knots | [Two critical words](../chua-word-prediction/pair-55.csv) | One gives an unknot and the other T(5,−11). The latter tolerates ±1.50 × 10⁻¹⁰ in each coordinate. |
| 75 peaks with limited precision | P75 at β near 14.30635 | Round the full β to 10 places after the decimal point with the other settings exact. For K75 even the closest binary64 number misses the window. |

**Use the full settings** in the [index](index.json) or the search. The rounded numbers in the table locate the examples only. The `rounded_beta` field gives a shorter decimal inside the β-only tolerance. It assumes the other parameters are exact. Each uses $\alpha=9$, $m_0=-8/7$, $m_1=-5/7$, $\gamma=0$. Count strict maxima of $x$ and upward crossings of $x=0$ over the least full period. A symmetric orbit coincides with its central inverse. Inverting an asymmetric orbit gives the mirror knot at the same parameters.

### What can I set in practice?

- **Joint tolerance** allows independent changes of α, β, m₀ and m₁ by at most the displayed amount, keeping γ zero. It is an absolute error in dimensionless parameters. Component tolerances must first be [converted to these coordinates](../../docs/chua-faq.md#circuit-parameters).
- **β alone** holds the other settings exact. For the peak-search witnesses and P75 a window proof also checks the peak and return counts. The search rounds the distance to the nearer enclosed edge down with a safety factor of 0.9999, then takes the larger of this bound and any separate [parameter certificate](../chua-robust/README.md). The other rows retain their independently certified tolerances. The joint and β-only tests apply separately.
- **Width** measures the whole interval between stability boundaries. A marker can sit close to one edge. The search ranks by the [interior estimate](../chua-width/README.md) when requested and displays a verified enclosure when available. Digits in the summary are rounded.
- **Decimal places** assume rounding to nearest, without extra error. At $d$ places the rounding error is at most $0.5\times10^{-d}$. A printed decimal, the floating-point number used by a program and a measured physical ratio can all differ.
- **Initial state** gives a numerical starting guess on $x=1$ or $x=-1$ at an outward switch. Reconstruct the orbit with the [solver](../../research/chua_layer_atlas/README.md). Local stability alone does not guarantee capture from a rounded state, a power-on state or any other prescribed initial condition.

### What happens if β drifts too far?

Decrease β through the lower edge of P75 and a pair of attracting asymmetric cycles appears locally. Both still have 75 peaks. At the lower edge of K75, period doubling produces an attracting 150-peak cycle and its inverted partner. [The calculation](../chua-contrast/README.md#what-is-born-at-the-lower-endpoint) predicts which event occurs and on which side. It gives no finite tolerance for those new cycles.

## What is in the index?

The 538 entries are **source records**. A card, a critical word and a peak-search witness may describe the same cycle, sometimes with a different phase or the opposite member selected. They are kept separate for replay. A shared β alone cannot identify a cycle.

**250 records have a certified width.** For 135 of them the index also gives both open-interval endpoints as `beta_lower` and `beta_upper`. These rows cover [129 global layers with a single β window](../chua-join/WIDTHS.md) and six [aliases](../chua-global/ALIASES.md). Use `window_chart` for the layer ID in the calculator. For example, the S03 and S05 cards use S08_CRLLR and S08_CRLRR respectively. Their verified classical widths are approximately 0.00000756925 and 0.0000487240.

These widths describe attraction of the continued orbit. A peak or return count can in principle change inside a window. Use the independent tolerances above for a design that requires all the listed properties.

| Source | Records | How to extend it |
|---|---:|---|
| [Illustrated cards](../../docs/chua-layer-cards.md) | 34 | Follow the chosen branch as parameters change. |
| [Critical words](../chua-word-prediction/README.md) | 389 | Supply a chart and symbolic itinerary. Lift it, verify closure and compare the knot. |
| [Peak search](../chua-peak-search/README.md) | 115 | Propose a switching sequence and check it. Each indexed count has a [verified window](../chua-width/README.md). |

All 34 illustrated records and all 389 word records have [parameter boxes](../chua-robust/README.md) and a certificate relating the exact orbit to a polygon. These 423 records have 404 distinct decimal β centers. For instance A04 and the word S08_CRLRRRLRLR display opposite members at the same center. Conventional knot names come from diagram analysis. A numerical diagram by itself has weaker evidence. A blank knot means unclassified. For [K75](../../research/chua_layer_atlas/FOX75.md) the exact determinant is 475 and a nonconstant Fox 5-colouring proves nontriviality. Those invariants do not uniquely identify a knot. The named-knot filter requires the polygon certificate and an assigned name.

[The minimum is three peaks](../chua-census/README.md) for a stable cycle on the classical segment $14\le\beta\le14.7$. An empty search at other counts or with a tolerance constraint generally says only that the index lacks a qualifying record. The largest certified radius in a list is a sufficient bound and may fall short of the optimum.

## Run locally

From the repository root, search the saved data with Python 3.12 and the standard library. Tolerances are compared as decimal numbers. The selected member is inverted automatically if its mirror matches the query.

```sh
python research/chua_layer_atlas/design.py --peaks 25 --knot 'T(2,5)' --joint 1e-8 --certified
python research/chua_layer_atlas/design.py --peaks 55 --returns 11 --source word --certified
python research/chua_layer_atlas/design.py --peaks 75 --order width
python research/chua_layer_atlas/design.py --record K75
python research/chua_layer_atlas/design.py --symmetry yes --beta-only 1e-8 --limit 3
```

The [word settings](words.json) are regenerated by [lifting addresses](../chua-width/README.md#reproduce-the-calculations). [Return counts](returns.json) come from independent fixed-parameter verification. The [index builder](../../research/chua_layer_atlas/design.py) checks the source counts and settings. After replaying the linked studies, compare its export with the saved index.

```sh
python research/chua_layer_atlas/design.py --export > /tmp/atlas-index.json
cmp /tmp/atlas-index.json results/chua-design/index.json
```

[Estimate parameters from a voltage CSV](../chua-signal/README.md) · [Compare families](../chua-genealogy/README.md) · [Atlas](../../README.md)
