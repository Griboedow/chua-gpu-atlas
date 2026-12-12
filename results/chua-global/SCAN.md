# Which Chua cycles attract at a given β?

Set $\alpha=9$, $m_0=-8/7$, $m_1=-5/7$, $\gamma=0$. Enter the exact decimal below in the [β lookup](https://griboedow.github.io/research/chua-gpu-atlas/results/chua-global-width/README.html?beta=14.31101908580433116096602669590494#scan).

$$
\beta=14.31101908580433116096602669590494
$$

At least **four periodic cycles attract at once**. On one pair, $x$ has five maxima per least period. On the other it has 38. The members of each pair differ by central inversion. The [four-cycle certificate](../chua-quartet/README.md) also allows simultaneous errors of $3\times10^{-36}$ in each of the four controls. No binary64 value of β lies in the K38 interval.

[Look up a window](https://griboedow.github.io/research/chua-gpu-atlas/results/chua-global-width/README.html#windows) · [Compare layers](README.md) · [Audit data](scan.json) · [Design settings](../chua-design/index.json)

## Three settings with coexistence

Each inner interval lies strictly inside the outer one. This is the complete list of overlaps **among the 517 represented windows**, counting an inverted pair once. The last column counts individual cycles guaranteed at this setting. The number of additional attractors is unrestricted by this calculation.

| Inner | Outer | Exact β | Peaks per cycle | Guaranteed cycles |
|---|---|---|---|---:|
| K38 | S08_CR | `14.31101908580433116096602669590494` | 38, 38, 5, 5 | 4 |
| K21 | S08 | `14.32738112271917208` | 21, 21, 5 | 3 |
| K61 | S11, also K5 | `14.355990886432183975541551116` | 61, 5 | 2 |

The first pair is easy to miss. The inner interval is only about $1.46448\times10^{-33}$ wide. The whole outer interval is about $0.00693133$ wide. Every setting in the first gives four attracting orbits regardless of how differently the basins are distributed.

## What was counted?

A window follows the continued primitive strict sink through the specified marker along this line. Changing phase leaves the cycle unchanged. We identify the two members exchanged by central inversion when counting windows. At a neutral endpoint the branch ceases to be a strict sink. Another interval of the same global layer, reached by changing several parameters, need not be visible to this continuation.

| Sample | Records | Global layers up to inversion | Layers with both members counted | Unordered window pairs | Positive gap | Shared end | Strict nesting |
|---|---:|---:|---:|---:|---:|---:|---:|
| Original designs | 538 | 514 | 842 | 131,841 | 131,821 | 18 | 2 |
| With intermediate CR orbits | 541 | 517 | 848 | 133,386 | 133,359 | 24 | 3 |

The [classification](README.md) identifies 19 pairs by equality at the same parameters and five more by verified paths at distinct β. All five paths remain on the classical line. By uniqueness of strict continuation their endpoints share one maximal interval, allowing for inversion. Thus all 24 identifications also apply on this scan. Distinct global layers cannot merge on the scan. The [three additional pairs](../chua-doubled/README.md) carry new asymmetric outward words. Their [marked crossings](../chua-doubled/partners.json) also separate the two members of each pair. The [extended comparison](extended.json) now covers all 146,070 record pairs.

### Where do the endpoints come from?

| Calculation | Result |
|---|---|
| [Nine short charts](../chua-join/WIDTHS.md) and [120 repeated words](../chua-symmetric/INTERVAL.md) | One interval per layer at every admissible triple of other controls. |
| [251 additional charts](../chua-classical/README.md) | The same conclusion for 21 symmetric layers and 230 asymmetric pairs. |
| [E02 and E09](../chua-last-cards/README.md) | Both endpoints of the classical interval through each marker. |
| [Peak search](../chua-width/README.md) and [P75](../chua-contrast/README.md) | A regular signed spectral coordinate with validated first exits and end conditions. |
| [Doubled itineraries](../chua-doubled/README.md) | 21 original and three additional windows, using squared amplitude to continue to the parent. |

Some rows verify the same branch independently. The [index builder](../../research/chua_layer_atlas/window_index.py) checks that the enclosures and counts agree. On 380 represented layers the entire four-parameter result gives a single interval at each admissible triple. Here $h_i=\alpha(1+m_i)$, $9\le\alpha\le9.015$, $-1.30\le h_0\le-1.27$, $2.57\le h_1\le2.58$. A [separate check of extrema and returns](../chua-classical/global-counts.json) proves that both counts are fixed throughout those 380 layers. The other widths concern the classical scan. [E09](../chua-global-width/README.md) illustrates the danger of extending a one-window claim to another scan.

### How are near coincidences decided?

Order the lower endpoints by disjoint enclosures. For each pair test strict separation or strict inclusion by outward bounds. The remaining 24 pairs have a common boundary. This last assertion uses [identification of the limiting orbits](../chua-doubled/adjacency.json) and [the six extra connections](../chua-doubled/intermediate-links.json). Mere overlap of two enclosures would leave the order undecided. A shared neutral setting belongs to neither open interval.

The nested pairs have disjoint sets of indices and every other pair has disjoint interiors. Add the widths once, omitting each inner member, to obtain a union length of about **0.03892356686927** in β. Divide by $0.7$ to get about **5.56%** of this scan. That fraction is a lower bound for periodic attraction on the scan. It says nothing about basin volume. Summing only the inner widths gives the length admitting two represented windows, approximately $9.70391\times10^{-18}$. The [interval sums](scan.json) use the full width enclosures before display rounding.

## How many decimal places are necessary?

If $l\le\beta_-\le L<h\le\beta_+\le H$, then $(L,h)$ is certainly inside the window and $(l,H)$ contains it. For each integer $d\ge0$ the first candidate on the $10^{-d}$ grid strictly above $L$ is

$$
b_d=10^{-d}\big(\lfloor 10^d L\rfloor+1\big).
$$

Accept when $b_d<h$. For every smaller $d$ the same test using $l,H$ must fail. This certifies the minimum number of decimal places for **some** setting. It differs from rounding a particular marker. S08 accepts `14.32`, while the K137 interval is about $1.3913\times10^{-99}$ wide and requires 99 decimal places. For 94 windows the first binary64 value strictly above $l$ is already at or beyond $H$. For all others a binary64 value lies in $(L,h)$.

A separate choice maximizes tolerance to β drift. The supremum symmetric radius is half the width, by centering the interval. For each reported center $c$ we verify $L<c-r<c+r<h$ and $2r>0.999999\,W_{\rm upper}$. The closed tolerance interval is therefore safe and its radius exceeds 99.9999% of the supremum. This assumes the other controls are exact. The state supplied with a design belongs to its original marker and must be continued to a new setting.

## How good was the prediction?

The [three-point calculation](../chua-width/README.md) predicted widths from the interior of all **538 original records**. Its largest relative error against the now enclosed widths is below $5.026\times10^{-6}$, on S08. For $0<w\le W\le W^+$ and prediction $f>0$ the audit bounds the error by $\max(f/w-1,(W^+-f)/W^+)$. Predictions repeated under different identifiers count as records. This finite check gives no error guarantee for an untested branch. A [uniform prediction with a proved error bound](../chua-finite-width/README.md) is available for one infinite family.

## Predict one layer

[One command](../../research/chua_layer_atlas/predict_layer.py) accepts any of the 541 IDs. It gives the outward word, peak and return counts, symmetry, [an exact diagram and two knot invariants](../chua-peak-knots/README.md), both stability boundaries, width, limiting signs and decimal settings. The classical query needs only the Python standard library.

~~~sh
python research/chua_layer_atlas/predict_layer.py E09 S08_CR K38 K137
~~~

For the 380 layers with `full_box`, recompute at other controls using the CPU verification dependencies. Put the verified [short-chart seeds](../chua-join/WIDTHS.md) in `chua-roots.json`, [repeated charts](../chua-symmetric/INTERVAL.md) in `symfinal/` and [remaining charts](../chua-classical/README.md) in `clproof/` and `classline/` under one directory. Only the relevant files are read. Use the same binary files that passed the interval checks. The command below uses the example replay paths. The three numbers are α, $h_0$, $h_1$ in that order.

~~~sh
python research/chua_layer_atlas/predict_layer.py E12 S03 S11 E05_CRLL --controls 9.015 -1.30 2.58 --cache /tmp --decay
~~~

The optional `decay` fields quantify how attraction weakens at each edge. At the displayed corner E12 has width about 0.00016539136. Its classical width is about 0.000157535. Named knots retain the evidence of their source. A strict primitive continuation is an isotopy, so changing controls within a layer preserves knot type. The program fails explicitly if the requested calculation lacks a certificate or the interval tests cannot resolve it.

## How much must I retune?

For **all 380 layers with a complete control chart**, the following two settings require different values of β. Even the closest two admissible values for the same layer must be more than **0.03913** apart.

| Setting | α | $h_0$ | $h_1$ | S08 window, rounded |
|---|---:|---:|---:|---|
| Classical | 9 | $-9/7$ | $18/7$ | $(14.31727501,14.33065197)$ |
| Second setting | 9.015 | −1.30 | 2.58 | $(14.36978198,14.38272903)$ |

For every layer subtract the upper enclosure of the first window's right endpoint from the lower enclosure of the second window's left endpoint. The [smallest lower bound](../chua-classical/corner.json) occurs on S08, about 0.03913001275. Each chart gives exactly one interval at each setting. Thus no fixed β keeps any *one of these layers* attracting for every allowed triple. The [380 endpoint calculations](../../research/chua_layer_atlas/corner.py) use the same verified charts as the individual predictions.

### A formula for any control tolerance

Suppose one layer has a single interval $(l(u),r(u))$ for every triple $u=(\alpha,h_0,h_1)$ in a nonempty compact set $C$, with both boundaries continuous. The β width that tolerates **every** triple in $C$ without retuning is

$$
W_{\rm common}(C)=\max\left(0,\min_{u\in C}r(u)-\max_{u\in C}l(u)\right).
$$

Both extrema are attained. The common interval is exactly the intersection of the open windows. If the width is positive, center β halfway between the two extremal boundaries. Any symmetric closed error radius below half this width works. If β can be chosen separately for each triple, the worst available width is instead $\min_{u\in C}(r(u)-l(u))$. For the entire admissible box the common width vanishes on all 380 layers, while this second quantity is strictly positive by compactness.

For a smaller control box one can bound the two extrema by covering it with subboxes, enclosing each endpoint over a subbox and also evaluating the endpoints at interior sample points. Refinement converges when the endpoint enclosures shrink uniformly. The regular analytic endpoint charts permit local interval Newton boxes by the implicit function theorem, with a finite cover on compact control sets. Sampling just the corners of a box can prove a common interval empty, as above. It cannot generally certify that one exists.

To regenerate the second setting after preparing the replay files, run

~~~sh
python research/chua_layer_atlas/corner.py --cache /tmp --jobs 4 > /tmp/corner.json
cmp /tmp/corner.json results/chua-classical/corner.json
~~~

## Replay

The following commands require Python 3.12 and the standard library. They rebuild the comparison and audit from the published certificates. The linked studies give the more expensive interval calculations.

~~~sh
python research/chua_global/catalog.py --extended | diff -u results/chua-global/extended.json -
python research/chua_layer_atlas/scan.py --beta 14.31101908580433116096602669590494
python research/chua_layer_atlas/scan.py
python research/chua_layer_atlas/design.py --record K137
~~~

The [query](../../research/chua_layer_atlas/scan.py) returns confirmed matches and a separate list of uncertain endpoint comparisons. An empty match list is inconclusive about cycles outside the sample. The [infinite family](../chua-infinite-components/README.md) already guarantees infinitely many more layers.
