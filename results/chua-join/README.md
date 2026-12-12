# Which records can we join by a path of attracting cycles?

A layer is a connected component of [primitive strict sinks](../chua-global/README.md) with phase forgotten. A proof that two settings belong to a layer must identify the cycles at both ends and keep the path inside that component. Here we give two such checks. One resolves extremely close settings in the [design table](../chua-design/index.json). The other follows the E09 family up to two neutral boundary points.

[Widths for any control triple](WIDTHS.md) · [Separations on the full four-parameter box](BARRIERS.md) · [Global classification](../chua-global/README.md)

## Close decimal settings

Four pairs of distinct decimal β settings belong to the same component. In the fifth pair one must apply central inversion to the second orbit.

| Start | Destination on the same component | Phase shift of second shooting list, in flights |
|---|---|---:|
| E05 | K7 | 0 |
| E06 | inverted K4 | 0 |
| E07 | K6 | 0 |
| S11 | K5 | 0 |
| S11_CRLR | K10 | 6 |

In particular E06 and K4 themselves have different [separatrix words](../chua-separation/README.md), LLLL and RRRR. The signs in [paths.json](paths.json) apply to the stored design representatives. The table covers every pair with $0<|\beta_1-\beta_2|<10^{-35}$, using rational comparisons. The [exact aliases](../chua-global/ALIASES.md) are a separate question.

### Why the short paths work

Keep $\alpha=9$, $m_0=-8/7$, $m_1=-5/7$ and $\gamma=0$. Vary $\beta$ over the line segment joining the two exact decimals. The [verifier](../../research/chua_join/nearby.py) reconstructs the independently certified cycles of [words.py](../../research/chua_separation/words.py), checking the sign of each stored starting triple. It then builds a single box of section coordinates for the whole interval $|\beta-\beta_1|\le10^{-35}$. Its radius in every coordinate is $r=10^{-22}$.

Write $F$ for the residual matching the two free coordinates at each successive first hit, with the appropriate sign at the closing seam. The [interval flight checks](../../research/chua_word_prediction/enclose.py) prove first exit and transversality. Using the fixed center $p$, an approximate inverse $C$ and the enclosed state derivative $J$, they give

$$
\lVert C F(p,\beta)\rVert_\infty/r+\lVert I-CJ\rVert_\infty < 2.37\times10^{-10}
$$

uniformly over each box. The fixed point of $u\mapsto u-CF(u,\beta)$ exists, is unique there and depends continuously on β. All outward hits and their inversions are separated as required for the least period. The signed return with trace $\tau$ and determinant $D$ satisfies $1\pm\tau+D>0$ and $D<1$. In the symmetric case the full derivative is the square of the signed half return. The entire path therefore consists of primitive sinks.

At each end the independent enclosure of **every** section hit lies strictly inside the common box after the listed cyclic shift. The verifier matches regions, section planes and closing signs, so first-exit uniqueness identifies the flight maps. The common fixed point is exactly the endpoint orbit by uniqueness. Merely comparing the printed β values would miss both the phase shift and the inversion.

## Which component opens the overlap and the gap?

Both [width onsets](../chua-global-width/README.md#predicting-the-opening-of-an-overlap-or-gap) lie on the boundary of the **same E09 component**. This identifies the component to which the local $\Delta^{3/2}$ overlap and $\Delta^{1/2}$ gap laws apply. The neutral endpoints themselves lie outside the strict sinks.

Use the duration $T$ of flight six and the parameter $a$ of the [E09 scan](../chua-global-width/README.md). Follow the straight segments in $(a,T)$ below, up to the exact enclosed targets. β is determined by the shooting equations along each segment.

| Margin reaching zero | Start $(a,T)$ | Target $(a_*,T_*)$, rounded |
|---|---|---|
| $M_+$ | (0.70, 3.060) | (0.721360512683, 3.061551941521) |
| $M_-$ | (0.70, 3.020) | (0.726774094406, 3.019592630114) |

Both starts are certified anchors on the single stable window at $a=0.70$, [connected to E09](../chua-global-width/README.md#why-these-windows-belong-to-the-same-component). The [path verifier](../../research/chua_join/onsets.py) recomputes these anchors and the full interval witnesses for both onsets. Parametrize each segment by $s$ from 0 to 1. On the first 160 cells with nodes $s_j=1-(5/6)^j$ use the same [stable lift test](../../research/chua_layer_atlas/width_connect.py) as for the nine windows. Each cell has a unique continuous solution in its box at each parameter, the independently enclosed shared nodes match, and neither unit-multiplier matrix can become singular. Throughout the path the first exits, primitive period, 11 peaks and three upward crossings are verified.

### The terminal cell

A uniform strict margin is impossible on the final closed cell. Instead, enclose the entire remaining lift by contracting the modal matching equations with the duration row. The [bounds](onsets.json) are below 0.251. The box contains the preceding node enclosure and the onset witness in its interior. With $X$ collecting section coordinates, times and β, solve for a possible neutral point in $(X,a)$ using

$$
F_{\rm raw}(X,a)=0,\qquad M_m(X,a)=0,\qquad t_5-T_*-k(a-a_*)=0,
$$

where $k$ is the segment slope and $t_5$ uses zero-based indexing. For the entire box, the interval Jacobian $W$ of this square system satisfies $\lVert I-CW\rVert_\infty<0.005$ using the midpoint inverse $C$. Two zeros would contradict this bound by integrating the Jacobian on the line between them. The [onset witness](../../research/chua_layer_atlas/width_onset.py) supplies one such zero, exactly at the target. The opposite margin $2(1+D)-M_m$ stays positive and $|D|<1$. Thus every point before the target remains a strict sink.

Close to either onset, $M_a<0$ and the other margins are positive. The implicit function theorem makes the stable side of that boundary locally connected in the duration chart. Hence both nearby stable sides observed on a split scan attach to this same component. This conclusion is local to the certified chart and makes no census claim for other cycles at those circuit settings.

## Replay

From the repository root, follow the [solver setup](../chua-separation/README.md#replay) through generation of `/tmp/chua-roots.json`. Keep assertions enabled.

~~~sh
python research/chua_join/nearby.py --roots /tmp/chua-roots.json >/tmp/nearby.json
diff -u results/chua-join/paths.json /tmp/nearby.json
python research/chua_join/onsets.py >/tmp/join-onsets.json
diff -u results/chua-join/onsets.json /tmp/join-onsets.json
~~~

Replay the [width checks](../chua-global-width/README.md#reproduce) for the anchors, their connections to E09 and the two asymptotic laws.
