# Two classical Chua windows from flight durations

Follow the attracting orbit at the printed setting of [E02 or E09](../chua-design/README.md) as $\beta$ varies. Keep $\gamma=0$, $\alpha=9$, $m_0=-8/7$ and $m_1=-5/7$. Both open stability intervals below are verified throughout, including separate enclosures of the limiting neutral orbits.

| Card | Lower $\beta$ | Upper $\beta$ | Width | Peaks | Full-period multiplier at the lower and upper limits |
|---|---:|---:|---:|---:|---|
| E02 | 14.181563421123 | 14.181598629873 | $3.52087509\times10^{-5}$ | 6 | $-1,\ +1$ |
| E09 | 14.427455448188 | 14.427566686655 | $1.11238467\times10^{-4}$ | 11 | $+1,\ +1$ |

The table is rounded. [Certified intervals](classical.json) record the actual bounds. Each width refers to continuation of a specific orbit along this one scan. Other attractors may coexist at the same settings. In particular the [E09 layer](../chua-global-width/README.md) has several windows on some other scans.

The fields `lower_sign` and `upper_sign` use the full period. The field `returns` counts upward crossings of $x=0$ in that period, one on E02 and three on E09. Both counts and the peak counts persist throughout the respective windows. With only $\beta$ changing, the certified intervals allow perturbations of at least $0.00001537$ on E02 and $0.000007056$ on E09 in either direction from the printed design centers.

## Why the whole window is covered

The [verifier](../../research/chua_last_cards/windows.py) uses the [flight-duration chart and bordered variation test](../chua-global-width/README.md#how-the-computer-assisted-proof-works). List the signs of successive outer visits, each followed by a central flight. Fix the duration $T$ of one central flight and solve for $\beta$, all flight durations and all section coordinates.

| Card | Outer signs | Closure $s$ | Flight defining $T$, counting from 1 | Range of $T$ | Cells |
|---|---|---:|---:|---|---:|
| E02 | $+,-,-,+$ | $+1$ | 8 | $[0.7750,0.7772]$ | 20 |
| E09 | $+,-,-,-,-$ | $-1$ | 6 | $[3.0335,3.0408]$ | 18 |

E02 uses a full return. Its design card selects the central inverse of the shooting seed, with the same stability and width by odd symmetry. E09 uses a half return followed by inversion. The full return then squares the two signed transverse multipliers.

1. Recompute the fixed-decimal sink by [interval shooting](../chua-separation/README.md#interval-and-integer-verification). Check the three signed seed coordinates, symmetry, peak count and upward zero crossings against the design record. The full validated vector, including $\beta$, lies inside a uniqueness box of the duration graph at its own $T$.
2. On each closed cell a weighted contraction proves existence and regularity of the graph. The endpoint solution of each cell lies inside the uniqueness box of the next. The [flight checks](../../research/chua_layer_atlas/flight_bounds.py) verify transverse first exits, distinct outward hits, primitivity and constant peak and return counts. The signed transverse determinant $D$ has $|D|<e^{-5}$ throughout.
3. For each sign $m=\pm1$ the remaining Schur margin is $M_m=1-m\operatorname{tr}P+D$ for the signed two-dimensional return derivative $P$. The bordered test excludes zeros or proves at most one simple zero with a check of both endpoint signs. In increasing $T$ there are exactly two events, first $M_+=0$ and then $M_-=0$. Both are independently enclosed with the neutral equation and identified inside their respective uniqueness boxes. The strict sink lies between them, proving strict stability throughout that open arc and loss of stability immediately outside it.
4. Along the regular duration graph, Cramer's rule expresses $\beta_T$ as a nonzero continuous factor times $\det(I-P)=M_+$. Indeed, deleting the duration row and $\beta$ column leaves the fixed-parameter matching derivative. Eliminating the flight times uses the nonzero normal speeds, and eliminating successive section variations leaves $I-P$. Thus $\beta$ is strictly monotone between the two events. Their disjoint $\beta$ enclosures show that it decreases with increasing $T$ in both examples. Subtracting these endpoint values gives the width.

## Replay

From the repository root with the [solver dependencies](../../research/chua_word_prediction/requirements.txt) installed and Python assertions enabled, run

~~~sh
export OPENBLAS_NUM_THREADS=1
g++ -std=c++17 -O3 -fPIC -shared research/chua_peak_search/count.cpp -o research/chua_peak_search/count.so
python research/chua_layer_atlas/seeds.py >/tmp/chua-roots.json
python research/chua_last_cards/windows.py --roots /tmp/chua-roots.json >/tmp/last-cards.json
diff -u results/chua-last-cards/classical.json /tmp/last-cards.json
~~~
