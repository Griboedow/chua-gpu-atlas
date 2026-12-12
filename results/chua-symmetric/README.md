# All 201 symmetric Chua records, classified

The symmetric entries represent **186 different global layers** in the [four-parameter box](../chua-global/README.md). Every pair has a proof of connection or separation. This includes paths that might change the peak count or leave the classical parameter line.

[Compare S03 and S05](https://griboedow.github.io/research/chua-gpu-atlas/results/chua-global/README.html?a=S03&b=S05#global) · [Proof of isolation](../chua-join/BARRIERS.md) · [Polynomial enclosures](INTERVAL.md) · [Chart certificates](barriers.json) · [Asymmetric records](../chua-partner/README.md)

## Why matching knots leave a question

S03 and S05 are symmetric 25-peak cycles. Both trace the word $(LLRR)^5$. Even the [lifted color test](../chua-self/README.md) agrees. Their settings on one scan differ. Could the cycles still be joined by changing the other circuit parameters?

The key is to follow an entire **sheet of periodic solutions** beyond both ends of a stable window. Vary three of the circuit parameters over their full ranges. Use one flight duration as the fourth coordinate and solve for $\beta$. A thin window may travel a long way in $\beta$ as the slopes change. The duration chart follows that motion.

For the sheet through S03 we enclose all four coordinates. We verify the flight equations and the first switching time on every piece. The two terminal duration faces are unstable. All three other coordinate intervals reach the walls of the parameter box. A strict continuation from the marker must stay on this sheet. Crossing an internal grid face keeps the same solution by uniqueness and gluing. A limit that is still a primitive strict sink lies in the compact graph, with its period retained. At an interior strict point the flight equations and fixed-parameter return are regular, so other nearby strict roots also lie on this graph. This is the [open and closed argument](../chua-join/BARRIERS.md#an-isolating-chart).

Test every possible cyclic start of the second orbit in this graph. For S03 and S05 the check uses their respective aliases `S08_CRLLR` and `S08_CRLRR`. The graph through the first excludes the second. An isolated graph can contain several connected components of strict sinks. The exclusion works without counting those components.

## Count the pairs

The 201 records have 20,100 unordered pairs. Different [voltage words](../chua-infinite-components/WORD.md) settle 18,771 of them. A symmetric orbit is its own opposite up to phase.

| Proof within a common word | Pairs |
|---|---:|
| [Identical orbit](../chua-global/ALIASES.md) | 13 |
| [Same layer at two distinct β values](../chua-join/README.md) | 2 |
| [Nine isolating charts](../chua-join/BARRIERS.md) | 19 |
| [Repeated itineraries](../chua-join/BARRIERS.md#repeated-itineraries), including transfer along aliases | 1,295 |
| **Total** | **1,329** |

The 15 positive pairs are disjoint, giving $201-15=186$. The count is independent of knot identification. The 120 repeated charts give 1,294 distinct unordered exclusions directly, including exclusions against the card aliases. Transferring along both identities adds the pair S03 and S05. This proof uses neither an extrapolation from low periods nor a decision oracle for analytic sets.

## A complete width formula on 120 layers

Each of the 120 repeated charts has a [single stability window on every β scan](INTERVAL.md#one-stability-window-on-every-fiber) across the box. This is stronger than isolation. With one flight time $T$ as coordinate, let $g_+=d\beta/dT$ from the bordered solve. Find the two neutral durations $T_-$ and $T_+$ for signed multipliers $-1$ and $+1$. The full width is

$$
W=\beta(T_+)-\beta(T_-)=\left|\int_{T_-}^{T_+}g_+(T)\,dT\right|.
$$

The upper end is a quadratic fold. As β approaches that end, the deficit of the dominant full-period multiplier from one decays as the square root of the distance. At the lower end it decays linearly. [Derivation](INTERVAL.md#different-approaches-to-the-two-ends) · [Classical endpoints](classical.json) · [Derivative checks](widths.json) · [Nine other layers](../chua-join/WIDTHS.md)

## Replay the repeated itineraries

Follow the [setup for generating the roots](../chua-separation/README.md#replay) through `/tmp/chua-roots.json`. Use fresh temporary directories and keep Python and C++ assertions enabled. From the repository root run

~~~sh
export OPENBLAS_NUM_THREADS=1
python research/chua_symmetric/seeds.py /tmp/symseeds --jobs 4
g++ -std=c++17 -O3 -ffp-contract=off research/chua_symmetric/boxes.cpp -o /tmp/bxr
python research/chua_symmetric/boxes.py /tmp/bxr /tmp/symseeds /tmp/symfinal --jobs 4 --widths /tmp/windows-120.json
diff results/chua-symmetric/widths.json /tmp/windows-120.json
python research/chua_join/repetitions.py /tmp/symfinal --roots /tmp/chua-roots.json --jobs 4 > /tmp/repetitions.json
diff results/chua-symmetric/barriers.json /tmp/repetitions.json
python research/chua_join/repeated_window_at.py /tmp/symfinal --jobs 4 > /tmp/edges-120.json
diff results/chua-symmetric/classical.json /tmp/edges-120.json
python research/chua_join/repeated_window_at.py /tmp/symfinal --id S08_CRLLL --controls 9.015 -1.30 2.58
python -m unittest discover -s research/chua_global
~~~

[Starting values](../../research/chua_symmetric/seeds.py) come from numerical solves at the center and corners. If successive estimates of the signed spacing of the two neutral durations change sign or jump by a factor of four, the solver tries shorter parameter steps. Only the subsequent [interval verification](INTERVAL.md) and [physical checks](../../research/chua_join/repetitions.py) establish the result. The first stage alone cannot certify stability, admissibility or membership of the printed marker.

The published run covers 120 charts with 1,120 four-dimensional cells and 1,088 terminal face cells. It checks 3,859 joins and 776,147 time subintervals for first exits. Different starting guesses or arithmetic environments may change the mesh and diagnostic ratios. The checks must all pass, including the same marker exclusions. The [pair audit](../../research/chua_global/catalog.py) also uses the [nine shorter charts](../chua-join/barriers.json), [aliases](../chua-global/aliases.json) and [paths](../chua-join/paths.json).
