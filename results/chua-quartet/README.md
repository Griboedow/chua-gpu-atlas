# Four attracting cycles at one Chua setting

The lossless three-segment circuit has **at least four distinct attracting periodic orbits** at every fixed setting in the closed box below. Two have five voltage peaks per period. The other two have 38. Within each pair, reversing all three state coordinates exchanges the two cycles.

[Interval certificate](coexistence.json) · [Verification code](../../research/chua_quartet/verify.py) · [The five-peak branch](../chua-doubled/README.md) · [The 38-peak branch](../chua-width/README.md)

## Settings and observations

Use the exact decimal

$$
\beta_* = 14.31101908580433116096602669590494 .
$$

Set $\gamma=0$. Each of the other four parameters may vary independently and simultaneously, subject to

$$
\boxed{
\max\!\left(
|\alpha-9|,\ |\beta-\beta_*|,\
|m_0+8/7|,\ |m_1+5/7|
\right) \le 3\times10^{-36}.
}
$$

The local proof covers the entire box. Its half with $\alpha\ge9$ lies in the [global atlas domain](../chua-global/README.md). The bound is sufficient and can be very conservative.

| Branch | Cycles | Peaks of $x$ | Upward crossings of $x=0$ | Least period at center, rounded |
|---|---:|---:|---:|---:|
| `S08_CR` | 2 | 5 | 1 | 10.82891653 |
| K38 | 2 | 38 | 8 | 97.27937803 |

Counts are per least period on the whole box. At the center, [the certificate](coexistence.json) gives an enclosure `center_switch_xyz` of an outward switching point for each branch. Negating the triple gives a point on the other cycle of that pair. The proof gives no basin size and allows further attractors.

**Keep the digits.** On the classical line the [entire K38 window](../chua-width/verified.json) lies inside the [`S08_CR` window](../chua-doubled/intermediate.json). Its width is only about $1.46448\times10^{-33}$. Both endpoints lie strictly between $8056387527765055/2^{49}$ and $8056387527765056/2^{49}$, adjacent binary64 numbers. Thus rounding the setting to a machine double misses this particular K38 window. The calculation concerns the ideal dimensionless equations.

## Why these are four different cycles

1. **Check the exact center.** Starting values come from the critical-word solver and the peak-search record. For `S08_CR` a preliminary Newton solve moves the guess to $\beta_*$. [Interval shooting](../../research/chua_word_prediction/enclose.py) checks both roots independently at $\beta_*$ with section radius $10^{-52}$ and $\beta$ radius $10^{-100}$. All first exits, strict Schur inequalities and counts are checked. Distinct outward switch points, including comparison against every inverted point, exclude both earlier closure and inversion symmetry.

2. **Identify the branches.** Revalidate the original [`S08_CR`](../chua-doubled/partners.json) and [K38](../chua-design/index.json) orbits at their own printed settings. For `S08_CR` use the [duration method](../chua-global-width/README.md#how-the-computer-assisted-proof-works) with direct closure and the eighth flight as coordinate. Six consecutive closed cells join the original solution to the new center. Each join lies inside both uniqueness boxes. Every cell excludes both neutral multipliers and has negative integrated divergence. For K38 a single [normalized trace cell](../chua-contrast/README.md#why-this-proves-a-window) covers $-1\le q\le 1$. Both validated shooting vectors, including $\beta$, lie in its uniqueness box. Both satisfy the strict stability inequalities, so their own values of $q$ lie in $(-1,1)$. The interval between those values connects them through strict sinks.

3. **Vary all four controls.** Use the [quadratic remainder and two seam tests](../chua-robust/README.md#why-the-whole-box-works) with the two newly validated center solutions as anchors. For every parameter in the box a weighted contraction proves a unique nearby root in each shooting neighborhood. The direct and sign-reversed closing variation systems are invertible, excluding the transverse multipliers $+1$ and $-1$. Negative integrated divergence keeps the determinant below one. Since the center is strictly attracting, continuity preserves all Schur inequalities. The verifier repeats the first-exit, distinctness and counting tests on the entire parameter box.

4. **Count the partners.** The field is odd. Each orbit and its distinct negative are strict sinks with the same period. The two verified period ranges are disjoint, so the pairs cannot share a cycle. The counts also distinguish the two pairs. Only a lower bound follows.

## Replay

From the repository root with Python assertions enabled, run

~~~sh
python -m pip install -r research/chua_word_prediction/requirements.txt
export OPENBLAS_NUM_THREADS=1
g++ -std=c++17 -O3 -fPIC -shared research/chua_peak_search/count.cpp -o research/chua_peak_search/count.so
python research/chua_quartet/verify.py >/tmp/chua-quartet.json
diff -u results/chua-quartet/coexistence.json /tmp/chua-quartet.json
~~~

The coexistence proof recomputes the center, both connections and the common tolerance. The separate comparison of the two classical windows uses published endpoint bounds. Their full replays are given in the [doubled branch](../chua-doubled/README.md) and [width](../chua-width/README.md) notes.
