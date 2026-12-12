# Choose a torus knot for Chua’s circuit

Pick any integer $p\ge2$. Chua’s circuit has attracting periodic orbits of types **$T(p,\pm(2p-1))$ and $T(p,\pm(2p+1))$**. You can select one by changing a single control, $\beta$. The sign selects one of two mirror orbits at the same setting. There are also [individual settings with infinitely many different attracting knots](../chua-torus-coexistence/README.md).

[Choose a knot online](https://griboedow.github.io/research/chua-gpu-atlas/results/chua-torus/README.html#torus) · [Verified settings](../chua-torus-windows/README.md) · [Width formula](../chua-torus-width/README.md) · [Initial states](../chua-torus-width/BASIN.md) · [Proof guide](#why-it-works)

[Set a target multiplier modulus](../chua-effective/README.md#choosing-the-attraction-rate) for any member with at least 47 returns, or explore [how many other knots share a voltage word](../chua-growth/EXPONENTIAL.md).

## What can I predict?

Use the [three-segment equations](../../docs/chua-faq.md#which-equations-does-the-simulator-use) with $\alpha=9$, $m_0=-8/7$, $m_1=-5/7$ and $\gamma=0$. Each periodic trajectory is a closed curve in $(x,y,z)$. Its knot type describes the curve up to continuous deformation without self-intersection. For a torus knot the two indices count turns around the two directions of a torus. The physical curve can look quite different from its standard torus drawing.

Count the upward crossings of $x=0$ in the least period and call the result $N$. The construction gives a strict stability window for **every** $N\ge4$. Each window supports two attracting orbits exchanged by $(x,y,z)\mapsto(-x,-y,-z)$.

| Desired knot | $N$ | Voltage maxima | Diode switches | Seifert genus $g$ |
|---|---:|---:|---:|---:|
| $T(p,\pm(2p-1))$ | $2p$ | $10p$ | $16p$ | $(p-1)^2$ |
| $T(p,\pm(2p+1))$ | $2p+1$ | $10p+5$ | $16p+8$ | $p(p-1)$ |

Here $g$ counts the fewest handles on an orientable spanning surface. It grows quadratically with $N$. In this family it also identifies the correct $N$ uniquely. Compute $N=2+\lceil2\sqrt g\rceil$ and check $\lfloor(N-2)^2/4\rfloor=g$. Other families can give [other knots at the same peak count](../chua-peak-knots/README.md).

## Try a knot with 175 peaks

For $T(17,35)$ choose $N=35$. Its genus is 272. The orbit has 280 switches and period about 379.059. The entire window is only about $1.3974361641\cdot10^{-19}$ wide. Use these decimals exactly.

~~~text
beta = 14.307915571685867848811545472287640408
x    = -1
y    = -0.11383476970855177031737930990306133126572110017601170
z    =  0.43768525980653956690788741054713631716010598868522958
~~~

At that $\beta$ and $x$, independent errors of up to $10^{-27}$ in both $y$ and $z$ still give convergence to the stated knot. Negate all three coordinates to reach $T(17,-35)$. The [parameter tolerance](../chua-torus-windows/README.md#initial-states) around the window center is a separate guarantee for the existence of the cycle. No binary64 value lies in this window. In fact [130 peaks is the last member reachable with a binary64 control](../chua-torus-windows/README.md#which-windows-can-a-double-reach). A simulation must also control the integration error along the way.

[Open T(17,35)](https://griboedow.github.io/research/chua-gpu-atlas/results/chua-torus/README.html?N=35&mirror=1#torus) · [Try 1,005 peaks](https://griboedow.github.io/research/chua-gpu-atlas/results/chua-torus/README.html?N=201#torus)

## How small does a window get?

The windows approach a quadratic tangency at $\beta_*\approx14.30791557170643124848$, alternating sides. A negative expanding multiplier $-\lambda_*$ of the saddle reverses the order on each return. Its magnitude is about $1.72520725588$. For **every** $N\ge47$ the width in $\beta$ obeys

$$
2.00970\cdot10^{-13}<W_N\lambda_*^{2(N-22)}<2.01031\cdot10^{-13}.
$$

With the exact multiplier, the middle coefficient gives a relative error below **0.016%**. Each extra five peaks eventually cost a factor of about three in width. Equivalently, the leading dependence on genus is $W(g)\sim A\exp(-4\log(\lambda_*)\sqrt g)$ with a [specified constant and error bounds in $N$](../chua-torus-width/README.md). At 1,005 peaks the width is about $3.266\cdot10^{-98}$.

The center is harder to predict. The distance from the tangency is of order $\lambda_*^{-(N-22)}$, while the width is of order its square. An excellent estimate of the distance can miss the whole window. Use the full verified launch data for an experiment.

## Can I start with a value of β?

If $\beta$ belongs to one of these closed windows, its index is

$$
N=\max\left(4,\left\lfloor22.5+\frac{\log(2.46621\cdot10^{-8}/|\beta-\beta_*|)}{\log\lambda_*}\right\rfloor\right).
$$

Consequently **the closed windows of this series are pairwise disjoint**. Even indices lie above the tangency, odd indices below. [The inverse formula](../chua-torus-windows/README.md#which-window-contains-a-given-parameter) gives a candidate. Check the endpoints before claiming a hit. For example, truncating the 175-peak setting to `14.3079155716858678` takes it outside the entire series.

Use **Check β** in the [calculator](https://griboedow.github.io/research/chua-gpu-atlas/results/chua-torus/README.html#torus). The browser compares exact decimals with archived endpoint enclosures and screens the remaining windows by outer bounds. When the input is too close to the tangency it can leave the result unresolved. This test makes no statement about other families.

## Can infinitely many coexist?

**Yes.** Keep all controls fixed. Arbitrarily close to $\beta_*$, a set of $\beta$ of Hausdorff dimension at least $1/2$ admits infinitely many simultaneous attracting cycles with pairwise distinct genera and nonzero pairwise linking numbers. Each can wind around the same knotted saddle orbit. The winding numbers are unbounded. The [four-parameter version](../chua-torus-coexistence/README.md) gives dimension at least $7/2$.

Distinct genera put the attracting knots on **different global layers**, even up to inversion. For any prescribed finite count there is an [open interval of coexistence](../chua-torus-coexistence/README.md#what-survives-a-change-of-controls), whose size can depend on that count.

These orbits make multiple excursions. The one-excursion windows above provide a different experiment, where the control is tuned to each desired knot. The coexistence proof gives neither a particular decimal $\beta$ nor a claim of infinite coexistence exactly at the tangency.

## Why it works

The argument combines analytic deductions with interval computations for the exact equations. The numerical atlas provides test cases. The infinite part follows from uniform estimates independent of the number of local turns.

1. [Find the saddle and its returning branch](../chua-torus-saddle/README.md). One excursion takes 22 upward returns. Between excursions the orbit can spend arbitrarily many turns near the saddle.
2. [Close the orbit and bound both stability endpoints](../chua-torus-width/README.md). The uniform proof starts at $N=47$. An independent [calculation from 4 through 61](../chua-torus-windows/README.md) covers the beginning. [All 15 overlapping windows agree](../chua-torus-windows/README.md#joining-the-infinite-family).
3. [Reconstruct the physical braid](../chua-torus-geometry/README.md). The simplest prediction for strand order already fails at 100 peaks. The [crossing cancellations](../chua-torus-diagrams/README.md) explain why the knot prediction survives. A [uniform order argument](../chua-torus-order/README.md) handles every longer passage.
4. [Confine simultaneous attractors](../chua-torus-coexistence/LOCALIZATION.md) near the same return. The [satellite proof](../chua-torus-coexistence/SATELLITES.md) identifies their common companion. [Diagram estimates](../chua-torus-twist/README.md) bound the growth of knot complexity.

## Reproduce a prediction

Use Python 3.12 with assertions enabled and the [CPU dependencies](../../research/requirements/certificate.txt). From the repository root run

~~~sh
python research/chua_torus_width/design.py 17 35
python research/chua_torus_width/design.py --genus 272 --mirror
python research/chua_torus_width/design.py --returns 201
python research/chua_torus_width/design.py --returns 64 --solve
python research/chua_torus_windows/identify.py 14.307915571685867848811545472287640408
~~~

The first two commands return the same design. The [selector](../../research/chua_torus_width/design.py) carries 63 distinct return counts with certified states for both signs from the [window table](../chua-torus-windows/windows.json) and [longer calculations](../chua-torus-width/launches.json). For an uncached index it reports an outer enclosure. Add `--solve` to request an interior decimal and a basin box. The numerical search can fail. The [interval test](../chua-torus-width/BASIN.md) must pass before any launch is returned.

The theorem concerns this family in the ideal three-segment model. It does not classify every knot in Chua’s circuit or guarantee experimental tolerances under noise. For the larger collection of families see the [finite knot census](../chua-peak-knots/README.md) and [global layer classification](../chua-global/CLASSIFICATION.md).
