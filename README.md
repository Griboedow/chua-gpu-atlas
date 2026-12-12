# Chua’s circuit atlas

How far can you change the settings of Chua’s circuit and still follow the same stable oscillation? What kind of knot can it trace?

[Explore the orbits](https://griboedow.github.io/research/chua-gpu-atlas/#explore) · [Decode a knot](https://griboedow.github.io/research/chua-gpu-atlas/results/chua-growth/EXPONENTIAL.html#growth) · [Choose a torus knot](https://griboedow.github.io/research/chua-gpu-atlas/results/chua-torus/README.html#torus) · [Study guide](docs/README.md) · [FAQ](docs/chua-faq.md)

## From one orbit to a layer

A **periodic orbit** is a motion that repeats. It attracts if nearby motions settle onto it.

**Which settings can change?** We neglect coil resistance (γ = 0) and vary [four parameters](docs/chua-faq.md#circuit-parameters).

- **α** is the ratio of the two capacitances, C₂/C₁.
- **β** sets how strongly the second capacitor’s voltage drives the inductor current.
- **m₀** is the slope of the diode’s current–voltage curve between the two breakpoints. **m₁** is the slope outside them.

Follow the orbit as you change these parameters within the [atlas range](results/chua-global/CLASSIFICATION.md#1-the-objects). All the settings and orbits you can reach continuously without losing attraction form one **layer**. Several orbits can share the same settings.

![Three sheets in α, m₀ and β at fixed m₁. The orange dot on A04 gives the closed voltage curve in x and y on the right.](docs/assets/chua-layer.svg)

Each **sheet** joins sampled settings from one layer. Here m₁ stays at −5/7. The orange dot marks [A04](docs/chua-layer-cards.md#a04) at α = 9, m₀ = −8/7 and β ≈ 14.3076886074. The curve shows the two capacitor voltages over one period.

Now vary **β alone**, for example by changing only the inductance. The interval over which the orbit keeps attracting is a **window**. [A04’s window](https://griboedow.github.io/research/chua-gpu-atlas/results/chua-global-width/README.html?layer=A04&beta=14.3076886074#windows) is about 0.00001249 wide in β. The drawing does not show this width.

### What stays the same on a layer?

Count outward crossings of the two outer equilibrium voltages in one least period. Mark the side of each crossing by $L$ or $R$. The resulting [cyclic word](results/chua-infinite-components/WORD.md), its length $J$ and the knot type are constant on a layer, even through diode grazing. A voltage peak count can change.

## How many layers are there?

[Countably infinitely many](results/chua-infinite-components/README.md) in the lossless [atlas box](results/chua-global/CLASSIFICATION.md#1-the-objects), with only finitely many at each $J$. The period bound $T<59J$ helps reduce the classification at fixed $J$ to a [finite graph](results/chua-global/CLASSIFICATION.md). Count centrally inverted partners once. For a budget $J\le Q$, count only layers having some representative with a fixed Schur stability margin of at least $\delta$, where $0<\delta<1$. Then

$$
\log L_\delta(Q)=\Theta(Q),\qquad \log K_\delta(Q)=\Theta(Q).
$$

Here $L_\delta$ counts layers and $K_\delta$ counts knot types up to reflection. The [lower bound](results/chua-growth/EXPONENTIAL.md) needs just one adjustable parameter, $\beta$. The [upper bound](results/chua-effective/README.md) covers the whole box.

How many different knots can an attracting orbit trace in Chua’s circuit? Even when the voltage peak count, switching count and outward crossing sequence agree, the number of possible knots can grow **exponentially** with the length of that sequence.

| Question | What the theory gives |
|---|---|
| How can knots with the same word differ? | The linking of strands encodes a message. [Read one by number](https://griboedow.github.io/research/chua-gpu-atlas/results/chua-growth/CAPACITY.html?length=15&rank=500&cap=2#growth). |
| Where do the windows accumulate? | Near the asymmetric tangency, [a set of dimension one](results/chua-growth/LIMITS.md) has exponential growth in every neighborhood. |
| Can I leave the settings fixed? | [Infinitely many attracting knots](results/chua-torus-coexistence/README.md) can coexist. A [nested construction](results/chua-computable/README.md) specifies a computable parameter. The common decimal prefix alone is insufficient. |
| What remains open? | The exact [growth without a margin](results/chua-growth/UPPER.md), [universal knot realization](results/chua-knot-range/README.md) and [unconditional stopping](results/chua-stopping/DECISION.md) for all $J$. |

## How wide is a layer?

Hold $\alpha,m_0,m_1$ fixed at $\gamma=0$ and vary $\beta$. A single layer can give **overlapping windows** on this line. [E09](results/chua-global-width/README.md) shows why the length of their union can be smaller than the sum of their widths. The [general formula](results/chua-global-width/README.md#a-width-formula-for-any-regular-chart) integrates the change in $\beta$ along each regular branch. For [380 sampled layers](results/chua-global/SCAN.md) a single interval is certified at every admissible control triple.

## Can I design the knot?

For every integer $p\ge2$ the classical circuit admits attracting knots $T(p,\pm(2p-1))$ with $10p$ voltage maxima and $T(p,\pm(2p+1))$ with $10p+5$. Within [these two families](results/chua-torus/README.md), the [genus predicts the window width](results/chua-torus-width/README.md). Try [175 peaks](https://griboedow.github.io/research/chua-gpu-atlas/results/chua-torus/README.html?N=35&mirror=1#torus) or [1,005 peaks with a prescribed attraction rate](https://griboedow.github.io/research/chua-gpu-atlas/results/chua-torus/README.html?N=201&rho=0.1#torus).

For other orbits, [start at a trial crossing](research/chua_layer_atlas/README.md#one-forecast-from-scratch), match the affine flights between switches, then [continue the solution](docs/chua-layer-forecast.md). This requires a choice of branch. A peak count alone rarely suffices.

## Reading the atlas

The numerical atlas illustrates these results. Compare [A04](docs/chua-layer-cards.md#a04) and [A01](docs/chua-layer-cards.md#a01). Both have 25 peaks. A04 traces a torus knot and A01 an unknot.

[![A04 in parameter space, its orbit, its 25 voltage peaks and its torus knot](docs/assets/chua-layer-cards/A04.png)](https://griboedow.github.io/research/chua-gpu-atlas/?orbit=A04&shift=100#explore)

| Collection | What it counts |
|---|---|
| [34 illustrated examples](docs/chua-layer-cards.md#choose-a-family) | 32 sampled surfaces plus two sparsely sampled families. The representatives belong to 34 distinct global layers. |
| [538 design records](results/chua-design/README.md) | 34 illustrated examples, 389 word predictions and 115 peak searches. [All pairs compared](results/chua-global/README.md) give 514 layers up to inversion. |
| [541 records including intermediate branches](results/chua-doubled/README.md) | 517 layers up to inversion, [118 knot types](results/chua-peak-knots/README.md) (116 up to reflection) and 195 distinct types with all inverted partners included. |

These are overlapping collections. [Compare two layers](https://griboedow.github.io/research/chua-gpu-atlas/results/chua-global/README.html#global), [check a stability window](results/chua-global-width/README.md), or [identify an orbit from voltage](results/chua-signal/README.md).

## A test with 85 peaks

Change $(\alpha,m_0,m_1)$ by $(0.006,-0.00035,0.00027)$ while holding one return multiplier fixed. For [P85](https://griboedow.github.io/research/chua-gpu-atlas/?orbit=P85&shift=100#explore), the linear estimate misses by about $1.19\times10^{-6}$ in $\beta$. The nearby neutral orbits are only $5.95\times10^{-10}$ apart. The [order-18 forecast](results/chua-layer-forecast/README.md#high-precision-forecasts) has verified error below $3.70\times10^{-40}$ at the target.

## Reproducibility

Try these from the repository root with Python 3.12. Both commands use only the standard library.

~~~sh
python research/chua_growth/capacity.py 15 --rank 500
python research/chua_layer_atlas/scan.py --beta 14.31101908580433116096602669590494
~~~

The first gives message `110000001010100` among 951 distinct readings with positive runs inside the data limited to two. This checks a discrete code. The second queries the published windows and finds [four certified attracting cycles](results/chua-quartet/README.md) at one setting, including the inverted partners.

| Read | Compute | Verify |
|---|---|---|
| [Results by question](docs/README.md) | [Programs and setup](research/README.md) | [Data and certificates](results/README.md) |
| [Terms and conventions](docs/terminology.md) | [Original GPU surveys](survey/README.md) | [Formal statements in Lean](formal/README.md) |

## The system and the question

The state consists of the two capacitor voltages $x,y$ and the inductor current $z$, all in dimensionless units. The classical atlas uses zero inductor loss ($\gamma=0$). The [circuit experiments](docs/README.md#circuit-experiments) also treat positive loss. The diode characteristic $h$ has inner slope $m_0$, outer slope $m_1$ and breakpoints at $x=\pm1$.

For zero inductor loss the equations are

```math
\dot x=\alpha[y-x-h(x)],\qquad \dot y=x-y+z,\qquad \dot z=-\beta y,
```

```math
h(x)=m_1x+\frac{m_0-m_1}{2}\left(|x+1|-|x-1|\right).
```

With positive loss the last equation becomes $\dot z=-\beta y-\gamma z$. On the classical transect, $\alpha=9$, $m_0=-8/7$ and $m_1=-5/7$. Varying $\beta$ reveals windows in which periodic orbits attract. [Parameter conventions and survey methods](docs/methods.md#equations-and-parameter-conventions)

## Background

My university coursework involved studying the Chua system by scanning two parameters. I spent months running calculations. I did not understand the subject very well, and my computer was weak. Much of the experience was simply waiting for another calculation to finish.

I decided to return to the problem and see whether there had been anything interesting hiding in it. This time I could use a GPU, vary three parameters, and look inside the shapes instead of just waiting for them to appear.

[MIT license](LICENSE) · [Third-party notices](THIRD_PARTY_NOTICES.md) · [Citation](CITATION.cff) · [Other dynamical systems](https://github.com/Griboedow/chaos-attractor-lab)
