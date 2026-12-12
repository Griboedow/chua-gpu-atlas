# Chua’s circuit atlas

Choose a torus knot from an infinite family and predict where it attracts in Chua’s circuit. Find the voltage peak count, stability window and initial state, or work backwards from a voltage trace.

[Explore the orbits](https://griboedow.github.io/research/chua-gpu-atlas/#explore) · [Decode a knot](https://griboedow.github.io/research/chua-gpu-atlas/results/chua-growth/EXPONENTIAL.html#growth) · [Choose a knot](https://griboedow.github.io/research/chua-gpu-atlas/results/chua-torus/README.html#torus) · [Compare layers](https://griboedow.github.io/research/chua-gpu-atlas/results/chua-global/README.html#global) · [Measure width](https://griboedow.github.io/research/chua-gpu-atlas/results/chua-global-width/README.html#global-width) · [Find settings](https://griboedow.github.io/research/chua-gpu-atlas/results/chua-design/README.html#design) · [Analyze voltage](https://griboedow.github.io/research/chua-gpu-atlas/results/chua-signal/README.html#signal) · [Simulate a circuit](https://griboedow.github.io/research/chua-gpu-atlas/docs/chua-simulator.html) · [Questions and answers](docs/chua-faq.md) · [All studies](docs/README.md)

[![A04 in parameter space, its orbit in state space, its 25 voltage peaks and its torus knot](docs/assets/chua-layer-cards/A04.png)](https://griboedow.github.io/research/chua-gpu-atlas/?orbit=A04&shift=100#explore)

## How much can a voltage word hide?

**Exponentially many different attracting knots** can share the same outward crossing sequence, peak count and switch count. [Encode a message and read it back from a knot](https://griboedow.github.io/research/chua-gpu-atlas/results/chua-growth/EXPONENTIAL.html#growth). See [how much information those strands carry](https://griboedow.github.io/research/chua-gpu-atlas/results/chua-growth/CAPACITY.html#growth) and [two examples from the finite atlas](results/chua-knot-range/README.md#two-tests-of-the-range), a hyperbolic pretzel knot and a nonfibered knot. The construction varies only $\beta$ and gives separate stability windows.

| Question | Result |
|---|---|
| How fast does the atlas grow? | [Exponential growth](results/chua-growth/EXPONENTIAL.md) in the outward crossing budget at any fixed positive Schur margin below one. [Upper bounds without a margin](results/chua-growth/UPPER.md) leave a gap. |
| Where do windows accumulate? | In every neighborhood of a particular homoclinic tangency, the set of points with exponential growth in every smaller neighborhood has [Hausdorff dimension one](results/chua-growth/LIMITS.md). |
| How can I keep the same settings? | [Construct one computable parameter](results/chua-computable/README.md) with infinitely many attracting knots. The printed prefix alone cannot specify it. |
| What can a given peak count rule out? | [Bounds on knot complexity](results/chua-knot-range/README.md) and a way to recover the diagram from ordered crossings, even for unstable periodic orbits. |
| Which layers are detectable? | [Cover every layer at a prescribed margin](results/chua-effective/README.md) or [set the contraction per period](https://griboedow.github.io/research/chua-gpu-atlas/results/chua-torus/README.html?N=201&rho=0.1#torus) for a torus knot. |

The construction is asymptotic. For actual decimal settings and initial states, start with the verified examples below.


## Can I design the knot?

**For every integer $p\ge2$**, the classical circuit has attracting orbits of types $T(p,\pm(2p-1))$ with $10p$ voltage maxima and $T(p,\pm(2p+1))$ with $10p+5$. [Choose the knot](results/chua-torus/README.md) to predict the window in $\beta$. The [width follows from the genus](results/chua-torus-width/README.md) within this family. Try [175 peaks](https://griboedow.github.io/research/chua-gpu-atlas/results/chua-torus/README.html?N=35&mirror=1#torus) or [1,005 peaks](https://griboedow.github.io/research/chua-gpu-atlas/results/chua-torus/README.html?N=201#torus) with verified initial states.

**Can infinitely many different knots attract at one setting?** [Yes](results/chua-torus-coexistence/README.md). Arbitrarily close to a quadratic tangency there are fixed settings with infinitely many pairwise linked attracting knots of distinct genera. They can wind around [one common saddle knot](results/chua-torus-coexistence/SATELLITES.md). This is an existence theorem. The individual launch examples above tune the circuit separately for each pair.

## How many layers are there?

**Countably infinitely many**, even after pairing cycles related by central inversion. [The proof](results/chua-infinite-components/README.md) applies to strictly attracting periodic orbits in the [four-parameter box](results/chua-global/README.md). To follow a layer, count outward crossings of the two outer equilibrium levels. This integer $J$ survives diode grazing. [The order of the crossings gives a topological invariant from voltage alone](results/chua-infinite-components/WORD.md). At fixed $J$ the entire problem fits into a [finite graph](results/chua-global/CLASSIFICATION.md) because the least period satisfies $T<59J$. [A sign test](results/chua-global/ITINERARY.md) can rule out a proposed cycle or even force its entire switching sequence. [Stopping tests](results/chua-stopping/DECISION.md) explain what can be certified at a given count.

[All 144,453 pairs](results/chua-global/README.md#what-did-the-comparison-prove) in the published sample are decided. Its 538 entries represent **514 global layers up to inversion**. See why a single [crossing with an opposite orbit](results/chua-partner/README.md) distinguishes two asymmetric cycles, or why two [symmetric cycles](results/chua-symmetric/README.md) cannot be joined even when their knots agree.

[Three intermediate branches](results/chua-doubled/README.md) extend the comparison to **541 records and 517 layers**. Every record has both classical stability boundaries, a shortest decimal setting and a certified tolerance. [Test a β with four coexisting cycles](https://griboedow.github.io/research/chua-gpu-atlas/results/chua-global-width/README.html?beta=14.31101908580433116096602669590494#scan) or [check the interval proof](results/chua-quartet/README.md).

For [380 layers](results/chua-global/SCAN.md) there is exactly one stability window in β for every admissible setting of the other three controls. The number of peaks and upward returns stays fixed throughout each layer. No single β works across the whole box for any of the 380. [Compare two scans and compute the common width](results/chua-global/SCAN.md#how-much-must-i-retune). [Follow E09](results/chua-global-width/README.md) around a closed loop of circuit settings. You can return to the same settings on a **different attracting cycle**. For one infinite sequence you can [predict width in β](results/chua-finite-width/README.md) with relative error below **0.03%** from signed period 54 onward. At 275 peaks the two predicted widths differ by a factor of about $7\times10^{23}$.

## Which knots occur?

In the finite sample, [541 records represent 118 knot types](results/chua-peak-knots/README.md), or 116 when mirror images are identified. Adding every centrally inverted partner gives **195 distinct types**. Two numbers distinguish all 195 in this atlas, the odd part of $|\Delta(2)|$ and the cubic coefficient of $V(e^h)$. Try [K9](https://griboedow.github.io/research/chua-gpu-atlas/results/chua-peak-knots/README.html?k=K9#peak-knots). Its determinant is 1, just like a circle. A second evaluation of its Alexander polynomial proves that it is knotted.

### What knot will the next layer have?

At a [period doubling](results/chua-doubled/README.md#predicting-the-child-knot-from-the-parent), the child winds twice around its parent. The way the transverse direction turns along the parent predicts the knot of the child. In nine verified transitions this gives three unknots and six trefoils for the selected members. In 15 symmetry-breaking transitions the physical period remains the same at the boundary and the knot is preserved.

### Predict a layer locally

~~~sh
python research/chua_layer_atlas/predict_layer.py S08_CR K38
python research/chua_layer_atlas/scan.py --beta 14.31101908580433116096602669590494
~~~

Both queries use exact decimal data from this repository. [Recompute after changing the controls](results/chua-global/SCAN.md#predict-one-layer) or [compare the predicted widths with the certificates](results/chua-global/SCAN.md#how-good-was-the-prediction).

## Which 75-peak cycle could you build?

Both cycles below attract on the classical parameter line. The first is an [unknot](results/chua-robust/README.md). The second has a [nontrivial knot](research/chua_layer_atlas/FOX75.md) and its entire window fits **between two consecutive double-precision numbers**.

| Orbit | Peaks | Upward returns | Width in β, rounded |
|---|---:|---:|---:|
| P75 | 75 | 15 | 4.395 × 10⁻⁹ |
| K75 | 75 | 20 | 6.570 × 10⁻⁵⁹ |

[Interval continuation](results/chua-contrast/README.md) proves a factor of **6.69 × 10⁴⁹** to three significant figures. [Predict a width from inside the window](results/chua-width/README.md), then [select a setting](results/chua-design/README.md) with a guaranteed tolerance. Just below their respective windows, [one orbit loses symmetry and the other doubles its period](results/chua-contrast/README.md#what-is-born-at-the-lower-endpoint). These results describe local attraction. Reaching the orbit from a particular starting state is a separate problem.

## Where to start

| What do you have? | What you can do |
|---|---|
| A desired orbit | [Filter by peaks, returns, knot, symmetry and tolerances](results/chua-design/README.md). [Why is the minimum three peaks?](results/chua-stopping/README.md) |
| One voltage trace | [Infer circuit parameters](results/chua-signal/README.md), [compare families](results/chua-genealogy/README.md) or [test a published experiment](results/chua-lab/README.md). |
| Circuit parameters and an initial state | [Plot a trajectory, inspect equilibria and estimate a period](docs/chua-simulator.md). Try three starts at the same settings. |
| A periodic orbit or a trial crossing | [Recover the orbit](research/chua_layer_atlas/README.md#one-forecast-from-scratch), check its stability and identify its knot. |
| A planned change to the circuit | [Predict the new β and period](docs/chua-layer-forecast.md) for a chosen branch. [Check the error](results/chua-layer-forecast/README.md#high-precision-forecasts). |
| A question about a picture or a proof | [Read a card](docs/chua-layer-cards.md#reading-a-card) · [Look up a term](docs/terminology.md) · [Check the evidence](docs/research-guide.md) |

The [search index](results/chua-design/README.md) combines 538 records from three studies. All 34 illustrated orbits and 389 word predictions have four-parameter tolerance proofs. [Every record has a verified width](results/chua-global/SCAN.md) on the classical scan, including the 115 peak-search examples. Overlapping records are retained so each study can be reproduced.

## From one orbit to a layer

A periodic orbit traces a closed curve in the three coordinates of the circuit. Change the parameters a little and an attracting orbit usually moves. A **layer** shows samples of the region in parameter space where a continued family attracts.

1. **Choose a branch.** A small neighborhood on a switching plane can pick out an orbit. Even identical circuit settings, peak counts and switching sequences can give [two different periods](docs/chua-layer-forecast.md#choosing-a-branch).
2. **Join the flights.** Between switches the circuit has an explicit affine flow. Match each flight to the next and close the last one. The times give the period. The joined arcs give the waveform, stability and [knot diagram](research/chua_layer_atlas/ISOTOPY.md).
3. **Predict the change.** Fix a return multiplier to pick a point inside the window. Differentiate the matching equations to follow that point. [The same rule](docs/chua-layer-forecast.md#the-rule) applies to regular branches outside the illustrated catalogue.

The [coverage theorem](docs/chua-layer-forecast.md#coverage-theorem-and-its-limits) gives a refining search for primitive hyperbolic attracting cycles with transverse crossings and simple voltage extrema in a [specified box](docs/chua-orbit-bounds.md). The [global construction](results/chua-global/CLASSIFICATION.md) also handles grazings and changes of peak count. The search has no known final level.

## A test with 85 peaks

Start with a circuit whose voltage repeats every 85 peaks. Change $\alpha$ by $+0.006$ and the two diode slopes $m_0,m_1$ by $-0.00035,+0.00027$. Where should you set $\beta$ to recover the same return multiplier? A return multiplier measures how a small disturbance changes in one direction on return.

| P85 | Dimensionless $\beta$ |
|---|---:|
| Starting setting on the classical transect | 14.306355853111488 |
| First-order estimate | 14.324584348841727 |
| Tenth-order prediction | 14.324583158582378 |
| Order 18 at higher precision, first digits | **14.32458315858230097749270188540273779556…** |
| Independently enclosed target, first digits | 14.32458315858230097749270188540273779556… |

The first estimate misses by about 0.00000119. That sounds small until you see the two nearby neutral orbits, about $5.95\times10^{-10}$ apart in $\beta$. The tenth-order forecast misses by less than $7.71\times10^{-14}$. At order 18 the error of the [full decimal forecast](results/chua-layer-forecast/accuracy.json) is **below $3.70\times10^{-40}$**. A separate interval calculation at that setting verifies attraction, 85 maxima and 17 upward crossings of zero per period.

Across the 34 original examples and four extra cases, the order-18 errors are below $8.15\times10^{-38}$ in $\beta$ and $2.41\times10^{-37}$ in the period at the marker. We compute the predictions before solving at the destination to measure the error. The bounds apply to the dimensionless equations at the specified endpoints. Real circuit components have their own tolerances.

[Try P85](https://griboedow.github.io/research/chua-gpu-atlas/?orbit=P85&shift=100#explore) · [Compare errors across all 38 tests](results/chua-layer-forecast/errors.svg) · [Repeat the calculation](#reproducibility)

## When the orbit survives but the forecast stops

In a second experiment, **48 of 49** forecasts passed the interval checks at the full displacement. For the remaining orbit, the curve at fixed multiplier turns back after **43.725085…%** of the change. The orbit still attracts, with 14 peaks and four upward returns. This marker cannot reach 100% continuously with the displacement increasing. Other branches may reach the destination.

[See the turn](research/chua_layer_atlas/BRANCH.md) · [Check it by a second method](research/chua_layer_atlas/CONTINUATION.md)

## Reading the atlas

The [numerical atlas](docs/chua-refined-atlas.md) illustrates the method on 32 sampled family surfaces and two later examples with sparse coverage. All [34 reference orbits](docs/chua-layer-cards.md#choose-a-family) can be reconstructed from discrete data. Compare [A04](docs/chua-layer-cards.md#a04) and [A01](docs/chua-layer-cards.md#a01). Both have 25 peaks. A04 traces a torus knot and A01 an unknot.

[Rotate the layers](https://griboedow.github.io/research/chua-gpu-atlas/results/chua-layer-atlas/atlas.html#interactive) · [Why infinitely many windows occur](docs/chua-infinity-certificate.md) · [Where hidden cycles coexist](docs/chua-explicit-hidden.md)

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

## Reproducibility

Start with [one four-peak orbit on a CPU](research/chua_layer_atlas/README.md#one-forecast-from-scratch). This shorter example needs Python and its dependencies. The larger P85 test below also builds the search code.

Run the P85 test from the repository root on Linux with Python 3.12 and a C++17 compiler. The final command predicts from the starting orbit, then independently tests the printed setting and locates the exact multiplier target.

```bash
cd research/chua_layer_atlas
export OPENBLAS_NUM_THREADS=1
python -m pip install -r ../chua_word_prediction/requirements.txt
g++ -std=c++17 -O3 -fPIC -shared ../chua_peak_search/count.cpp -o ../chua_peak_search/count.so
python seeds.py >/tmp/roots.json
python accuracy.py /tmp/roots.json --id P85 --direction 0.006 -0.00035 0.00027
```

Look for `peaks = 85`, `returns = 17` and `beta_error_upper` near $3.69\times10^{-40}$. To test a different displacement, change the three numbers after `--direction`. Remove `--id P85` to test all 38 orbits. A failed check leaves the requested accuracy unresolved.

## Repository map

| Location | Contents |
|---|---|
| [Reports](docs/README.md) | Questions, derivations, illustrated examples and scope |
| [Programs](research/README.md) | Prediction, orbit searches, interval checks and plotting |
| [Results](results/README.md) | Numerical records, certificates, negative results and replay commands |
| [Formal proofs](formal/README.md) | Implications checked in Lean and the limits of those checks |
| [GPU surveys](survey/README.md) | Original OpenCL experiments, reports and validation tools |

## Background

My university coursework involved studying the Chua system by scanning two parameters. I spent months running calculations. I did not understand the subject very well, and my computer was weak. Much of the experience was simply waiting for another calculation to finish.

I decided to return to the problem and see whether there had been anything interesting hiding in it. This time I could use a GPU, vary three parameters, and look inside the shapes instead of just waiting for them to appear.

[MIT license](LICENSE) · [Third-party notices](THIRD_PARTY_NOTICES.md) · [Citation](CITATION.cff) · [Other dynamical systems](https://github.com/Griboedow/chaos-attractor-lab)
