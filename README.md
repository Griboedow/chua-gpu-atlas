# Predicting periodic orbits in Chua’s circuit

How do you keep a periodic orbit when Chua’s circuit changes? Choose a branch and predict the new setting of β, the period, the voltage trace and the knot type.

[Explore an orbit and change the circuit](https://griboedow.github.io/research/chua-gpu-atlas/#explore) · [Read the derivation](docs/chua-layer-forecast.md) · [Reproduce a forecast](#reproducibility)

## A test with 85 peaks

Start with a circuit whose voltage repeats every 85 peaks. Change $\alpha$ by $+0.006$ and the two diode slopes $m_0,m_1$ by $-0.00035,+0.00027$. Where should you set $\beta$ to recover the same return multiplier? A multiplier measures how a small disturbance changes when the orbit returns.

| P85 | Dimensionless $\beta$ |
|---|---:|
| Starting setting on the classical transect | 14.306355853111488 |
| First-order estimate | 14.324584348841727 |
| Tenth-order prediction | 14.324583158582378 |
| Order 18 at higher precision, first digits | **14.32458315858230097749270188540273779556…** |
| Independently enclosed target, first digits | 14.32458315858230097749270188540273779556… |

The first estimate misses by about 0.00000119. That sounds small until you see the two nearby neutral orbits, about $5.95\times10^{-10}$ apart in $\beta$. The tenth-order forecast misses by less than $7.71\times10^{-14}$. At order 18 the error of the [full decimal forecast](results/chua-layer-forecast/accuracy.json) is **below $3.70\times10^{-40}$**. A separate interval calculation at that setting verifies attraction, 85 maxima and 17 upward crossings of zero per period.

Across the 34 original examples and four extra cases, the order-18 errors are below $8.15\times10^{-38}$ in $\beta$ and $2.41\times10^{-37}$ in the period at the marker. We compute the predictions before solving at the destination to measure the error. The bounds apply to the dimensionless equations at the specified endpoints. Real circuit components have their own tolerances.

![Absolute beta errors in 38 Chua forecasts. The upper bounds at orders 10 and 18 lie below the linear errors for all 38 examples.](results/chua-layer-forecast/errors.svg)

[Check the numbers](results/chua-layer-forecast/README.md#high-precision-forecasts) · [Explore P85](https://griboedow.github.io/research/chua-gpu-atlas/?orbit=P85&shift=100#explore) · [See the case that turns back](research/chua_layer_atlas/APPROACH.md)

## How one orbit gives a layer

1. **Choose a motion.** Select a small region where the trajectory crosses a diode threshold outwards. A sequence of visits to the outer regions often finds a candidate. Even the circuit parameters and peak count together can leave several choices.
2. **Close the orbit.** Between switches, the equations are linear with a constant forcing term. Follow each arc to its first exit. Match the endpoints, including the last to the first. The times give the period. The joined arcs give the waveform, stability and a space curve whose [knot diagram can be checked](research/chua_layer_atlas/ISOTOPY.md).
3. **Move the circuit.** Fix a return multiplier to pick a point inside a stability window. At a regular solution, differentiating the matching equations predicts how that point moves. Repeating this over two varying parameters traces a surface. A plotted **layer** shows samples of the family’s stability region.

The rule applies beyond the catalogue. In a [specified parameter box](docs/chua-orbit-bounds.md), a refining search eventually covers each primitive hyperbolic attracting cycle with transverse crossings and simple voltage extrema. There is no known last search level.

| What can go wrong? | What the equations reveal |
|---|---|
| Can two orbits have identical circuit settings, itineraries and peak counts? | [Two attracting cycles with different periods](docs/chua-layer-forecast.md#choosing-a-branch) |
| Does the peak count label an entire family? | [A maximum disappears while the orbit still attracts](docs/chua-layer-forecast.md#a-peak-count-can-change-inside-a-stable-branch) |
| Can the forecast stop working before stability is lost? | [Two marked points merge at a fold](research/chua_layer_atlas/APPROACH.md) |

## When the orbit survives but the forecast stops

In a second experiment, 48 of 49 examples passed both interval checks at the full displacement. The last case raised a different question. Can you keep the same return multiplier throughout the change?

**For this starting orbit, only up to 43.725085…% of the requested change.** The curve turns back while the orbit still attracts. All the way to the turn it has 14 peaks and four upward returns. More precision cannot carry that marker to 100% along the prescribed path with the displacement increasing.

[Follow the continuous branch](research/chua_layer_atlas/BRANCH.md) · [Check by a second method](research/chua_layer_atlas/CONTINUATION.md) · [Predict both sides near the fold](research/chua_layer_atlas/APPROACH.md)

## Reading the atlas

The numerical **Chua GPU Atlas** is one application. All [34 illustrated reference orbits](docs/chua-layer-cards.md) can be reconstructed from discrete data extracted from the original study. Each has its own setting of $\beta$. The figures show 32 sampled surfaces and two later examples with sparse coverage. [How the meshes were made](docs/chua-refined-atlas.md)

Try comparing [A04](docs/chua-layer-cards.md#a04) and [A01](docs/chua-layer-cards.md#a01). Count 25 voltage peaks on each, then follow the strands. A04’s displayed orbit is a $(2,5)$ torus knot. A01 is an unknot. [How knot type follows from voltage measurements](research/chua_layer_atlas/VOLTAGE.md)

![A04 family card showing its sampled stability region, periodic orbit, 25-peak voltage trace and knot diagram](docs/assets/chua-layer-cards/A04.png)

## The system and the question

The state consists of the two capacitor voltages $x,y$ and the inductor current $z$, all in dimensionless units. The classical atlas uses zero inductor loss ($\gamma=0$). The circuit studies below also treat positive loss. The diode characteristic $h$ has inner slope $m_0$, outer slope $m_1$ and breakpoints at $x=\pm1$.

```math
\dot x=\alpha(y-x-h(x)),\qquad \dot y=x-y+z,\qquad \dot z=-\beta y-\gamma z,
```

```math
h(x)=m_1x+\tfrac12(m_0-m_1)(|x+1|-|x-1|).
```

On the classical transect, $\alpha=9$, $m_0=-8/7$ and $m_1=-5/7$. Varying $\beta$ reveals windows in which periodic orbits attract. [Parameter conventions and survey methods](docs/methods.md#equations-and-parameter-conventions)

## Research questions

| Question | Where to start |
|---|---|
| Where do periodic windows accumulate? | [Infinitely many windows near a certified parameter](docs/chua-infinity-certificate.md) · [Numerical returns through 245 peaks](docs/chua-nested-returns.md) |
| Which attractors coexist, and what separates their basins? | [Hidden periodic coexistence](docs/chua-hidden-infinity-certificate.md) · [A certified local basin boundary](docs/chua-basin-and-coexistence.md) |
| Can two attracting orbits be linked? | [Proof of a non-split link between S02 and S08 at the same parameters](docs/chua-link-certificate.md) |
| When do all bounded trajectories approach the equilibrium set? | [Exact parameter criterion for all memoryless, locally Lipschitz diode laws](docs/chua-global-relaxation.md) |
| What happens at large $\alpha$? | [Quadratic scaling limit](docs/chua-scaling-structure.md) · [Finite-rate passage through a fold](docs/chua-dynamic-fold.md) |
| What can one capacitor voltage reveal? | [Mean voltage at symmetry breaking](docs/chua-symmetry-dc.md) · [Spectrum from diode crossings](docs/chua-diode-spectrum.md) · [Reconstruct the other two coordinates](docs/chua-voltage-reconstruction.md) |

### Hidden attractors in a lossy circuit

How precisely must a capacitor be charged to keep a trajectory near a saddle cycle? At one published circuit setting, bringing the initial voltage ten times closer to the threshold adds **2.899 turns** to the predicted residence. In numerical integrations the forecast gave the exact exit count for **23 of 24** starts and missed by one turn on the other. [Forecast, plot and numerical checks](docs/chua-saddle-residence.md) · [Published circuit, Figs. 9–10](https://doi.org/10.1007/s11071-022-08078-y)

The circuit reports also compare measured and predicted periods, test component tolerances and locate coexisting hidden cycles. [Circuit reports and data](docs/README.md#hidden-attractors-and-circuit-experiments)

## Reproducibility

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

[Start from a point on a section](results/chua-layer-forecast/README.md#start-with-one-orbit) · [Compute the knot and all card fields](results/chua-layer-forecast/README.md#reproduce-the-comparison) · [All reports](docs/README.md) · [Other CPU calculations](research/README.md) · [Recorded data](results/README.md) · [OpenCL survey](docs/methods.md)

## Background

My university coursework involved studying the Chua system by scanning two parameters. I spent months running calculations. I did not understand the subject very well, and my computer was weak. Much of the experience was simply waiting for another calculation to finish.

I decided to return to the problem and see whether there had been anything interesting hiding in it. This time I could use a GPU, vary three parameters, and look inside the shapes instead of just waiting for them to appear.

[MIT license](LICENSE) · [Third-party notices](THIRD_PARTY_NOTICES.md) · [Citation](CITATION.cff) · [Other dynamical systems](https://github.com/Griboedow/chaos-attractor-lab)
