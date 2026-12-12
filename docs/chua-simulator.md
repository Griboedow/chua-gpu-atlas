# Chua’s circuit simulator

Simulate Chua’s double scroll or a periodic orbit. Set α, β, γ, both diode slopes and the initial state. Compare the phase portrait with the voltage trace and look for a repeating pattern.

[Open the interactive simulator](https://griboedow.github.io/research/chua-gpu-atlas/docs/chua-simulator.html#simulate) · [Parameter definitions](chua-faq.md#circuit-parameters) · [Orbit atlas](../README.md)

## Three experiments to try

| Choose | What to look for |
|---|---|
| [Double scroll](https://griboedow.github.io/research/chua-gpu-atlas/docs/chua-simulator.html?preset=scroll#simulate) | At the classical settings, start at (0.7, 0, 0). Follow a few turns around one lobe and watch the orbit switch sides. Try the zero start next. |
| [Four peaks](https://griboedow.github.io/research/chua-gpu-atlas/docs/chua-simulator.html?preset=four#simulate) | At β = 14.227785, start at (1, 0.044048, −0.153682). Count four voltage maxima and one upward crossing of zero in about 9.56544 time units. |
| [Right](https://griboedow.github.io/research/chua-gpu-atlas/docs/chua-simulator.html?preset=right#simulate), [left](https://griboedow.github.io/research/chua-gpu-atlas/docs/chua-simulator.html?preset=left#simulate) and [outer](https://griboedow.github.io/research/chua-gpu-atlas/docs/chua-simulator.html?preset=outer#simulate) | Keep all five circuit parameters fixed. Changing the initial capacitor voltages selects one of [three hidden attractors](chua-explicit-hidden.md). The two small cycles have the same period, about 2.08431. The large one takes about 1.94374. |

The first two use α = 9, m₀ = −8/7, m₁ = −5/7 and γ = 0. The double scroll uses β = 100/7. The last three use α = 8.41, β = 12.23, m₀ = −1.366, m₁ = −0.12 and γ = 0.0435. All times and states are dimensionless.

## Reading the result

- **Discard** sets the time allowed for transients to decay. **Show** sets the length of the trace after that. Increase both before interpreting a slow drift or an unusually long cycle.
- **A repeating trace** is a candidate period. The program compares three successive blocks of outward crossings at x = ±1. The sides and event counts must agree, and the outward speeds must be at least 10⁻⁶. Each section coordinate must recur within 10⁻⁸ and the times must agree to a relative tolerance of 10⁻⁸. A cycle that stays in one linear region can escape this test.
- **No repeat detected** leaves the long-term behavior open. A short record can contain a transient, a very long cycle or chaotic motion. [How to investigate chaos](chua-faq.md#does-a-double-scroll-prove-chaos)
- **Equilibria** solve the stationary equations. The local stability labels use the Routh–Hurwitz test on the linearization in the appropriate region. Near a degeneracy, the numerical test can be inconclusive. An attracting equilibrium can coexist with attracting cycles.

## Check a candidate orbit

For the four-peak example, the following commands start from the outward crossing at x = 1. Run them from the repository root with Python 3.12 and assertions enabled.

```sh
python -m pip install -r research/chua_word_prediction/requirements.txt
cd research/chua_layer_atlas
python section.py 4 14.227785 0.044048 -0.153682 --circuit=9,-8/7,-5/7 --level 26 >hit.json
python card.py hit.json --pd
```

The interval calculation gives a period starting with **9.56544384435006**. The orbit attracts, its inverted partner is distinct, and both are unknots. The [E06 reference marker](../research/chua_layer_atlas/README.md#one-forecast-from-scratch) has a slightly different β. Use the actual crossing and settings from your own run to check another candidate. A failed search is inconclusive.

## Numerical method and limits

The browser integrates the [three-segment model](chua-faq.md#which-equations-does-the-simulator-use) with positive α and β, nonnegative γ and finite diode slopes. Each region has an affine flow. The [integrator](https://github.com/Griboedow/griboedow.github.io/blob/main/static/chua-integrator.js) uses degree-18 Taylor steps, splits at detected switches and samples the displayed interval uniformly. The [equilibrium calculation](https://github.com/Griboedow/griboedow.github.io/blob/main/static/chua-equilibria.js) uses the same convention for the slopes.

The browser uses floating-point arithmetic. Nearby trajectories may diverge over time. Extremely fast motion, grazing contacts and small signals can defeat event detection. The calculation stops at a coordinate magnitude of 10⁶ or a budget of 750,000 steps. The interval solver above is separate and assumes γ = 0 and m₁ ≠ −1. The general [search guarantee](chua-layer-forecast.md#coverage-theorem-and-its-limits) has additional hypotheses. A trace alone cannot certify stability, chaos or a knot type.

[Frequently asked questions](chua-faq.md) · [Predict a parameter change](chua-layer-forecast.md) · [Compare the 34 reference orbits](chua-layer-cards.md#choose-a-family)
