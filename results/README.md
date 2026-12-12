# Chua’s circuit · Data and verification

[Atlas home](../README.md) · [FAQ](../docs/chua-faq.md) · [Research reports](../docs/README.md) · [Programs](../research/README.md) · [Reproduce a forecast](chua-layer-forecast/README.md)

**Have a gallery ID?** Look it up in the [34 illustrated cards](../docs/chua-layer-cards.md), then match `id` in the [reconstructed cycles](chua-layer-forecast/cards.json) and [predictions](chua-layer-forecast/accuracy.json). The files use different row orders. Keep the full decimal strings for narrow windows.

**Have your own parameters?** [Simulate a trajectory](../docs/chua-simulator.md) from a chosen initial state. For a candidate periodic orbit, [test a trial crossing](chua-layer-forecast/README.md#start-with-one-orbit) or [follow a selected branch](../docs/chua-layer-forecast.md). Several attracting cycles can share the same circuit settings.

[Orbit prediction](#orbit-prediction) · [Knots and links](#knots-and-links) · [Numerical atlas](#numerical-atlas) · [Stability and coexistence](#stability-and-coexistence) · [Circuit experiments](#circuit-experiments) · [GPU surveys and scaling](#gpu-surveys-and-scaling)

## Find a circuit or identify one

| Start with | Use |
|---|---|
| One word, many knots | [Exponential growth](chua-growth/EXPONENTIAL.md) · [Decode the strands](chua-growth/MARKER.md) · [Accumulation in β](chua-growth/LIMITS.md) |
| The scope of prediction | [Knot restrictions](chua-knot-range/README.md) · [Counting with a margin](chua-effective/README.md) · [Unrestricted bounds](chua-growth/UPPER.md) · [Computable coexistence](chua-computable/README.md) |
| A torus knot or genus | [Choose a knot](chua-torus/README.md) · [Stability width](chua-torus-width/README.md) · [Initial states](chua-torus-windows/README.md) · [Infinitely many at one setting](chua-torus-coexistence/README.md) |
| A knot diagram | [Finite census](chua-peak-knots/README.md) · [Predict the child from the parent](chua-doubled/README.md#predicting-the-child-knot-from-the-parent) |
| Two orbit records | [Compare layers](chua-global/README.md) · [Global classification](chua-global/CLASSIFICATION.md) · [Asymmetric partners](chua-partner/README.md) · [Symmetric sheets](chua-symmetric/README.md) · [Proof of infinity](chua-infinite-components/README.md) |
| A value of β | [Which cycles attract?](chua-global/SCAN.md) · [Four cycles together](chua-quartet/README.md) · [Period doubling](chua-doubled/README.md) |
| One family on a parameter scan | [Window widths and overlaps](chua-global-width/README.md) · [Finite width formula](chua-finite-width/README.md) · [Asymptotic prediction](chua-infinite-components/SCALING.md) |
| An orbit you want | [Inverse design](chua-design/README.md) · [Parameter tolerances](chua-robust/README.md) |
| A stability question | [Width from one marker](chua-width/README.md) · [Two 75-peak windows](chua-contrast/README.md) · [Minimum peak count](chua-stopping/README.md) |
| A voltage trace | [Estimate the parameters](chua-signal/README.md) · [Compare families](chua-genealogy/README.md) · [Test experimental plots](chua-lab/README.md) |

## Orbit prediction

The starting slice has α = 9, m₀ = −8/7, m₁ = −5/7 and γ = 0. Each example has its own β. A **marker** selects a point in a window by fixing a return multiplier. The forecast changes (α, m₀, m₁) by (0.006, −0.00035, 0.00027) and predicts the new β and period at that marker.

| What can I check? | Records and instructions |
|---|---|
| Which β gives a chosen peak count? | [115 verified examples](chua-peak-search/peaks.jsonl) indexed by `K`, including every integer from 3 to 110. [Replay the checks](chua-peak-search/README.md). |
| How wide is the window? | [Numerical widths by K](chua-layer-forecast/peak_windows.csv) and [events by orbit ID](chua-layer-forecast/forecast.csv). [How to interpret the edges](../research/chua_layer_atlas/WINDOWS.md). |
| How accurate is the forecast? | [Order 18](chua-layer-forecast/accuracy.json) covers the 34 cards and four extra examples. [Compare orders](chua-layer-forecast/errors.svg) or [check β and period](chua-layer-forecast/README.md#high-precision-forecasts) against independent interval enclosures at full displacement. |
| Can it fail? | Of [49 further examples](chua-layer-forecast/challenge.json), [48 reached the target](chua-layer-forecast/challenge-accuracy.json). For `word14_23` the [marked branch](../research/chua_layer_atlas/BRANCH.md) turns at 43.725085…% while the cycle still attracts. [First calculation](chua-layer-forecast/branch-path.json) · [Second calculation](chua-layer-forecast/continuation.json) |
| Does the peak count identify a cycle? | [Two attracting cycles](chua-layer-forecast/split.json) share their settings, itinerary and 11 peaks but differ in period. [Another cycle](chua-layer-forecast/peak-event.json) loses a peak while attracting. |

The endpoint checks bound errors at the tested settings. Showing that two solutions lie on the same continuous branch requires a separate argument, as for `word14_23`.

## Knots and links

For [A04](../docs/chua-layer-cards.md#a04), the gallery shows the member with `sign = -1`, a T(2,5) knot. The forecast CSV uses its mirror T(2,−5). Match the signed voltage range when comparing partners. The [gallery ranges](chua-layer-cards/cards.json) come from samples. The reconstructed extrema use interval bounds.

| Question | Records and instructions |
|---|---|
| What knot does a word predict? | [Two 55-peak examples](chua-word-prediction/pair-55.csv) · [Word and braid tests](chua-word-prediction/README.md) · [Voltage ranks](chua-layer-forecast/voltage_marked.jsonl) |
| Does the diagram represent the exact orbit? | [Numerical projections and sampling failure](chua-knot-atlas/README.md) · [Starting markers](chua-layer-forecast/isotopy_normalized.json) · [Shifted markers](chua-layer-forecast/shift-knots.json) · [Isotopy argument](../research/chua_layer_atlas/ISOTOPY.md) |
| Can attracting cycles be linked? | [Three pairs in the numerical search](chua-link-search/README.md) · [S02/S08 certificate](chua-link-certificate/README.md) · [Two daughter pairs](../research/chua_layer_atlas/LINKS.md) · [Four cycles and their sublinks in 105 numerical diagrams](chua-linked-attractors/README.md) |

## Numerical atlas

The 32 sampled families and two later examples give 34 reference entries. The meshes sample stability regions of continued families. [Catalogue conventions](../docs/terminology.md#parameter-regions-and-the-catalogue) explain why counts of entries, cycles and connected regions differ.

| What can I compare? | Records and instructions |
|---|---|
| Orbit, voltage and layer | [34 card sources](chua-layer-cards/README.md) · [Trajectory samples](chua-layer-forecast/orbits.json) · [32 mesh entries](chua-layer-atlas/family-catalog.csv) · [Mesh files and checks](chua-layer-atlas/README.md) |
| Early branch counts | [Bifurcation calculations](chua-layers/README.md) · [First numerical census and revised recurrence threshold](chua-layer-census/README.md) |
| New windows versus moving a known orbit | [Historical search for P75 and P85](chua-layer-prediction/README.md). The original P85 location forecast missed the window. The newer displacement test starts from an already identified P85 orbit. |
| Longer returns and missed predictions | [Transient amplification](chua-return-geometry/README.md) · [Three sequences and six width misses](chua-return-families/README.md) · [Nested returns through 245 peaks](chua-nested-returns/README.md) |
| Varying the diode slopes | [Plane](chua-slope-plane/README.md) · [Volumes](chua-slope-volumes/README.md) · [Continued families](chua-slope-families/README.md) · [Refined meshes and contact tests](chua-slope-refinement/README.md) · [Overlaps](chua-overlap-geometry/README.md) |

## Stability and coexistence

| What can I check? | Records and instructions |
|---|---|
| When must bounded trajectories approach equilibrium? | [Diode-independent criterion](../docs/chua-global-relaxation.md) · [Boundary sinusoid and numerical checks](chua-global-relaxation/checks.json) |
| Which attractors can a starting state reach? | [Coexisting and hidden cycles](chua-accessibility/README.md) · [Convergence sector and basin boundary](chua-hidden-boundary/README.md) · [Impulse thresholds and component tolerances](chua-followup/extended-studies.md) |
| Infinitely many windows or many cycles at one setting? | [Tangency certificate and rejected boxes](chua-layer-infinity/README.md) · [Local basin separation and coexistence](chua-basin-proof/README.md) · [Localization argument](../docs/chua-basin-and-coexistence.md) |
| Can infinitely many coexisting cycles be hidden? | [Second tangency and equilibrium exclusion](chua-followup/README.md) · [Hidden coexistence proof](../docs/chua-hidden-infinity-certificate.md) · [Independent replay](chua-followup/review/README.md) |
| What did Lean check? | [Formal statements](../formal/README.md) · [Numerical and formal audit](chua-proof-audit/README.md). Lean checks selected implications. The Chua interval computations and full coexistence arguments remain separate. |

## Circuit experiments

| What can I measure? | Records and instructions |
|---|---|
| A periodic voltage trace | [Recover the state](../docs/chua-voltage-reconstruction.md) from one voltage · [Sampling errors for 34 orbits](chua-voltage-reconstruction/sampling.csv) |
| Mean voltage and harmonics | [Symmetry breaking](../docs/chua-symmetry-dc.md) and [branch checks](chua-symmetry-dc/checks.json) · [Spectrum from crossings](../docs/chua-diode-spectrum.md) and [waveform measurements](chua-diode-spectrum/measurements.json) |
| Saddle period with inductor loss | [Component tolerances and trace comparisons](chua-saddle-period/README.md) · [Period enclosure](chua-saddle-period/interval.json) |
| Time near the saddle | [24 voltage launches](chua-saddle-residence/README.md) · [Predicted and observed exits](chua-saddle-residence/scores.csv) · [Preparation jitter versus continuing noise](chua-residence-noise/README.md) |
| Startup and coexistence | [Capacitor precharge](chua-precharge/README.md) · [Interval certificates for three hidden cycles at positive loss](chua-explicit-hidden/README.md) |

## GPU surveys and scaling

[Survey methods](../docs/methods.md) · [Experiment notes](../docs/experiment-notes.md) · [Checksums for the refined atlas](chua-layer-atlas/manifest.json)

| Study | Records and instructions |
|---|---|
| Original and detailed surveys | [Two 51³ scans](original/) · [81³ grids, 41³ zoom and β transects](detailed/) · [Long transients](../docs/chua-fold-passage.md) and [passage times](chua-fold-passage/passages.json) |
| Wider searches | [Historical survey](extent/) · [Expanded survey](expanded/) · [Missed-crossing diagnostic](expanded/reference_failure_diagnostic.json) · [Corrected full-field checks](expanded/independent_checks.json) |
| Large α | [Numerical study](../docs/chua-scaling-research.md) · [Scaling equations](../docs/chua-scaling-structure.md) · [Data including clock failures and resumptions](chua-scaling/) |
| Switching and delay | [Well switching](../docs/chua-fiber-switching.md) and [trajectory checks](chua-fiber-switching/switching.json) · [Slow passage](../docs/chua-dynamic-fold.md) and [forecasts and tests](chua-dynamic-fold/) |

**Historical correction.** A missed crossing invalidated the old reference method in `extent/event_resolved_checks.json`. Use the corrected full-field checks above. These finite-time surveys have checks at selected points. Quantitative convergence across the full survey remains open.

[Release v1.1.0](https://github.com/Griboedow/chua-gpu-atlas/releases/tag/v1.1.0) contains the original survey arrays, basin metadata, offline reports and browser checks. Verify the ZIP with `SHA256SUMS.txt`, extract it into the repository root and check individual files with `RESULTS_MANIFEST.json`.

For systems beyond Chua, see the [Chaos Attractor Lab data index](https://github.com/Griboedow/chaos-attractor-lab/blob/main/results/README.md).
