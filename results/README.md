# Recorded evidence

## Check a layer forecast

Read the [branch selection and prediction rule](../docs/chua-layer-forecast.md) or [run the checks](chua-layer-forecast/README.md). The [34 illustrated cards](../docs/chua-layer-cards.md) provide a reference set. The forecast tests also change the circuit parameters.

| Question | What to compare |
|---|---|
| Can the method recover a known card? | Compare the [original records](chua-layer-cards/cards.json) with the [reconstructions](chua-layer-forecast/cards.json) by ID. The signed voltage range selects the displayed partner. For [A04](../docs/chua-layer-cards.md#a04) this is `sign = -1`, with knot T(2,5). The CSV lists its mirror T(2,−5). |
| Where does P85 move? | In [forecast.csv](chua-layer-forecast/forecast.csv), compare `predicted_beta` with the independent enclosure `shift_marker`. The predicted decimal 14.324583158582378 also passes a separate attraction check. |
| Can one itinerary give two periods at the same circuit settings? | [Two attracting cycles](chua-layer-forecast/split.json) share the itinerary, 11 peaks and three upward returns. Their periods round to 28.31877 and 28.33159. |
| Can a stable orbit lose a peak? | Find `word14_3` in the [additional tests](chua-layer-forecast/challenge.json) and inspect the [local proof](chua-layer-forecast/peak-event.json) of a change from 14 peaks to 13. |

The [research guide](../docs/research-guide.md) explains the evidence for the other studies. The historical release supplies the larger survey arrays.

## Analytical predictions and tests

| Data | Comparison |
|---|---|
| [Global convergence](chua-global-relaxation/) | Predicted wells, a neutral sinusoid on the boundary and the fraction of the scaling scan covered by the theorem |
| [DC voltage](chua-symmetry-dc/) | Parent-cycle forecasts against the means, periods, section gaps and multipliers of the daughter cycles |
| [Voltage spectra](chua-diode-spectrum/) | Fourier coefficients from affine flights against two independent integrations of the waveform |
| [Finite-rate fold passage](chua-dynamic-fold/) | The leading Airy forecasts, their misses and five held-out tests of a section-specific correction |

## Positive-loss circuit

| Data | Contents |
|---|---|
| [Saddle-cycle period](chua-saddle-period/) | Full tolerance-box enclosure, sampled voltage returns and relative peak spacing in the published traces |
| [Saddle residence](chua-saddle-residence/) | Forecasts recorded before integration, measured exit counts and full-field checks |
| [Capacitor precharge](chua-precharge/) | Component settings, launch voltages and finite-time outcomes |
| [Hidden periodic coexistence](chua-explicit-hidden/) | Common parameter interval, enclosed cycles and exclusion of equilibrium neighborhoods |
| [Residence with noise](chua-residence-noise/README.md) | Exit distributions for preparation jitter and per-return disturbances |

## Parameter atlas

- [Fold passages](chua-fold-passage/) measure transient durations outside three periodic windows. [Waveform sampling](chua-voltage-reconstruction/) compares one-voltage reconstruction errors for all 34 reference families.
- [S02/S08 link certificate](chua-link-certificate/) connects two exact periodic orbits to their polygonal link. [Large-α switching](chua-fiber-switching/) compares frozen response thresholds with the recorded finite-α trajectory.
- [`chua-link-search/`](chua-link-search/README.md): three non-split numerical attracting pairs with zero linking number, 20 diagram checks, interval certificates for all six cycles, retained negative searches and a common-coordinate viewer. See the [linked-pair report](../docs/chua-link-search.md).
- [`chua-linked-attractors/`](chua-linked-attractors/README.md): four simultaneous cycles, all 15 sublinks, 105 numerical diagrams, analytic link controls, independent integrations and an interactive 3D viewer. All configurations at this tested parameter point are unlinks; see the [joint-link report](../docs/chua-linked-attractors.md).

- [`chua-nested-returns/`](chua-nested-returns/README.md): six 105/175/245-peak cycles near two continued 35-peak saddles, frozen forecasts, independent reconstruction, negative controls, block shadowing and retained fixed-coordinate model errors. See the [nested-return report](../docs/chua-nested-returns.md).

- [`chua-return-families/`](chua-return-families/README.md): two additional sequences with six new cycle roots, frozen forecasts including six width misses, localized contraction, saddle companions, nonlinear return samples and independent numerical controls. See the [three-sequence comparison](../docs/chua-return-families.md).

- [`chua-return-geometry/`](chua-return-geometry/README.md): transverse response of all 34 displayed references and two longer test cycles, same-parameter saddle companions, nonlinear return samples, six prospective forecasts, precision repeats, independent integrations and retained failures. See the [return-geometry report](../docs/chua-return-geometry.md).

- [`chua-layer-cards/`](chua-layer-cards/README.md): the data associations and reproduction instructions for the 34 combined layer, orbit, knot and waveform cards. This presentation reuses the existing numerical records.

- [`chua-knot-atlas/`](chua-knot-atlas/README.md): 34 reconstructed periodic representatives, 108 projection/resolution checks, five numerical knot types, explicit summand identifications, exact Alexander calculations and a retained sampling failure. See the [knot report](../docs/chua-knot-atlas.md).

- [`chua-followup/`](chua-followup/README.md): 48 held-out slope-window tests, impulse-boundary certificates and delay predictions, hidden-region searches, a 140/160-digit tangency certificate and parameter-uniform equilibrium exclusion. See the [combined study](../docs/chua-prediction-and-hidden-coexistence.md) and [infinite hidden-coexistence proof](../docs/chua-hidden-infinity-certificate.md).

- [`chua-hidden-boundary/`](chua-hidden-boundary/README.md): exact storage identities and interval coefficients for a global-convergence sector; a saddle/sink certificate, numerical local basin separator, two centre-contact predictions and partial Lean verification. See [the report](../docs/chua-hidden-boundary.md).

- [`chua-accessibility/`](chua-accessibility/README.md): interval certificates for four coexisting cycles, two hidden-cycle examples and a global-convergence sector; independent solver checks, preserved unresolved basin screens, prediction follow-ups and a component-tolerance experiment. See [the report](../docs/chua-accessibility.md).

- [`chua-basin-proof/`](chua-basin-proof/README.md): complete 80/100-digit exit-strip covers, independent controls and the audit accompanying local basin separation and infinite periodic coexistence.
- [`chua-proof-audit/`](chua-proof-audit/README.md): recomputed tangency hypotheses, a Lean-checked stationary-zero existence statement, source hashes, axiom reports and rejection controls. The [coexistence audit](../docs/chua-coexistence-audit.md) documents the formal scope; the later localization proof completes the infinite-coexistence application.

- [`chua-layer-infinity/`](chua-layer-infinity/README.md): interval certificates at 80 and 100 digits, two rejected parameter boxes, independent local/global derivative controls, a reconstructed numerical center and two figures. The [proof report](../docs/chua-infinity-certificate.md) derives an infinite cascade from the certified quadratic tangency.

- [`chua-layer-prediction/`](chua-layer-prediction/README.md): forecasts published before the 75/85-peak search, 55/75-digit orbit checks, independent full-field controls, preserved forecast and numerical failures, the preliminary organizing geometry, a 34-entry reference registry and five scientific figures. See [the prediction report](../docs/chua-layer-prediction.md).

- [`chua-layer-atlas/`](../docs/chua-refined-atlas.md): the 32-family mesh snapshot, registry, branch relationships, continuation checks, dense README view and [file manifest](chua-layer-atlas/manifest.json).

- [`chua-slope-plane/`](../docs/chua-slope-plane.md), [`chua-slope-volumes/`](../docs/chua-slope-volumes.md), [`chua-slope-families/`](../docs/chua-slope-families.md): sampled slope sections and volumes, continued families and basin controls.

- [`chua-slope-refinement/`](chua-slope-refinement/README.md): four 41 × 41 family meshes, 161 recovered P7 nodes, diode-contact curves, a local duration prediction, preserved unsuccessful controls, twelve branch-switch checks and finer-grid interpolation errors. See [the report](../docs/chua-slope-refinement.md).

- [`chua-overlap-geometry/`](chua-overlap-geometry/README.md): symmetry-resolved P5/P7 coexistence, 18 contact curves, projection extrema, checked two-/three-/four-cycle examples, predictive tests, six figures and a self-contained visual guide. See [the research note](../docs/chua-overlap-geometry.md).

- `original/`: two 51³ scans, reference trajectories and eight numerical validation checks.
- `detailed/`: two 81³ grids, 41³ local zoom, beta transects, example regimes, connectivity summaries and independent validation.
- `expanded/`: adaptive solver controls, expanded-scout settings, coordinate extrema and corrected full-field DOP853 checks.
- `extent/`: wide-scout settings, repeated-candidate interpretation, per-parameter seed mapping and historical v1.0 affine-branch event checks (superseded; see correction below).

The large basin metadata, complete NPZ arrays, all offline interactive reports and browser-check records are in [release v1.1.0](https://github.com/Griboedow/chua-gpu-atlas/releases/tag/v1.1.0). Extract the archive into the repository root. Its internal `RESULTS_MANIFEST.json` provides per-file SHA-256 hashes; `SHA256SUMS.txt` verifies the ZIP itself.

The original, detailed, expanded and extent surveys are finite-time numerical experiments. The old affine-branch CPU reference in `extent/event_resolved_checks.json` has been superseded after a missed-crossing failure at a distant point. Those files are historical evidence, not definitive reference values; use the new full-field checks under `expanded/`. Quantitative convergence over the entire cloud is not established. See the main README and methods for interpretation.

- `chua-scaling/`: fixed-slope alpha/kappa sections, preserved clock failures and compensated-clock resumptions, CPU spectra/sections, affine-transient counterexample and frozen-fiber controls. See [the numerical report](../docs/chua-scaling-research.md) and [the structural note](../docs/chua-scaling-structure.md).

## Exploratory searches beyond Chua

These datasets and their independent Python/OpenCL implementations now live in [Chaos Attractor Lab](https://github.com/Griboedow/chaos-attractor-lab). See its [results index](https://github.com/Griboedow/chaos-attractor-lab/blob/main/results/README.md) and [findings overview](https://github.com/Griboedow/chaos-attractor-lab/blob/main/docs/research-findings.md). Chua datasets and all parameter-scaling work remain in this repository. Original historical commits are unchanged.
