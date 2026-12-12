# Chua’s circuit · Programs

[Atlas home](../README.md) · [Research reports](../docs/README.md) · [Data and verification](../results/README.md) · [Reproduce a forecast](../results/chua-layer-forecast/README.md)

**Start with [one forecast from scratch](chua_layer_atlas/README.md#one-forecast-from-scratch).** Give the solver an approximate crossing. It finds a four-peak orbit, identifies its knot, predicts the new β after a change to the circuit and checks the prediction. This example runs on the CPU.

[Orbit prediction](#orbit-prediction) · [Knots and links](#knots-and-links) · [Numerical atlas](#numerical-atlas) · [Stability and coexistence](#stability-and-coexistence) · [Circuit experiments](#circuit-experiments) · [GPU surveys and scaling](#gpu-surveys-and-scaling)

## Find a circuit or identify one

| Start with | Use |
|---|---|
| One word, many knots | [Exponential growth](../results/chua-growth/EXPONENTIAL.md) · [Decode the strands](../results/chua-growth/MARKER.md) · [Accumulation in β](../results/chua-growth/LIMITS.md) |
| The scope of prediction | [Knot restrictions](../results/chua-knot-range/README.md) · [Counting with a margin](../results/chua-effective/README.md) · [Unrestricted bounds](../results/chua-growth/UPPER.md) · [Computable coexistence](../results/chua-computable/README.md) |
| A torus knot or genus | [Choose a knot](../results/chua-torus/README.md) · [Stability width](../results/chua-torus-width/README.md) · [Initial states](../results/chua-torus-windows/README.md) · [Infinitely many at one setting](../results/chua-torus-coexistence/README.md) |
| A knot diagram | [Finite census](../results/chua-peak-knots/README.md) · [Predict the child from the parent](../results/chua-doubled/README.md#predicting-the-child-knot-from-the-parent) |
| Two orbit records | [Compare layers](../results/chua-global/README.md) · [Global classification](../results/chua-global/CLASSIFICATION.md) · [Asymmetric partners](../results/chua-partner/README.md) · [Symmetric sheets](../results/chua-symmetric/README.md) · [Proof of infinity](../results/chua-infinite-components/README.md) |
| A value of β | [Which cycles attract?](../results/chua-global/SCAN.md) · [Four cycles together](../results/chua-quartet/README.md) · [Period doubling](../results/chua-doubled/README.md) |
| One family on a parameter scan | [Window widths and overlaps](../results/chua-global-width/README.md) · [Finite width formula](../results/chua-finite-width/README.md) · [Asymptotic prediction](../results/chua-infinite-components/SCALING.md) |
| An orbit you want | [Inverse design](../results/chua-design/README.md) · [Parameter tolerances](../results/chua-robust/README.md) |
| A stability question | [Width from one marker](../results/chua-width/README.md) · [Two 75-peak windows](../results/chua-contrast/README.md) · [Minimum peak count](../results/chua-stopping/README.md) |
| A voltage trace | [Estimate the parameters](../results/chua-signal/README.md) · [Compare families](../results/chua-genealogy/README.md) · [Test experimental plots](../results/chua-lab/README.md) |

## Orbit prediction

The [solver guide](chua_layer_atlas/README.md) follows the [prediction rule](../docs/chua-layer-forecast.md) from a section crossing to a verified endpoint. To inspect just the orbit at a given β, run the following from the repository root on Linux with Python 3.12 and assertions enabled.

```sh
python -m pip install -r research/chua_word_prediction/requirements.txt
python research/chua_layer_atlas/section.py 4 14.227785 0.044048 -0.153682 --level 26 >/tmp/hit.json
python research/chua_layer_atlas/card.py /tmp/hit.json --pd
```

[section.py](chua_layer_atlas/section.py) takes the peak count, β and trial coordinates $(y,z)$ on the outward section $x=1$. [card.py](chua_layer_atlas/card.py) reports a period near 9.56544, one upward crossing of $x=0$ per period and two inversion-related unknots. To use your own lossless circuit, pass the absolute settings to `section.py` as `--circuit=9,-8/7,-5/7`, replacing these values with α, m₀ and m₁. The [simulator](../docs/chua-simulator.md) supplies a trial crossing when it detects a repeat. Add `--samples 96` to `card.py` for 96 numerical samples per flight.

| Task | Programs and instructions |
|---|---|
| Find a cycle by peak count | [Search for candidates](chua_peak_search/search.py) · [Verify the examples](../results/chua-peak-search/README.md) |
| Predict a new setting | [Generate starting points from integer inputs](chua_layer_atlas/seeds.py) · [Forecast and verify β and period](chua_layer_atlas/accuracy.py) · [Reproduce P85](../results/chua-layer-forecast/README.md#high-precision-forecasts) |
| Locate a window | [Continue the chosen branch](chua_layer_atlas/atlas.py) · [Check the interpretation of the width](chua_layer_atlas/WINDOWS.md) · [Investigate a turning point](chua_layer_atlas/BRANCH.md) |
| Compare [return maps](../docs/chua-return-geometry.md) | [Reconstruct the transverse response](study_chua_return_geometry.py) · [Check the gain and companion cycles](../results/chua-return-geometry/README.md) · [Compare three sequences](../docs/chua-return-families.md) and [replay their tests](../results/chua-return-families/README.md) |
| Predict longer cycles | [Compute block returns](chua_block_return.py) · [Test nested returns](../docs/chua-nested-returns.md) · [Inspect the frozen predictions and misses](../results/chua-nested-returns/README.md) |

## Knots and links

[Select a torus knot](chua_torus_width/design.py) with `python research/chua_torus_width/design.py 17 35`. [Recompute its window](../results/chua-torus-windows/README.md#reproduce) or [verify the uniform bounds](../results/chua-torus-width/README.md#reproduce) for every long passage. The [proof guide](../results/chua-torus/README.md#why-it-works) links the return geometry, braid calculation and coexistence theorem.

A knot describes one orbit in state space. A link describes several orbits at the same circuit settings. The [exact diagram checks](chua_layer_atlas/ISOTOPY.md) connect the continuous trajectory to a polygon. The earlier projections use sampled trajectories.

| Task | Programs and instructions |
|---|---|
| Recover a knot | [Predict from a word](../results/chua-word-prediction/README.md) · [Use voltage ranks](chua_layer_atlas/VOLTAGE.md) · [Check the polygon](chua_layer_atlas/check_isotopy.py) |
| Repeat the [numerical knot study](../docs/chua-knot-atlas.md) | [Reconstruct orbits](reconstruct_chua_knot_orbits.py) · [Extract diagrams](chua_knot_diagrams.py) · [Check sampling and invariants](../results/chua-knot-atlas/README.md) |
| Search for [linked pairs](../docs/chua-link-search.md) | [Screen pairs](search_chua_links.py) · [Follow asymmetric daughters](probe_chua_knotted_daughters.py) · [Check the witnesses and diagrams](../results/chua-link-search/README.md) |
| Certify a link | [Verify S02/S08](certify_chua_knot.py) · [Read the proof](../docs/chua-link-certificate.md) · [Construct joint diagrams directly from the flow](chua_layer_atlas/LINKS.md) |
| Classify sublinks of [four coexisting cycles](../docs/chua-linked-attractors.md) | [Generate configurations](study_chua_linked_attractors.py) · [Compute Jones polynomials and Gauss integrals](chua_link_diagrams.py) · [Replay reductions and render the viewer](../results/chua-linked-attractors/README.md) |

## Numerical atlas

The [refined atlas](../docs/chua-refined-atlas.md) samples stability regions of 32 families. Two later reference orbits bring the [illustrated gallery](../docs/chua-layer-cards.md) to 34 entries.

| Task | Programs and instructions |
|---|---|
| Rebuild the mesh | [Build the family registry](build_chua_family_registry.py) · [Refine sheets](refine_chua_sheets.py) · [Audit and regenerate the atlas](../results/chua-layer-atlas/README.md) |
| Recover thin windows | [Freeze estimates](predict_chua_layers.py) · [Verify predictions](verify_chua_layer_predictions.py) · [Review the 75- and 85-peak searches](../results/chua-layer-prediction/README.md) |
| Vary the diode slopes | [Scan sections](scan_chua_slope_plane.py) and [volumes](../docs/chua-slope-volumes.md) · [Continue families](continue_chua_slope_families.py) · [Check refinements and contacts](../results/chua-slope-refinement/README.md) |
| Separate overlapping families | [Resolve symmetry partners](resolve_chua_overlap_geometry.py) · [Reproduce coexistence checks](../results/chua-overlap-geometry/README.md) |
| Render the cards | [Join mesh, orbit and knot records](render_chua_layer_cards.py) · [Encode WebP or MP4](encode_chua_layer_media.py) · [Verify the frames](../results/chua-layer-cards/README.md) |

## Stability and coexistence

Use the [study guide](../docs/research-guide.md) to distinguish numerical controls, interval proofs and the implications checked in Lean. The interval calculations can run separately from the original GPU surveys.

| Task | Programs and instructions |
|---|---|
| Test [global convergence](../docs/chua-global-relaxation.md) | [Classify parameters and replay the boundary and basin tests](chua_global_relaxation.py) |
| Check [accessibility](../docs/chua-accessibility.md) | [Enclose four cycles](certify_chua_coexisting_cycles.py) · [Exclude equilibrium neighborhoods](certify_chua_hidden_cycle.py) · [Check all six examples and component constraints](../results/chua-accessibility/README.md) |
| Study the [global sector and basins](../docs/chua-hidden-boundary.md) | [Derive the storage identities](derive_chua_global_sector.py) · [Enclose the saddle](certify_chua_basin_saddle.py) · [Check identities and numerical results](../results/chua-hidden-boundary/README.md) |
| Verify [window accumulation](../docs/chua-infinity-certificate.md) | [Enclose event maps](chua_interval_map.py) and [their composition](chua_interval_connection.py) · [Certify the tangency](certify_chua_homoclinic_tangency.py) · [Replay derivative and shifted-box controls](../results/chua-layer-infinity/README.md) |
| Verify [local basin separation and coexistence](../docs/chua-basin-and-coexistence.md) | [Cover saddle exit strips](certify_chua_basin_separator.py) · [Audit the local hypotheses](audit_chua_local_results.py) · [Repeat the interval checks](../results/chua-basin-proof/README.md) |
| Review the [coexistence argument](../docs/chua-coexistence-audit.md) | [Check the Lean project](../formal/README.md) with [check_chua_formal.py](check_chua_formal.py) · [Inspect axiom dependencies and rejection tests](../results/chua-proof-audit/README.md) |
| Test hidden coexistence and excitation | [Certify a second tangency](certify_chua_hidden_tangency.py) and [uniform exclusion](certify_chua_hidden_neighborhoods.py) · [Reproduce impulse and slope predictions](../results/chua-followup/README.md) · [Check finite pulses and parameter boxes](../results/chua-followup/extended-studies.md) |

## Circuit experiments

| Task | Programs and instructions |
|---|---|
| Predict [saddle residence](../docs/chua-saddle-residence.md) | [Replay the voltage forecasts and full-field integration](observed_saddle_validate.py). Add `--figure` for the plot. |
| Bound the [physical saddle period](../docs/chua-saddle-period.md) | [Vary the components over the measured ranges](chua_saddle_period_bound.py) |
| Vary the [capacitor precharge](../docs/chua-precharge.md) | [Sweep launch voltages and component values](chua_precharge.py) · [Compare startup jitter and continuing noise](chua_residence_noise.py) |
| Verify [three hidden cycles](../docs/chua-explicit-hidden.md) | [Enclose the cycles](explicit_hidden_cycles.py) · [Check capacitor-only starts](explicit_hidden_starts.py) |
| Reconstruct the state from [one voltage trace](../docs/chua-voltage-reconstruction.md) | [Recover the other coordinates or replay the 34 examples](chua_voltage_reconstruction.py) |
| Estimate the [mean voltage at symmetry breaking](../docs/chua-symmetry-dc.md) | [Predict from the parent](predict_chua_symmetry_dc.py) · [Measure the daughters](check_chua_symmetry_dc.py) |
| Predict the [voltage spectrum](../docs/chua-diode-spectrum.md) | [Use diode crossings](predict_chua_diode_spectrum.py) · [Integrate the waveform](check_chua_diode_spectrum.py) |

## GPU surveys and scaling

| Task | Programs and instructions |
|---|---|
| Repeat the parameter surveys | [Survey tools](../survey/README.md) · [OpenCL installation and runs](../docs/methods.md) · [Interpret the scans](../docs/experiment-notes.md) |
| Follow the [quadratic scaling limit](../docs/chua-scaling-structure.md) | [Run the GPU survey](chua_scaling_gpu.py) · [Check the clock and CPU integrations](../docs/chua-scaling-research.md#reproduction-and-evidence) |
| Test [well switching at large α](../docs/chua-fiber-switching.md) | [Compare frozen and observed thresholds](chua_fiber_switching.py) |
| Study [passage near a fold](../docs/chua-fold-passage.md) | [Follow transients outside three windows](chua_fold_passage.py) · [Compute a section correction](predict_chua_section_delay.py) · [Check five settings](check_chua_section_delay.py) against the [finite-rate prediction](../docs/chua-dynamic-fold.md) |

### Check the published files

Run `python research/manifest_refined_chua_atlas.py --check` from the repository root to verify the files listed in the [manifest](../results/chua-layer-atlas/manifest.json). For the historical field renaming, [check_chua_schema.py](check_chua_schema.py) compares records, arrays and mathematical blocks with earlier Git revisions. That audit needs the referenced history.
