# Chua’s circuit · Programs

[Atlas](../README.md) · [Study guide](../docs/README.md) · [Data and certificates](../results/README.md) · [Verify the checkout](#check-the-published-files)

Run the examples from the repository root with Python 3.12 and assertions enabled. The first three commands need only the standard library.

~~~sh
python research/chua_growth/capacity.py 15 --rank 500
python research/chua_layer_atlas/scan.py --beta 14.31101908580433116096602669590494
python research/chua_computable/search.py
~~~

These [decode a knot message](../results/chua-growth/CAPACITY.md), [look up verified windows](../results/chua-global/SCAN.md) and [check the common parameter prefix](../results/chua-computable/README.md#replay). The last command does not compute a full infinite-coexistence parameter.

## Choose a calculation

| Task | Where to start |
|---|---|
| Compute an orbit and its diagram | [Trial crossing](#orbit-prediction) · [Solver and examples](chua_layer_atlas/README.md) · [Verify the 85-peak forecast](../results/chua-layer-forecast/README.md#high-precision-forecasts) |
| Count layers and knots | [Growth and codes](chua_growth/) · [Bounds at a chosen margin](chua_effective/net.py) · [Diagrams from ordered points](chua_knot_range/mode_diagrams.py) |
| Set a target contraction | [Calculator](chua_effective/rate.py) · [Stability proof and commands](../results/chua-effective/README.md#choosing-the-attraction-rate) |
| Reproduce a finite comparison | [Global components](../results/chua-global/README.md#how-to-check-the-answer) · [Knots and links](#knots-and-links) · [Meshes](#numerical-atlas) |
| Reproduce a circuit experiment | [Stability and coexistence](#stability-and-coexistence) · [Measurements](#circuit-experiments) · [GPU surveys](#gpu-surveys-and-scaling) |

## Environments and commands

Use [requirements.txt](../requirements.txt) for the CPU orbit and knot solver. The [certificate environment](requirements/certificate.txt) includes interval and symbolic tools. For the original OpenCL surveys install [survey/requirements.txt](../survey/requirements.txt) and a suitable driver. Individual studies document their extra packages.

The numerical studies share routines across folders. Launch these as modules from the repository root, for example `python -m research.chua_basins.chua_global_relaxation --classify 9 25 0`. The following directories replace the former flat list of scripts. The filenames are unchanged. Existing study records with old script hashes refer to [their original paths](https://github.com/Griboedow/chua-gpu-atlas/tree/8617765ae628f7deabf0d848b4d3e7249ca9a45c/research).

| Subject | Modules |
|---|---|
| Cycle continuation | [Affine flights and tangencies](chua_flights/) · [Window predictions](chua_forecasts/) · [Long returns](chua_returns/) |
| Numerical layers | [Meshes and census](chua_meshes/) · [Slope scans](chua_slopes/) · [Illustrated cards](chua_cards/) |
| Coexistence | [Basins](chua_basins/) · [Hidden cycles](chua_hidden/) · [Excitation](chua_excitation/) |
| Geometry and measurements | [Knots and links](chua_links/) · [Circuit experiments](chua_circuits/) · [Scaling](chua_scaling/) |


For the original numerical studies, [export the census](chua_meshes/export_chua_census.py), [measure hidden lobes](chua_hidden/study_chua_hidden_lobes.py) or [locate connections](chua_hidden/locate_chua_hidden_connections.py).

## Orbit prediction

The [solver guide](chua_layer_atlas/README.md) follows the [prediction rule](../docs/chua-layer-forecast.md) from a section crossing to a verified endpoint. To inspect just the orbit at a given β, run the following from the repository root on Linux with Python 3.12 and assertions enabled.

```sh
python -m pip install -r requirements.txt
python research/chua_layer_atlas/section.py 4 14.227785 0.044048 -0.153682 --level 26 >/tmp/hit.json
python research/chua_layer_atlas/card.py /tmp/hit.json --pd
```

[section.py](chua_layer_atlas/section.py) takes the peak count, β and trial coordinates $(y,z)$ on the outward section $x=1$. [card.py](chua_layer_atlas/card.py) reports a period near 9.56544, one upward crossing of $x=0$ per period and two inversion-related unknots. To use your own lossless circuit, pass the absolute settings to `section.py` as `--circuit=9,-8/7,-5/7`, replacing these values with α, m₀ and m₁. The [simulator](../docs/chua-simulator.md) supplies a trial crossing when it detects a repeat. Add `--samples 96` to `card.py` for 96 numerical samples per flight.

| Task | Programs and instructions |
|---|---|
| Find a cycle by peak count | [Search for candidates](chua_peak_search/search.py) · [Verify the examples](../results/chua-peak-search/README.md) |
| Predict a new setting | [Generate starting points from integer inputs](chua_layer_atlas/seeds.py) · [Forecast and verify β and period](chua_layer_atlas/accuracy.py) · [Reproduce P85](../results/chua-layer-forecast/README.md#high-precision-forecasts) |
| Locate a window | [Continue the chosen branch](chua_layer_atlas/atlas.py) · [Check the interpretation of the width](chua_layer_atlas/WINDOWS.md) · [Investigate a turning point](chua_layer_atlas/BRANCH.md) |
| Compare [return maps](../docs/chua-return-geometry.md) | [Reconstruct the transverse response](chua_returns/study_chua_return_geometry.py) · [Check the gain and companion cycles](../results/chua-return-geometry/README.md) · [Compare three sequences](../docs/chua-return-families.md) and [replay their tests](../results/chua-return-families/README.md) |
| Predict longer cycles | [Compute block returns](chua_returns/chua_block_return.py) · [Test nested returns](../docs/chua-nested-returns.md) · [Inspect the frozen predictions and misses](../results/chua-nested-returns/README.md) |

## Knots and links

[Select a torus knot](chua_torus_width/design.py) with `python research/chua_torus_width/design.py 17 35`. [Recompute its window](../results/chua-torus-windows/README.md#reproduce) or [verify the uniform bounds](../results/chua-torus-width/README.md#reproduce) for every long passage. The [proof guide](../results/chua-torus/README.md#why-it-works) links the return geometry, braid calculation and coexistence theorem.

A knot describes one orbit in state space. A link describes several orbits at the same circuit settings. The [exact diagram checks](chua_layer_atlas/ISOTOPY.md) connect the continuous trajectory to a polygon. The earlier projections use sampled trajectories.

| Task | Programs and instructions |
|---|---|
| Recover a knot | [Predict from a word](../results/chua-word-prediction/README.md) · [Use voltage ranks](chua_layer_atlas/VOLTAGE.md) · [Check the polygon](chua_layer_atlas/check_isotopy.py) |
| Repeat the [numerical knot study](../docs/chua-knot-atlas.md) | [Reconstruct orbits](chua_links/reconstruct_chua_knot_orbits.py) · [Extract diagrams](chua_links/chua_knot_diagrams.py) · [Check sampling and invariants](../results/chua-knot-atlas/README.md) |
| Search for [linked pairs](../docs/chua-link-search.md) | [Screen pairs](chua_links/search_chua_links.py) · [Follow asymmetric daughters](chua_links/probe_chua_knotted_daughters.py) · [Check the witnesses and diagrams](../results/chua-link-search/README.md) |
| Certify a link | [Verify S02/S08](chua_links/certify_chua_knot.py) · [Read the proof](../docs/chua-link-certificate.md) · [Construct joint diagrams directly from the flow](chua_layer_atlas/LINKS.md) |
| Classify sublinks of [four coexisting cycles](../docs/chua-linked-attractors.md) | [Generate configurations](chua_links/study_chua_linked_attractors.py) · [Compute Jones polynomials and Gauss integrals](chua_links/chua_link_diagrams.py) · [Replay reductions and render the viewer](../results/chua-linked-attractors/README.md) |

## Numerical atlas

The [refined atlas](../docs/chua-refined-atlas.md) samples stability regions of 32 families. Two later reference orbits bring the [illustrated gallery](../docs/chua-layer-cards.md) to 34 entries.

| Task | Programs and instructions |
|---|---|
| Rebuild the mesh | [Build the family registry](chua_meshes/build_chua_family_registry.py) · [Refine sheets](chua_meshes/refine_chua_sheets.py) · [Audit and regenerate the atlas](../results/chua-layer-atlas/README.md) |
| Recover thin windows | [Freeze estimates](chua_forecasts/predict_chua_layers.py) · [Verify predictions](chua_forecasts/verify_chua_layer_predictions.py) · [Review the 75- and 85-peak searches](../results/chua-layer-prediction/README.md) |
| Vary the diode slopes | [Scan sections](chua_slopes/scan_chua_slope_plane.py) and [volumes](../docs/chua-slope-volumes.md) · [Continue families](chua_slopes/continue_chua_slope_families.py) · [Check refinements and contacts](../results/chua-slope-refinement/README.md) |
| Separate overlapping families | [Resolve symmetry partners](chua_slopes/resolve_chua_overlap_geometry.py) · [Reproduce coexistence checks](../results/chua-overlap-geometry/README.md) |
| Render the cards | [Join mesh, orbit and knot records](chua_cards/render_chua_layer_cards.py) · [Encode WebP or MP4](chua_cards/encode_chua_layer_media.py) · [Verify the frames](../results/chua-layer-cards/README.md) |

## Stability and coexistence

Use the [study guide](../docs/research-guide.md) to distinguish numerical controls, interval proofs and the implications checked in Lean. The interval calculations can run separately from the original GPU surveys.

| Task | Programs and instructions |
|---|---|
| Test [global convergence](../docs/chua-global-relaxation.md) | [Classify parameters and replay the boundary and basin tests](chua_basins/chua_global_relaxation.py) |
| Check [accessibility](../docs/chua-accessibility.md) | [Enclose four cycles](chua_basins/certify_chua_coexisting_cycles.py) · [Exclude equilibrium neighborhoods](chua_basins/certify_chua_hidden_cycle.py) · [Check all six examples and component constraints](../results/chua-accessibility/README.md) |
| Study the [global sector and basins](../docs/chua-hidden-boundary.md) | [Derive the storage identities](chua_basins/derive_chua_global_sector.py) · [Enclose the saddle](chua_basins/certify_chua_basin_saddle.py) · [Check identities and numerical results](../results/chua-hidden-boundary/README.md) |
| Verify [window accumulation](../docs/chua-infinity-certificate.md) | [Enclose event maps](chua_flights/chua_interval_map.py) and [their composition](chua_flights/chua_interval_connection.py) · [Certify the tangency](chua_flights/certify_chua_homoclinic_tangency.py) · [Replay derivative and shifted-box controls](../results/chua-layer-infinity/README.md) |
| Verify [local basin separation and coexistence](../docs/chua-basin-and-coexistence.md) | [Cover saddle exit strips](chua_basins/certify_chua_basin_separator.py) · [Audit the local hypotheses](chua_basins/audit_chua_local_results.py) · [Repeat the interval checks](../results/chua-basin-proof/README.md) |
| Review the [coexistence argument](../docs/chua-coexistence-audit.md) | [Check the Lean project](../formal/README.md) with [check_chua_formal.py](check_chua_formal.py) · [Inspect axiom dependencies and rejection tests](../results/chua-proof-audit/README.md) |
| Test hidden coexistence and excitation | [Certify a second tangency](chua_hidden/certify_chua_hidden_tangency.py) and [uniform exclusion](chua_hidden/certify_chua_hidden_neighborhoods.py) · [Reproduce impulse and slope predictions](../results/chua-followup/README.md) · [Check finite pulses and parameter boxes](../results/chua-followup/extended-studies.md) |

## Circuit experiments

| Task | Programs and instructions |
|---|---|
| Predict [saddle residence](../docs/chua-saddle-residence.md) | [Replay the voltage forecasts and full-field integration](chua_circuits/observed_saddle_validate.py). Add `--figure` for the plot. |
| Bound the [physical saddle period](../docs/chua-saddle-period.md) | [Vary the components over the measured ranges](chua_circuits/chua_saddle_period_bound.py) |
| Vary the [capacitor precharge](../docs/chua-precharge.md) | [Sweep launch voltages and component values](chua_circuits/chua_precharge.py) · [Compare startup jitter and continuing noise](chua_circuits/chua_residence_noise.py) |
| Verify [three hidden cycles](../docs/chua-explicit-hidden.md) | [Enclose the cycles](chua_circuits/explicit_hidden_cycles.py) · [Check capacitor-only starts](chua_circuits/explicit_hidden_starts.py) |
| Reconstruct the state from [one voltage trace](../docs/chua-voltage-reconstruction.md) | [Recover the other coordinates or replay the 34 examples](chua_circuits/chua_voltage_reconstruction.py) |
| Estimate the [mean voltage at symmetry breaking](../docs/chua-symmetry-dc.md) | [Predict from the parent](chua_circuits/predict_chua_symmetry_dc.py) · [Measure the daughters](chua_circuits/check_chua_symmetry_dc.py) |
| Predict the [voltage spectrum](../docs/chua-diode-spectrum.md) | [Use diode crossings](chua_circuits/predict_chua_diode_spectrum.py) · [Integrate the waveform](chua_circuits/check_chua_diode_spectrum.py) |

## GPU surveys and scaling

| Task | Programs and instructions |
|---|---|
| Repeat the parameter surveys | [Survey tools](../survey/README.md) · [OpenCL installation and runs](../docs/methods.md) · [Interpret the scans](../docs/experiment-notes.md) |
| Follow the [quadratic scaling limit](../docs/chua-scaling-structure.md) | [Run the GPU survey](chua_scaling/chua_scaling_gpu.py) · [Check the clock and CPU integrations](../docs/chua-scaling-research.md#reproduction-and-evidence) |
| Test [well switching at large α](../docs/chua-fiber-switching.md) | [Compare frozen and observed thresholds](chua_scaling/chua_fiber_switching.py) |
| Study [passage near a fold](../docs/chua-fold-passage.md) | [Follow transients outside three windows](chua_circuits/chua_fold_passage.py) · [Compute a section correction](chua_circuits/predict_chua_section_delay.py) · [Check five settings](chua_circuits/check_chua_section_delay.py) against the [finite-rate prediction](../docs/chua-dynamic-fold.md) |

### Check the published files

Run `python research/manifest_refined_chua_atlas.py --check` from the repository root to verify the [manifest](../results/chua-layer-atlas/manifest.json). It covers all tracked files except itself. For a new release, stage additions and deletions before regenerating it with the same command without `--check`. The hashes use the files on disk.

For the historical field renaming, [check_chua_schema.py](check_chua_schema.py) compares records, arrays and mathematical blocks with earlier Git revisions. That audit needs the referenced history.
