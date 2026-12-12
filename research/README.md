# Research programs

## Predict a periodic orbit

The [layer forecast](../docs/chua-layer-forecast.md) starts with a circuit and a choice of orbit branch. Try one four-peak cycle on the outward section x = 1. Run from the repository root on Linux with Python 3.12 and assertions enabled.

```sh
python -m pip install -r research/chua_word_prediction/requirements.txt
python research/chua_layer_atlas/section.py 4 14.227785 0.044048 -0.153682 --level 26 >/tmp/hit.json
python research/chua_layer_atlas/card.py /tmp/hit.json --samples 96 --pd >/tmp/orbit.json
```

[section.py](chua_layer_atlas/section.py) takes the peak count, β and a trial pair (y, z). [card.py](chua_layer_atlas/card.py) checks the orbit and returns the period, transverse spectral radius, waveform and knot diagram. In this example look for a period of about 9.56544, four peaks, one upward crossing of x = 0 and an unknot.

To move the circuit, [atlas.py](chua_layer_atlas/atlas.py) predicts the new orbit on the chosen branch. The [reproduction guide](../results/chua-layer-forecast/README.md) shows how to reconstruct the [34 gallery examples](../docs/chua-layer-cards.md) from integer inputs, predict the effect of a parameter change and check the forecasts independently.

## Other research programs

Run programs from the repository root. The [research guide](../docs/research-guide.md) connects their scientific questions to reports and datasets.

| Reproduce | Program |
|---|---|
| [Global convergence for every diode law](../docs/chua-global-relaxation.md) | [Classify parameters or replay the boundary and basin tests](chua_global_relaxation.py) |
| [DC voltage at symmetry breaking](../docs/chua-symmetry-dc.md) | [Predict from the parent](predict_chua_symmetry_dc.py) · [Measure the daughters](check_chua_symmetry_dc.py) |
| [Voltage spectrum from diode crossings](../docs/chua-diode-spectrum.md) | [Predict harmonics](predict_chua_diode_spectrum.py) · [Integrate the waveform](check_chua_diode_spectrum.py) |
| [Finite-rate delay at the one-well fold](../docs/chua-dynamic-fold.md) | [Compute the section correction](predict_chua_section_delay.py) · [Check five new settings](check_chua_section_delay.py) |
| [Long transients outside three periodic windows](../docs/chua-fold-passage.md) | [Measure fold passages](chua_fold_passage.py) |
| [Exact link of two attracting cycles](../docs/chua-link-certificate.md) | [Certify the S02/S08 link](certify_chua_knot.py) |
| [Well switching at large α](../docs/chua-fiber-switching.md) | [Compare frozen and observed thresholds](chua_fiber_switching.py) |
| [One-voltage reconstruction](../docs/chua-voltage-reconstruction.md) | [Recover the state or replay the 34-family benchmark](chua_voltage_reconstruction.py) |

## Experiments with inductor loss

| Program | Calculation |
|---|---|
| [observed_saddle_validate.py](observed_saddle_validate.py) | Replay the fixed voltage forecasts and check full-field integration. Pass `--figure` for the residence plot. |
| [chua_saddle_period_bound.py](chua_saddle_period_bound.py) | Enclose the physical saddle period across the [measured component ranges](../docs/chua-saddle-period.md). |
| [chua_precharge.py](chua_precharge.py) | Sweep precharge voltage and component settings in the diode model. |
| [explicit_hidden_cycles.py](explicit_hidden_cycles.py) | Enclose the coexisting cycles and exclude neighborhoods of all three equilibria. |
| [explicit_hidden_starts.py](explicit_hidden_starts.py) | Validate capture of capacitor-only initial states at the nominal setting. |
| [chua_residence_noise.py](chua_residence_noise.py) | Compare first-exit counts for two sources of random displacement. |

## Joint topology of coexisting cycles

`study_chua_linked_attractors.py` reconstructs four cycles at fixed exact parameters, generates analytic link controls and classifies every nonempty sublink. `chua_link_diagrams.py` extracts multi-component diagrams, tracks components, calculates exact Jones polynomials and independent Gauss integrals. `review_chua_linked_attractors.py` checks certified-root correspondence, independent ODE integration and all saved reductions. `plot_chua_linked_attractors.py` supplies static figures and an interactive component viewer. [Report](../docs/chua-linked-attractors.md) · [Reproduction and review](../results/chua-linked-attractors/README.md).

`search_chua_links.py` screens inversion pairs and common-parameter overlaps; `probe_chua_knotted_daughters.py` follows asymmetric daughters of knotted cycles. `chua_link_invariants.py`, `chua_link_bracket.py` and `compare_chua_joint_jones.py` test joint topology with exact diagram invariants. `certify_chua_link_witnesses.py` certifies the attracting cycles, while `review_chua_link_search.py` and `audit_chua_link_algorithms.py` replay the evidence. `plot_chua_link_search.py` generates the figures and offline viewer using `chua_link_search_viewer.html`. [Three linked pairs](../docs/chua-link-search.md) · [Data and reproduction](../results/chua-link-search/README.md).

The [extension programs](../results/chua-followup/extended-studies.md) add a plane and finite-pulse excitation scan, interval multiple shooting for four-cycle parameter boxes, correlated component images, and prospective slope predictions at new nodes. Their independent checks and retained failures are described with the data.

## Return geometry and transient amplification

`chua_block_return.py` implements high-precision event returns and block multiple shooting. `test_chua_nested_returns.py` freezes quadratic-map forecasts before searching near two 35-peak parents; `audit_chua_nested_returns.py` repeats roots and independently reconstructs the orbits. `analyze_chua_nested_returns.py` tests branch connections, block shadowing and negative controls; `sample_chua_nested_returns.py` records both the fixed-coordinate model errors and a separate moving-coordinate diagnostic. `review_chua_nested_returns.py` recomputes record checks, and `plot_chua_nested_returns.py` generates the four figures. [Report](../docs/chua-nested-returns.md) · [Reproduction and review](../results/chua-nested-returns/README.md).

`test_chua_return_families.py` calibrates and freezes forecasts for two further sequences before searching. `audit_chua_return_families.py` supplies independent orbit, gain and nonlinear-return controls; `analyze_chua_return_families.py`, `review_chua_return_families.py` and `plot_chua_return_families.py` score all outcomes and produce the figures. [Comparison report](../docs/chua-return-families.md) · [Commands and review targets](../results/chua-return-families/README.md).

`study_chua_return_geometry.py` reconstructs transverse propagators for the reference cycles; `refine_chua_transient_maxima.py` locally refines the sampled gain maxima. `study_chua_companion_saddles.py`, `analyze_chua_return_geometry.py` and `sample_chua_return_normal_form.py` test the same-parameter companion and the actual nonlinear return. `extend_chua_return_tests.py` retains frozen forecasts and solves the new 95/105-peak cycles. The independent checks, metric comparison, audit and plotting commands are listed in the [reproduction guide](../results/chua-return-geometry/README.md). [Report](../docs/chua-return-geometry.md).

## Knot types of the reference cycles

`reconstruct_chua_knot_orbits.py` refines the reference roots and samples aligned affine flights. `chua_knot_diagrams.py` extracts planar diagrams, computes Alexander polynomials by two methods and identifies selected standard summands. `analyze_chua_knots.py`, `check_chua_knot_sampling.py` and `review_chua_knots.py` record and replay the numerical controls; `plot_chua_knots.py` produces the figures and offline viewer. [Report](../docs/chua-knot-atlas.md) · [Commands and data](../results/chua-knot-atlas/README.md).

`render_chua_layer_cards.py` joins the published mesh, reference motion and knot data into 34 static cards and the [gallery animation](../docs/chua-layer-cards.md). It checks the reference counts and data associations before rendering. [Fields and cards](../docs/chua-layer-cards.md) · [Reproduction](../results/chua-layer-cards/README.md).

`encode_chua_layer_media.py` encodes the existing cards as lossless animated WebP and, with `--video`, an H.264 MP4 for pause and seeking. It verifies every WebP frame against its source PNG and decodes the complete video stream; the numerical records are unchanged.

## Cross-parameter prediction, impulses and hidden coexistence

`predict_chua_slope_sheets.py` separates calibration, frozen forecasts and endpoint searches. `study_chua_trigger.py` and `certify_chua_trigger.py` compute impulse crossings and verify their relation to the exact basin separator. `chua_interval_lobe.py` provides the second return geometry; `certify_chua_hidden_tangency.py` and `certify_chua_hidden_neighborhoods.py` verify the hypotheses for infinite hidden coexistence. `check_chua_followup.py` and `check_chua_hidden_tangency.py` use separate numerical implementations. The shared composition supports rational moving frames to reduce interval wrapping. [Reports and exact reproduction commands](../results/chua-followup/README.md).

## Local basin and coexistence results

`certify_chua_basin_separator.py` covers both saddle exit strips, with fixed-time flow enclosures at diode contacts. `check_chua_basin_proof.py` checks event derivatives, a rejected root and independent flow integrations. `audit_chua_local_results.py` checks coverage and the finite premises of both theorem arguments; `plot_chua_local_results.py` draws the figures. [Report](../docs/chua-basin-and-coexistence.md) · [Reproduction](../results/chua-basin-proof/README.md).

## Periodic-attractor accessibility

The follow-up [global-stability and basin study](../docs/chua-hidden-boundary.md) uses `derive_chua_global_sector.py`, `study_chua_hidden_boundary.py`, `certify_chua_basin_saddle.py`, `check_chua_hidden_boundary.py`, `check_chua_storage_formal.py` and `plot_chua_hidden_boundary.py`. These derive the storage identities, follow both cycles, certify saddle/sink roots, audit numerical evidence, check three Lean implications and draw the figures. [Commands and records](../results/chua-hidden-boundary/README.md).

- `certify_chua_coexisting_cycles.py` validates four first-return sinks and distinguishes their orbits.
- `certify_chua_hidden_cycle.py` encloses a periodic attractor and proves exclusion neighborhoods at all three equilibria.
- `study_chua_stability.py` validates another hidden cycle, a common Lyapunov sector and local-stability predictions.
- `check_chua_accessibility.py` independently checks all six cycles and repeated-precision enclosures.
- `prepare_chua_accessibility.py`, `probe_chua_accessibility.py` and `check_chua_stability_prediction.py` reproduce the exploratory and finite-time numerical experiments.
- `study_chua_circuit_constraints.py` constructs positive component values and tests nominal and perturbed lossy models.
- `plot_chua_accessibility.py` produces the three figures from these records.

[Report](../docs/chua-accessibility.md) · [Evidence and commands](../results/chua-accessibility/README.md)

## Interval proof

| Program | Purpose |
|---|---|
| `certify_chua_homoclinic_tangency.py` | Main interval certificate and shifted-box controls |
| `chua_interval_map.py` | Affine event maps, implicit first/second derivatives, all-time path checks |
| `chua_interval_connection.py` | Enclosed composition in coordinates following the saddle |
| `certify_chua_saddle.py` | Local saddle, parameter derivatives and coordinate bounds |
| `locate_chua_homoclinic_tangency.py` | Reconstruct the numerical center used by the certificate |
| `check_chua_interval_derivatives.py` | Independent local derivative checks |
| `check_chua_global_connection.py` | Independent 27-fold composition checks |
| `plot_chua_infinity.py` | Figures from the recorded intervals and measured windows |

[Proof and derivation](../docs/chua-infinity-certificate.md) · [Commands and evidence](../results/chua-layer-infinity/README.md)

## Coexistence audit and formal proof

- `audit_chua_coexistence.py` recomputes the local tangency hypotheses at two precisions and rejects two shifted boxes.
- `check_chua_formal.py` builds the [Lean project](../formal/README.md), checks the five declarations' axiom dependencies and runs rejection controls.
- `check_chua_formal_local.ps1` runs that check on the Windows research workstation using tools, caches and temporary files on D:.
- `plot_chua_proof_audit.py` draws the checked implications and remaining obligations from those records.

[Audit report](../docs/chua-coexistence-audit.md) · [Evidence and reproduction](../results/chua-proof-audit/README.md)

## Numerical studies

- `refine_chua_slope_atlases.py`, `check_chua_slope_refinement.py`, `study_chua_slope_grazing.py`, `check_chua_slope_branches.py` and `plot_chua_slope_refinement.py` reproduce the [refined slope volumes and contact study](../results/chua-slope-refinement/README.md).

- `predict_chua_layers.py`, `verify_chua_layer_predictions.py` and the associated precision, audit and plotting programs implement the [forecast protocol](../results/chua-layer-prediction/README.md).
- The `refine_chua_*`, registry, gallery and atlas programs implement the [family refinement](../docs/chua-refined-atlas.md).
- The `scan_chua_slope_*`, `continue_chua_slope_*` and associated checks resolve [slope sections and volumes](../docs/chua-slope-volumes.md).
- `resolve_chua_overlap_geometry.py` and its checks implement the [symmetry and coexistence study](../results/chua-overlap-geometry/README.md).
- `manifest_refined_chua_atlas.py --check` verifies the published file hashes.

Older programs remain alongside their data so the earlier numerical stages can be reproduced. Exact per-study commands are given in the reports and results guides; the interval proof does not require rerunning the GPU surveys.

The field-name consistency check, `python research/check_chua_schema.py`, compares the current records with their preceding Git publication. It verifies exact numerical values, array contents, mathematical blocks and local links, and writes its report under `.publication/`.
