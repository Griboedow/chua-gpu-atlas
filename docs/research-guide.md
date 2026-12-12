# Study outline and verification scope

For the full lossless parameter box, start with the [global classification](../results/chua-global/CLASSIFICATION.md). It groups attracting orbits by the number $J$ of outward passages through the outer equilibrium levels and gives a finite graph at each $J$. The [counting theorem](../results/chua-growth/EXPONENTIAL.md) gives exponential growth at a prescribed attraction margin. The [stopping rules](../results/chua-effective/README.md) distinguish a finite cover of all qualifying layers from an exact count of connected components after imposing a threshold.

**Given a circuit and an orbit branch, what can we predict?** The [layer forecast](chua-layer-forecast.md) joins successive flights between diode switches to recover a periodic orbit. Its period, stability, waveform and knot diagram follow from those flights. On a regular branch the same equations predict how the orbit moves when the circuit changes.

1. [Run one example](../results/chua-layer-forecast/README.md#start-with-one-orbit) from a trial point on a switching section.
2. [Compare the 34 illustrated cards](chua-layer-cards.md) with the [reconstructed orbits](../results/chua-layer-forecast/cards.json). The [numerical atlas](chua-refined-atlas.md) shows the original sampling of these families.
3. [Reproduce the forecasts](../results/chua-layer-forecast/README.md#reproduce-the-comparison) at new parameter settings. For the limits of the method, see [coverage and its hypotheses](chua-layer-forecast.md#coverage-theorem-and-its-limits).

The [analytical reports](README.md#stability-and-coexistence) derive a diode-independent convergence criterion, branch-specific mean voltages, Fourier harmonics and a finite-rate fold correction.

The [positive-loss circuit studies](README.md#circuit-experiments) use published component and model settings to test startup voltages, saddle residence and simultaneous hidden cycles.

The [claim-by-claim review guide](chua-review-guide.md) covers the earlier thin-window forecasts, excitation and hidden coexistence. It explains how to repeat the checks without modifying the published evidence.

The [terminology guide](terminology.md) distinguishes periodic orbits, their stability regions, plotted sheets and catalogue entries.

## Studies and principal results

The [simulator](chua-simulator.md) tests one initial state at a time. To check a claim about a periodic orbit, start from the interval calculations below. The [report index](README.md) organizes the studies by question.

| Stage | Question and result | Report | Evidence |
|---|---|---|---|
| Compare layers | 541 records represent 517 global layers up to inversion. Every pair in this sample is decided. | [Global comparison](../results/chua-global/README.md) | [Exact aliases](../results/chua-global/ALIASES.md) · [Connecting paths](../results/chua-join/README.md) |
| Count knots | A single outward word can support exponentially many different knots as its length grows. | [Growth](../results/chua-growth/EXPONENTIAL.md) | [Window proof](../results/chua-growth/FOLD.md) · [Linking numbers](../results/chua-growth/LIFTS.md) · [Decoding](../results/chua-growth/CAPACITY.md) |
| Select a torus knot | Two infinite families have predicted knot types, peak counts and stability widths. | [Choose a knot](../results/chua-torus/README.md) | [Order proof](../results/chua-torus-order/README.md) · [Width](../results/chua-torus-width/README.md) |
| Predict a layer | All 34 reference cards are recovered. On a displaced parameter slice all 38 tested forecasts give attracting cycles at the printed β values. | [Prediction rule](chua-layer-forecast.md) | [Predictions and independent checks](../results/chua-layer-forecast/README.md) |
| Follow the marker | In 49 further examples, 48 pass at the requested destination. The remaining marker reaches a strict maximum of the displacement while the orbit still attracts. | [Continuous branch](../research/chua_layer_atlas/BRANCH.md) | [Two interval covers](../research/chua_layer_atlas/CONTINUATION.md) |
| Test whether an itinerary selects a branch | Two attracting cycles at identical parameters share the signed itinerary, entry ranks and peak count but have different periods. | [Branch selection](chua-layer-forecast.md) | [Interval separation](../results/chua-layer-forecast/split.json) |
| Test joint topology at one parameter point | Four coexisting attracting cycles have unlinked pairs, triples and full configuration at all tested numerical resolutions | [Joint-link experiment](chua-linked-attractors.md) | [105 diagrams, Borromean controls and independent checks](../results/chua-linked-attractors/README.md) |
| Find linked attracting pairs in other coexistence regions | Three pairs have non-split numerical diagrams. The S02/S08 isotopy and the [two daughter links](../research/chua_layer_atlas/LINKS.md) have since been established at the recorded points. | [Linked-pair search](chua-link-search.md) · [S02/S08 proof](chua-link-certificate.md) | [Diagrams and orbit certificates](../results/chua-link-search/README.md) · [Isotopy checks](../results/chua-link-certificate/certificate.json) |
| Test an additional level of return organization | Two 35-peak families organize six new 105/175/245-peak cycles; widths and periods pass, four locations miss | [Nested returns](chua-nested-returns.md) | [Forecasts, branch connections, negative controls and audits](../results/chua-nested-returns/README.md) |
| Compare organizing returns | Two further sequences share period adding, concentrated contraction and a local quadratic return; six new peak counts agree, while the early width forecasts fail | [Three-sequence comparison](chua-return-families.md) | [Frozen forecasts, roots and independent controls](../results/chua-return-families/README.md) |
| Relate width and transient response | One ten-member sequence links saddle residence, window width, transient amplification and companion separation; six prospective predictions agree within 0.5% | [Return geometry](chua-return-geometry.md) | [Forecasts, roots, returns and controls](../results/chua-return-geometry/README.md) |
| Classify spatial knot types | Five numerical knot types among 34 references with a later [polygon certificate](../research/chua_layer_atlas/ISOTOPY.md) for each reconstructed motion, all eight tested thin-sequence cycles are unknots; a coarse sampling failure is retained | [Knot atlas](chua-knot-atlas.md) | [Diagrams, refinements and controls](../results/chua-knot-atlas/README.md) |
| Extend excitation, robustness and prediction | Energy-based basin section; nonmonotone pulse excitation; four cycles throughout a parameter box; 24 new prospective window tests | [Extension report](chua-excitation-robustness-prediction.md) | [Data and checks](../results/chua-followup/extended-studies.md) |
| Predict slope layers, quantify excitation and prove hidden coexistence | 48 held-out windows; seven certified impulse crossings; a second tangency and uniform hiddenness imply infinite hidden coexistence | [Combined study](chua-prediction-and-hidden-coexistence.md), [hidden-infinity proof](chua-hidden-infinity-certificate.md) | [Forecasts, certificates and controls](../results/chua-followup/README.md) |
| Identify the layers | 32 sampled family sheets; periodic-orbit branch relationships, symmetry and behaviour | [Refined atlas](chua-refined-atlas.md) | [Atlas data](../results/chua-layer-atlas/) |
| Compare their motions | One complete orbit, signal and peak sequence per reference | [Family gallery](chua-family-gallery.md) | [Portrait data](../results/chua-layer-atlas/) |
| Predict thinner windows | Published forecasts compared with 75/85-peak computations; 34 reference entries | [Prediction study](chua-layer-prediction.md) | [Frozen forecasts and checks](../results/chua-layer-prediction/README.md) |
| Periodic-window accumulation | An exact quadratic tangency plus the sink-cascade theorem | [Proof report](chua-infinity-certificate.md) | [Interval certificate](../results/chua-layer-infinity/README.md) |
| Audit infinite coexistence | Local hypotheses pass; localization is now proved in the companion study; Lean proves only the stated general implications | [Coexistence audit](chua-coexistence-audit.md) | [Audit records](../results/chua-proof-audit/README.md), [formal source](../formal/README.md) |
| Explain overlaps | Symmetry breaking, coexistence of 2–4 cycles, 18 contact curves | [Overlap geometry](chua-overlap-geometry.md) | [Continuation and checks](../results/chua-overlap-geometry/README.md) |
| Certify finite coexistence and hiddenness | Four distinct periodic sinks; two hidden-cycle examples with excluded equilibrium neighborhoods; a global-convergence sector and circuit constraints | [Accessibility](chua-accessibility.md) | [Certificates and controls](../results/chua-accessibility/README.md) |
| Vary both slopes | Two-dimensional sections and two three-dimensional volumes | [Slope plane](chua-slope-plane.md), [volumes](chua-slope-volumes.md) | [Slope-plane data](../results/chua-slope-plane/), [volume data](../results/chua-slope-volumes/) |
| Resolve slope-family structure | Continued five-/seven-peak families and missed basins | [Slope families](chua-slope-families.md) | [Family data](../results/chua-slope-families/) |
| Refine two-slope families | 6,713 cross-sections; recovered P7 nodes; diode-contact curves and a tested duration law | [Slope refinement](chua-slope-refinement.md) | [Refinement data and controls](../results/chua-slope-refinement/README.md) |
| Prove local separation and infinite coexistence | Uniform capture of both saddle exit strips; localized Newhouse–Robinson application | [Two local results](chua-basin-and-coexistence.md) | [Certificates and checks](../results/chua-basin-proof/README.md) |
| Exclude oscillations and locate a basin separator | Explicit global-convergence sector; certified saddle beside a hidden sink; tested two-thirds/one-third contact laws | [Global stability and basins](chua-hidden-boundary.md) | [Storage identities, certificates and controls](../results/chua-hidden-boundary/README.md) |

The [main page](../README.md) summarizes the study. The [orbit catalogue](chua-family-gallery.md) describes the reference motions, the [prediction study](chua-layer-prediction.md) compares forecasts with subsequent computations, and the [certificate](chua-infinity-certificate.md) presents the mathematical argument and its scope.

## Counts and terminology

**17** was an early census on one transect. **32** is the subsequent catalogue with sampled three-dimensional sheets. **34** includes two later reference cycles predicted before discovery. These are operational counts under a periodic-root and branch-matching convention.

The return-geometry study subsequently computes **two additional test cycles**, with 95 and 105 peaks. They have numerical roots and independent checks but no three-dimensional family meshes or knot classifications. The illustrated catalogue remains 34 entries; it is not the complete set of computed periodic motions.

The comparison of organizing returns adds **six more test cycles**: 35, 45 and 55 peaks near S11, and 49, 63 and 77 near E05. These also have no family meshes or knot classifications. A repeated peak count across sequences does not mean the same periodic orbit or the same family.

Three different quantities can be **infinite**. The [classical transect](chua-infinity-certificate.md) has infinitely many windows. The [component theorem](../results/chua-infinite-components/README.md) separates infinitely many global layers. The [simultaneous construction](../results/chua-torus-coexistence/README.md) gives a single setting with infinitely many different attracting knots. In general two coexisting cycles can even share [one global layer](../results/chua-global-width/README.md).

The later hidden-region tangency supplies a separate fixed-α, fixed-slope family in which infinitely many simultaneous attracting cycles are all hidden. Its equilibrium-neighborhood certificate is uniform on an interval surrounding the tangency. The distinction between window count, simultaneous cycle count and connected family-sheet count remains necessary.

A family can have multiple attracting descendants at the same parameters, particularly after symmetry breaking. A parameter projection can also merge distinct branches. Counts of families, individual attracting cycles, connected components and projected islands must therefore be kept separate.

## Verification methods and scope

| Type | What supports the claim | What it does not establish |
|---|---|---|
| Finite-time survey | Repeated integrations, multiple starts, step and duration controls | An asymptotic chaotic attractor or exhaustive basin coverage |
| Computed periodic cycle | Closed orbit, valid itinerary, attracting multipliers and independent controls | A global component count |
| Interval certificate | Outward-rounded inclusions and inequalities for complete parameter boxes and flight intervals | A classification outside the certified neighborhoods |
| Theorem consequence | Verified hypotheses plus the established sink-cascade theorem | Exact widths and peak labels for every uncomputed member |
| Partial formal proof | Lean checks the general boundary-sign implication, rational guards and three storage-algebra implications | The Chua numerical implementation, invariant-manifold construction, full global-convergence argument or infinite coexistence |

The earlier [85-peak forecast miss](chua-layer-prediction.md), failed whole-period multiplier checks and two rejected tangency boxes are retained. The independent checks and the interval proof are distinct forms of evidence.

## Broader surveys and scaling

The original GPU experiments explored local chaos candidates, the double scroll, regular windows and basins. Wider surveys then enlarged the search domain to α = 1024 and m₀ = −29. A separate fixed-slope study followed β = κα² through α = 2048.

| Topic | Report or data |
|---|---|
| Numerical model, solver methods, thresholds and complete reproduction | [Methods](methods.md) |
| Local dynamics, basins, wide and expanded surveys | [Experiment notes](experiment-notes.md), [recorded evidence](../results/README.md) |
| Early periodic branches and births | [Bifurcations](chua-layer-bifurcations.md) |
| Earlier central count and first adding sequence | [Layer census](chua-layer-census.md) |
| Large-α numerical sections and solver controls | [Scaling experiments](chua-scaling-research.md) |
| Exact rescaling, limiting equations and amplitude drift | [Scaling structure](chua-scaling-structure.md) |

The expanded survey retained 1,832 finite-time candidates from 16,384 prescribed Sobol samples. Its cloud reaches the imposed search limits; it does not establish global unboundedness. Independent full-field checks replace an older affine reference routine that missed a crossing at a distant point. The [results index](../results/README.md) identifies the superseded records.

The large-α problem is separate from the infinitely many windows proved near β ≈ 14.30636. An infinite hierarchy in a bounded parameter neighborhood says nothing by itself about chaos at arbitrarily large α.

## Files and provenance

- `docs/` contains the reports and displayed figures.
- `research/` contains continuation, analysis, interval and plotting programs.
- `formal/` contains the pinned Lean project and its explicit verification scope.
- `results/` contains settings, small datasets, certificates and checks. Each recent study has a reproduction guide.
- The [survey programs](../survey/README.md) include the original GPU scanner and OpenCL kernels.
- [Release v1.1.0](https://github.com/Griboedow/chua-gpu-atlas/releases/tag/v1.1.0) supplies large historical arrays and offline HTML reports. It predates the recent layer studies.

The [manifest](../results/chua-layer-atlas/manifest.json) hashes the finite atlas, subsequent studies and relevant programs. The frozen forecasts retain their original contents and commit. The [transfer record](research-transfer.md) documents the move of non-Chua work to a separate repository.
