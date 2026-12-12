# Chua’s circuit studies

[Atlas](../README.md) · [FAQ](chua-faq.md) · [Equations](chua-faq.md#circuit-parameters) · [Programs](../research/README.md) · [Data](../results/README.md) · [How to check a claim](research-guide.md)

## The general results

Vary the capacitance ratio α, the coupling parameter β and the two diode slopes m₀ and m₁ at zero coil resistance (γ = 0). A **layer** collects the settings and orbits you can reach by following one periodic orbit continuously while it stays attracting. [See how one point on a sheet gives one orbit](../README.md#from-one-orbit-to-a-layer).

| Question | Start here | Go deeper |
|---|---|---|
| When are two orbits in one layer? | [Connected components and the finite graph](../results/chua-global/CLASSIFICATION.md) | [Crossing word](../results/chua-infinite-components/WORD.md) · [Grazing](../results/chua-contact/README.md) · [Sign test](../results/chua-global/ITINERARY.md) |
| How many layers are possible? | [Exponential growth with a margin](../results/chua-growth/EXPONENTIAL.md) | [Covering argument](../results/chua-effective/README.md) · [Unrestricted upper bounds](../results/chua-growth/UPPER.md) · [Stopping tests](../results/chua-stopping/DECISION.md) |
| How many knots can share a crossing word? | [Recover a message from linking numbers](../results/chua-growth/CODES.md) | [Companion torus](../results/chua-growth/README.md#uniqueness-of-the-companion-torus) · [Linking proof](../results/chua-growth/LIFTS.md) · [Count distinct messages](../results/chua-growth/CAPACITY.md) |
| How wide is an attracting window? | [Width on any regular chart](../results/chua-global-width/README.md#a-width-formula-for-any-regular-chart) | [Width from the fold](../results/chua-growth/FOLD.md) · [Separation](../results/chua-growth/GAPS.md) · [Accumulation in β](../results/chua-growth/LIMITS.md) · [Finite width law for another sequence](../results/chua-finite-width/README.md) |
| Which knots can be designed? | [Two infinite series](../results/chua-torus/README.md) | [Width from genus](../results/chua-torus-width/README.md) · [Restrictions at a given peak count](../results/chua-knot-range/README.md) |
| Can infinitely many knots attract together? | [Coexistence on the classical line](../results/chua-torus-coexistence/README.md) | [Common companion](../results/chua-torus-coexistence/SATELLITES.md) · [Computable construction](../results/chua-computable/README.md) |

## Find a circuit or identify one

| Start with | Use |
|---|---|
| A desired orbit | [Find settings](../results/chua-design/README.md) · [Choose tolerances](../results/chua-robust/README.md) · [Pick a torus knot and starting state](../results/chua-torus-windows/README.md) |
| One voltage trace | [Infer parameters](../results/chua-signal/README.md) · [Compare families](../results/chua-genealogy/README.md) · [Test experimental plots](../results/chua-lab/README.md) |
| A value of β | [Simulate a trajectory](chua-simulator.md) · [Query the verified windows](../results/chua-global-width/README.md) · [Four cycles together](../results/chua-quartet/README.md) |
| Two orbit records | [Compare layers](../results/chua-global/README.md) · [Compare knots](../results/chua-peak-knots/README.md) · [Predict the child from its parent](../results/chua-doubled/README.md#predicting-the-child-knot-from-the-parent) |
| One branch | [Estimate width from a marker](../results/chua-width/README.md) · [Change three controls](../results/chua-global/SCAN.md) · [Compare two 75-peak windows](../results/chua-contrast/README.md) |

[Orbit prediction](#orbit-prediction) · [Knots and links](#knots-and-links) · [Numerical atlas](#numerical-atlas) · [Stability and coexistence](#stability-and-coexistence) · [Circuit experiments](#circuit-experiments) · [GPU surveys and scaling](#gpu-surveys-and-scaling)


## Orbit prediction

| Question | Read |
|---|---|
| What does it mean to predict a layer? | [Choose a branch, solve the matching equations and predict β](chua-layer-forecast.md) |
| What if I know only the peak count? | [Find candidates](../results/chua-peak-search/README.md) · [Two solutions with the same itinerary](chua-layer-forecast.md#choosing-a-branch) |
| What can be proved for arbitrary peak counts? | [Bounds on flights, periods and states](chua-orbit-bounds.md) · [When a finite census is possible](chua-finite-census.md) |
| How accurate is the forecast? | [38 original tests and 49 stress tests](../results/chua-layer-forecast/README.md#high-precision-forecasts) · [What the window endpoints mean](../research/chua_layer_atlas/WINDOWS.md) |
| Where does continuation fail? | [Follow the attracting orbit to the turn](../research/chua_layer_atlas/BRANCH.md) · [Second calculation](../research/chua_layer_atlas/CONTINUATION.md) · [Local bounds](../research/chua_layer_atlas/APPROACH.md) · [Fold proof](../research/chua_layer_atlas/FOLD.md) |

## Knots and links

- **One orbit.** [Predicting a knot from a word](chua-word-prediction.md) · [Reading a diagram from voltage](../research/chua_layer_atlas/VOLTAGE.md) · [From the exact flow to a polygon](../research/chua_layer_atlas/ISOTOPY.md).
- **Several orbits.** [Four coexisting cycles](chua-linked-attractors.md) · [Search for linked pairs](chua-link-search.md) · [S02/S08 certificate](chua-link-certificate.md) · [Two daughter pairs classified directly](../research/chua_layer_atlas/LINKS.md).
- **Visual reference.** [Numerical knot atlas](chua-knot-atlas.md) · [34 illustrated cards](chua-layer-cards.md).

## Numerical atlas

- **What the layers show.** [Early census](chua-layer-census.md) · [Branch bifurcations](chua-layer-bifurcations.md) · [Refined meshes](chua-refined-atlas.md) · [Orbit gallery](chua-family-gallery.md) · [Overlaps](chua-overlap-geometry.md).
- **What changes with the diode.** [Slope plane](chua-slope-plane.md) · [Volumes](chua-slope-volumes.md) · [Continued families](chua-slope-families.md) · [Refined sheets and contacts](chua-slope-refinement.md).
- **How thin windows arise.** [Earlier forecasts](chua-layer-prediction.md) · [Return geometry](chua-return-geometry.md) · [Three sequences](chua-return-families.md) · [Nested returns](chua-nested-returns.md) · [Local passage times](chua-fold-passage.md).

## Stability and coexistence

- **Can oscillations persist?** [Convergence criterion for general diode laws](chua-global-relaxation.md) · [Global convergence sector](chua-hidden-boundary.md).
- **Which starts reach a cycle?** [Accessibility](chua-accessibility.md) · [A local basin boundary](chua-basin-and-coexistence.md) · [Impulse thresholds](chua-prediction-and-hidden-coexistence.md) · [Pulses and robustness](chua-excitation-robustness-prediction.md).
- **How many cycles can coexist?** [Window accumulation](chua-infinity-certificate.md) · [Proof audit](chua-coexistence-audit.md) · [Infinite hidden coexistence](chua-hidden-infinity-certificate.md) · [Claim-by-claim review](chua-review-guide.md).

## Circuit experiments

- **From a voltage trace.** [Reconstruct the other coordinates](chua-voltage-reconstruction.md) · [Mean at symmetry breaking](chua-symmetry-dc.md) · [Harmonics from diode crossings](chua-diode-spectrum.md).
- **With inductor loss.** [Three hidden cycles](chua-explicit-hidden.md) · [Precharge](chua-precharge.md) · [Measured and predicted periods](chua-saddle-period.md) · [Residence near a saddle](chua-saddle-residence.md) · [Jitter and continuing noise](../results/chua-residence-noise/README.md).

## GPU surveys and scaling

- **Reproduce the surveys.** [OpenCL installation and methods](methods.md) · [Survey programs](../survey/README.md) · [Original experiments](experiment-notes.md).
- **Explore large α.** [Numerical scaling](chua-scaling-research.md) · [Limiting equations](chua-scaling-structure.md) · [Switching thresholds](chua-fiber-switching.md) · [Finite-rate fold delay](chua-dynamic-fold.md).

[Terminology](terminology.md) · [Verification guide](research-guide.md) · [Formal results](../formal/README.md) · [Where other dynamical systems moved](research-transfer.md)
