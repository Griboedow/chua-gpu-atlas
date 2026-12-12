# Chua’s circuit · Research reports

## Predict a periodic orbit

Start with a branch, predict how its orbit moves when the circuit changes, then check the calculation. The numerical atlas illustrates the method on 34 reference orbits.

| I want to… | Start here |
|---|---|
| See what a prediction looks like | [Change the circuit in the browser](https://griboedow.github.io/research/chua-gpu-atlas/#explore) · [An 85-peak test](../README.md#a-test-with-85-peaks) |
| Calculate a new example | [From a trial crossing](../results/chua-layer-forecast/README.md#start-with-one-orbit) · [From an integer itinerary](../results/chua-layer-forecast/README.md#start-with-integer-input-only) |
| Follow the proof | [Branch selection and Taylor prediction](chua-layer-forecast.md) · [Bounds in terms of peak count](chua-orbit-bounds.md) · [Coverage and finite counts](chua-finite-census.md) |
| Identify a knot | [Voltage crossings](../research/chua_layer_atlas/VOLTAGE.md) · [Certified diagram of an orbit](../research/chua_layer_atlas/ISOTOPY.md) · [Several orbits together](../research/chua_layer_atlas/LINKS.md) |
| Check the evidence | [Predictions and errors](../results/chua-layer-forecast/README.md) · [When a target disappears](../research/chua_layer_atlas/FOLD.md) · [How to interpret window widths](../research/chua_layer_atlas/WINDOWS.md) |
| Compare the original examples | [34 illustrated cards](chua-layer-cards.md) · [Numerical atlas](chua-refined-atlas.md) · [Orbit gallery](chua-family-gallery.md) |

## Analytical predictions

| Question | Result |
|---|---|
| Which circuit parameters exclude sustained oscillations for any diode law? | [Exact convergence criterion, boundary sinusoid and a basin bound](chua-global-relaxation.md) |
| Can the parent cycle predict the sign and size of a daughter’s mean voltage? | [Flip coefficients and tests on three families](chua-symmetry-dc.md) |
| Which voltage harmonics follow from the diode crossings alone? | [Exact Fourier coefficients and a high-frequency power law](chua-diode-spectrum.md) |
| At what amplitude does a slowly swept orbit reach the fold coordinate? | [Five tests of a finite-rate correction](chua-dynamic-fold.md) |

## Hidden attractors and circuit experiments

| Question | Analysis | Data |
|---|---|---|
| Can component tolerances explain the measured saddle period? | [Saddle-cycle period in Chua’s circuit](chua-saddle-period.md) | [Interval bounds and voltage traces](../results/chua-saddle-period/) |
| How does precharge set the time spent near a saddle? | [Residence near a saddle cycle](chua-saddle-residence.md) | [Voltage forecasts and checks](../results/chua-saddle-residence/) |
| Which starts tolerate component variation? | [Capacitor precharge](chua-precharge.md) | [Settings and outcomes](../results/chua-precharge/) |
| Which periodic attractors coexist at a given setting? | [Three hidden cycles at positive loss](chua-explicit-hidden.md) | [Interval certificates](../results/chua-explicit-hidden/) |
| Can startup jitter be distinguished from continuing noise? | [Residence distributions](../results/chua-residence-noise/README.md) | [Exit counts](../results/chua-residence-noise/counts.csv) |

## Periodic windows and parameter space

- [Predicting knots and peak counts from a word](chua-word-prediction.md) · [Verified parameters by peak count](../results/chua-peak-search/README.md).
- [Local passage times outside three periodic windows](chua-fold-passage.md) · [Recovering the state from one voltage channel](chua-voltage-reconstruction.md).
- [Branch bifurcations](chua-layer-bifurcations.md), [early census](chua-layer-census.md), [overlapping families](chua-overlap-geometry.md).
- [Thin-window forecasts](chua-layer-prediction.md), [return geometry](chua-return-geometry.md), [comparison across three families](chua-return-families.md), [nested returns](chua-nested-returns.md).
- Diode slopes: [plane](chua-slope-plane.md), [sampled volumes](chua-slope-volumes.md), [continued families](chua-slope-families.md), [refined sheets and contacts](chua-slope-refinement.md).
- [Knot atlas](chua-knot-atlas.md), [linked attracting pairs](chua-link-search.md), [proof for the S02/S08 pair](chua-link-certificate.md), [four-cycle unlink](chua-linked-attractors.md).
- [Original parameter surveys](experiment-notes.md), [large-parameter scaling experiments](chua-scaling-research.md), [scaling equations](chua-scaling-structure.md), [switching thresholds on the large-α trace](chua-fiber-switching.md).

## Basins, excitation and proofs

- [Equilibrium exclusion and cycle accessibility](chua-accessibility.md), [global convergence sector](chua-hidden-boundary.md), [local basin separator](chua-basin-and-coexistence.md).
- [Window accumulation](chua-infinity-certificate.md), [coexistence proof audit](chua-coexistence-audit.md), [infinite hidden periodic coexistence](chua-hidden-infinity-certificate.md).
- [Excitation thresholds and slope forecasts](chua-prediction-and-hidden-coexistence.md), [pulses, component robustness and further forecasts](chua-excitation-robustness-prediction.md).

[Study outline](research-guide.md) · [Definitions](terminology.md) · [Methods](methods.md) · [Reviewing the proofs](chua-review-guide.md) · [Data index](../results/README.md)
