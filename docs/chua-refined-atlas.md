# Continuation and classification of periodic-orbit families

**How do these surfaces relate to a prediction?** The [general method](chua-layer-forecast.md) selects an orbit branch and solves for β at a chosen return multiplier. Repeating this calculation at neighboring parameter values gives samples of a surface. This report describes the original numerical meshes. A point on a mesh represents one periodic motion within a stability window.

[Explore the 34 reference cards](chua-layer-cards.md) · [Reconstruct a card and test a parameter change](../results/chua-layer-forecast/README.md) · [Check the mesh convention for P65](../results/chua-layer-atlas/readme-layer-view/README.md)

## Abstract

Periodic-orbit continuation identifies 32 families intersecting the original three-parameter atlas box. Nineteen have representatives on the central transect; thirteen enter the box away from that transect. The calculation resolves a period-adding sequence through 65 maxima per full cycle and independently checks four coexisting attracting cycles at one parameter point. Catalogue entries are assigned by the normalization and branch-matching convention stated below. They do not provide an exhaustive count or a classification of global connected components.

The [prediction study](chua-layer-prediction.md) adds two unmeshed reference cycles at 75 and 85 peaks. The [34 resulting entries](../results/chua-layer-prediction/extended-family-registry.json) represent **34 different global layers** in the later [four-parameter comparison](../results/chua-global/README.md#what-did-the-comparison-prove), even after identifying inversion partners. None of the [19 exact matches](../results/chua-global/ALIASES.md) or [five connecting paths](../results/chua-join/README.md) joins two cards. The comparison uses the reference orbits and its own parameter box. It does not certify every point on the interpolated meshes.

![Family representatives and local catalogue counts](assets/chua-refined-atlas.png)

The [interactive atlas](../results/chua-layer-atlas/atlas.html) lets readers rotate the samples and isolate families in the legend. Download the HTML and open it in a browser; it includes Plotly and works offline. Dots are closed attracting cycles. Connecting lines show mesh adjacency and are not a claim that every interpolated point is attracting. Their visible thickness is unrelated to physical window width. The right-hand count sums representatives whose beta lies in the box at each sampled pair (alpha, m0); it does not count simultaneous attractors at one beta. Asterisks mark incomplete family sampling.

## Sampling and visualization of individual families

The original layer view uses a **17 by 17 candidate mesh in (alpha, m0)** around the visible box. This targeted continuation closes **5,447 representatives**, including **3,975 new parameter locations**; **4,126** lie inside beta = 14.24–14.40. A small halo outside that interval allows the displayed facets to be clipped at the box boundary. All selected locations were recovered in the final run. This is a display refinement of the same 32 identities, not another family census.

![Layer, reference periodic orbit, standard knot embedding and waveform for every extended catalogue entry](assets/chua-layer-cards.webp)

[Watch the video with pause and seeking](chua-layer-cards.md#video). The embedded WebP preserves the source pixels and timing, but an animated image has no native playback timeline.

The card animation joins these meshes to the 34 reference motions in the [knot atlas](chua-knot-atlas.md). The left panels show a family's representative surface and its alpha=9 slice; the right panels show the reference orbit, a standard embedding of its numerical knot type, a full-period signal and the measured characteristics. P75 and P85 have three continuation points each on this section, with incomplete coverage labelled explicitly. The [static cards and field definitions](chua-layer-cards.md) allow direct selection; the [original 32-family geometry animation](assets/chua-readme-layers.gif) is retained.

The camera and parameter axes stay fixed. Reference characteristics describe the printed reference parameters, not every point of the highlighted surface; reference beta may lie outside this display box. Facets interpolate neighboring checked vertices only to guide the eye. They neither certify attraction between vertices nor depict a physical window thickness. Nearby sheets can remain visually coincident at this scale, even with denser sampling.

![Dense family slice and magnified physical widths](assets/chua-readme-layer-zoom.png)

The lower-right panels therefore use the actual beta widths of P55 and P65 on the central transect. Each contains **25 newly closed attracting cycles**, spaced by approximately **8.97e-9** and **1.27e-9** in beta, respectively. These are interior samples from 2% to 98% of the previously estimated stability interval of the symmetric cycle. Open circles show the boundary estimates, not newly sampled attracting cycles. The upper-right rows separate the six families categorically while retaining a shared physical beta axis.

Every new view sample is checked with the original matrix-exponential flow; ten new sheet points and the midpoint of each narrow-interval profile also receive independent full-field variational checks. The final sample set passes the closure, multiplier and attraction gates. For P65, the surface retains the earlier negative half-return multiplier, approximately -0.48333. An initial attempt to move the display representatives to +0.5 left 35 unresolved points and is retained as a numerical limitation, not an absent layer. Its normalized +0.5 catalogue identity is unchanged. [The view data, checks, and reproduction commands](../results/chua-layer-atlas/readme-layer-view/README.md) are separate from the original 9 by 9 atlas grids.

## Parameter domain and identity convention

The model and original domain are unchanged:

```text
dx/dt = alpha [y - x - h(x)]
dy/dt = x - y + z
dz/dt = -beta y
h(x) = m1*x + (m0-m1)/2 * (|x+1| - |x-1|)

alpha in [8.94, 9.06]
beta  in [14.24, 14.40]
m0    in [-8/7 - 0.006, -8/7 + 0.006]
m1    = -5/7
```

A family label groups a periodic branch with the symmetry partners and period-doubled descendants that we have explicitly traced back to it. It is different from a connected component of colored grid nodes, a number of maxima, or a count of attractors at one parameter point.

To match catalogue entries, roots are continued to alpha = 9, m0 = -8/7. Symmetric roots are normalized to half-return multiplier +0.5; asymmetric roots to full-return multiplier -0.5. After tracing parent and descendant branches, roots are merged when their symmetry class agrees, beta differs by less than 1e-7, and full period differs by less than 1e-5. The smallest separations in the final catalogue are larger than these merge tolerances. This is a numerical catalogue-matching convention, not a theorem about global connectivity.

| Catalogue group | Families | Meaning |
|---|---:|---|
| S01–S11 | 11 | Symmetric parent families from the earlier central census |
| A01–A06 | 6 | Asymmetric parent families from that census |
| P55, P65 | 2 | New members of the thin period-adding sequence |
| E01–E13 | 13 | Additional families entering the box away from the central transect |
| Total | **32** | Distinct normalized roots under the stated convention |

The 13 E-family reference roots lie outside beta = 14.24–14.40, but continued attracting representatives lie inside the original three-dimensional box. A single central transect therefore misses them even with an arbitrarily fine beta mesh.

A separate [m0-m1 plane study](chua-slope-plane.md) varies both diode slopes at fixed alpha = 9 and beta = 100/7. It shows curved regular bands and a local magnification, with five- and seven-peak examples checked independently. This is a different parameter section; its bands have not all been matched to the 32 entries counted here.

Tracing branch relationships also prevents overcounting. The earlier 30-maximum example in A03 is a doubled descendant of a 15-maximum parent; the 60-maximum example in A05 descends from a 30-maximum parent. Off-center examples with 16 and 8 maxima lead back to the same four-maximum E06 family. Positive and negative inversion partners are counted as two attractors when both coexist, but as one family in this catalogue.

The [registry](../results/chua-layer-atlas/family-registry.json), [branch-relationship records](../results/chua-layer-atlas/offcenter-branch-relations.json), and [behaviour table](../results/chua-layer-atlas/family-catalog.csv) preserve the individual catalogue labels and parameters.

## Stability widths below the original grid resolution

The old 41-point beta axis has spacing **0.004**. The new 65-maximum member has a symmetric cycle stable over an interval only **3.1759e-8** wide on the central transect: about **126,000 times narrower** than that spacing.

![Six shrinking stability intervals and their periods](assets/chua-refined-adding.png)

| Maxima per full cycle | Upward section returns | Example full period | Width from fold to symmetry breaking |
|---:|---:|---:|---:|
| 15 | 3 | 32.607845 | 1.9111078e-4 |
| 25 | 5 | 54.167078 | 4.8723972e-5 |
| 35 | 7 | 75.749507 | 9.2420990e-6 |
| 45 | 9 | 97.340923 | 1.5063203e-6 |
| 55 | 11 | 118.934625 | 2.2413232e-7 |
| 65 | 13 | 140.529172 | 3.1759077e-8 |

The 55- and 65-maximum folds are at beta approximately 14.306295580122 and 14.306335389782. These are rounded numerical estimates, not certified intervals. The width describes the stability interval of the symmetric cycle only; asymmetric and doubled descendants can extend the full regular window.

The full period increases by approximately 21.6 each time, while the stability interval shrinks by a factor of about 6,018 from the first to the sixth member. The construction inserts another near-parent return into a half-period itinerary and then solves the closing and stability equations. Independent full-field integration verifies the resulting attracting cycle. The 65-maximum Radau check initially failed the 2e-7 closure gate; tighter tolerances and a smaller maximum step reduced the error from 2.32e-7 to 3.03e-9. Both trials are retained.

The six points suggested a continuing hierarchy. A separate [interval proof](chua-infinity-certificate.md) now encloses the accumulation point and establishes infinitely many windows. The [finite-period estimate](../results/chua-finite-width/README.md) gives width bounds for a sequence approaching that point from signed period 54 onward. Neither result excludes other families between the sampled windows.

## Birth, loss of attraction, and apparent disappearance

For the two broad five-maximum families S08 and S11, the earlier [bifurcation study](chua-layer-census.md#bifurcations-and-loss-of-attraction) established the sequence obtained when beta decreases:

1. A stable and a saddle periodic orbit meet at a fold of cycles. Crossing it creates an attracting regular window.
2. A symmetry-breaking transition replaces the attracting inversion-symmetric cycle with two attracting asymmetric partners.
3. A transverse full-return multiplier reaches -1 and a period-doubled attracting branch appears. The original orbit survives as an unstable orbit.

These are distinct events. Loss of attraction does not imply destruction of the periodic orbit. A branch clipped by the atlas boundary has not reached a dynamical endpoint. Nor does a failed numerical corrector establish an endpoint.

The last issue matters in the refinement. E09 bends strongly, and the initial fixed-itinerary corrector made nonlocal continuation jumps or failed. An automatic event map, with small parameter steps, bounded predictor corrections, and a half-period inversion check, recovers the branch more reliably. For example, at alpha = 9, m0 = -8/7 + 0.0015 the recovered representative is near beta = **14.414971**, whereas the initial continuation had selected a root near **14.408665**. The initial attempt is retained as rejected continuation evidence and is excluded from the displayed E09 samples. The recovered sample itineraries agree; these results do not establish that a change of diode-crossing itinerary caused the initial failures.

Bounded small-step affine continuation agrees with the automatic map to about 1e-11 in beta on five control paths and fills the remaining E09 grid points. Missing E13 samples in the original 9 by 9 atlas remain marked unresolved; the newer view solves all of its selected locations near the visible box, without claiming complete coverage outside that selection. The full 65-member boundary continuation also encountered numerical limits, so P65 is displayed through attracting representatives, not a claimed complete boundary surface. Global crises, endpoints of entire cascades, and all connections between these patches remain undetermined.

## Coexistence at a fixed parameter tuple

At the single parameter tuple

```text
alpha = 9.06, beta = 14.3458, m0 = -8/7 + 0.006, m1 = -5/7
```

both broad families have attracting asymmetric partners:

| Cycle pair | Family | Maxima | Full period | Dominant transverse multiplier |
|---|---|---:|---:|---:|
| F1a, F1b | S08 | 5 | 10.852791855 | -0.07129737 |
| F2a, F2b | S11 | 5 | 14.499251118 | -0.01252875 |

Thus **four distinct attracting cycles coexist**. Independent Radau closure errors are below 1.1e-9, and independent variational multiplier discrepancies are below 6.6e-9. The minimum distance between their upward section points is about 0.001308. The section points, full orbits, and numerical checks are saved in [four-cycles.json](../results/chua-layer-atlas/four-cycles.json).

![Four coexisting cycles and computed basin outcomes](assets/chua-four-cycle-overlap.png)

The overlap concerns regions in **parameter space**. It does not mean that two distinct periodic trajectories cross at the same point in state space. At fixed parameters the initial state determines which basin is followed. The pink atlas can merge these outcomes into one regular label, hiding both their identity and multiplicity.

We sampled 40,401 starts on x = 0, y in [0.19, 0.30], z in [-0.54, -0.30]. All reached one of the four cycles in the two full-grid calculations. Halving the RK4 step from 0.00125 to 0.000625 preserved only **50.44% of individual labels**, although the four sampled area fractions changed by at most **0.213 percentage points**. The finer fractions are approximately 29.55%, 28.74%, 20.67%, and 21.04%. These are fractions of this sampled rectangle, not complete basin volumes or certified probabilities.

The basin image is therefore **not pointwise converged**. A third step on a subset also changed many labels. We do not infer a basin-boundary dimension, Wada property, or exact fractal geometry from the image. The fixed-step perturbation experiment is retained as a sensitivity diagnostic, including its unresolved smallest perturbations.

For the finer full grid, numerical capture is assigned after eight consecutive upward returns within 2e-6 of a reference section point. The median completion time for that criterion is 198.9, the 99th percentile is 490.3, and the maximum is 831.1. These times include the eight-return confirmation delay and are not pure chaotic-transient lifetimes. Among 1,024 selected starts, 566 have positive finite-time exponents in all four windows during the initial 80 time units. This demonstrates strong transient instability before capture and explains why a short scan can resemble chaos even at a parameter point supporting attracting cycles. It does not establish a coexisting asymptotic chaotic attractor.

## Dynamical characteristics of the families

The reference cycles differ in spatial extent, temporal structure and symmetry:

- E06 remains near one outer scroll; the other reference representatives visit both outer regions.
- Peak counts range across distinct recurrence patterns, including 5, 15, 35 and 65 peaks per full cycle. Longer cycles can make nearly coincident passes in state space.
- S08 and S11 both have five peaks, but their reference periods are approximately 10.89 and 14.50, with different waveforms.
- Twenty-three representatives have half-period inversion symmetry and nine are asymmetric. Symmetry can change along a family's descendant branches.

Several families have almost indistinguishable outlines. Their identity therefore also uses continuation, parentage and parameter location. These identities do not require distinct orbit silhouettes or coexistence at a common parameter tuple.

The [gallery of all 32 families](chua-family-gallery.md) provides an individual figure for every reference representative: orbit outline, the complete time signal, and ordered peak heights. Two overview sheets use identical coordinate scales. An [offline interactive comparison](../results/chua-layer-atlas/family-gallery.html) overlays any two families in 3D and compares their signals, with a phase-shift control for the second signal.

S08 and S11 illustrate different five-peak patterns. S04 and P65 illustrate similar orbit outlines with different recurrence lengths.

<details>
<summary>Show all 32 reference portraits in this report</summary>

Blue marks the first half of each cycle and orange the second. Every panel uses the same x-z scales. Each family is shown at its own reference beta; these are different parameter choices. The individual gallery cards reveal the time signal and peak sequence that the outlines can hide.

![First sixteen reference portraits](assets/chua-families/overview-1.png)

![Second sixteen reference portraits](assets/chua-families/overview-2.png)

</details>

Peak count alone is inadequate: S08 and S11 both have five maxima, yet different periods and orbit geometry. The catalogue also separates symmetry, number of section returns, average state, and transverse contraction.

| Representative | Main distinction | Period at the normalized reference root |
|---|---|---:|
| E06 | Four maxima; one-scroll biased motion, with x approximately in [-2.208, 0.341] and mean x = -1.242 | 9.565440 |
| S08 | Five maxima; visits both outer regions, with half-period inversion symmetry | 10.891608 |
| S11 | Five maxima; another double-scroll geometry and a longer cycle | 14.495248 |
| A03 | Asymmetric 15-maximum parent of the earlier 30-maximum example | 32.468735 |
| A05 | Asymmetric 30-maximum parent of the earlier 60-maximum example | 64.969283 |
| P55 | Eleven section returns; repeated near-parent excursions | 118.934493 |
| P65 | Thirteen section returns; still longer recurrence | 140.529123 |

These rows use each family's own reference beta at alpha = 9, m0 = -8/7; they are not a coexistence comparison. E06's reference beta lies outside the original beta range, while its continued sheet enters the original box. Every other normalized representative in this catalogue visits both x < -1 and x > 1. The inversion partner of an asymmetric representative reverses its mean state.

For a dominant transverse multiplier magnitude rho, -T/log(rho) gives an asymptotic local relaxation time in physical time units. Normalization fixes rho near 0.25 for symmetric roots and 0.5 for asymmetric roots, so differences at these roots partly reflect the chosen normalization and period. This is not a measurement of basin capture time. At the actual four-cycle overlap, F2 contracts more strongly per cycle despite having a longer period than F1.

## Numerical evidence and remaining limits

The off-center search uses four m0 offsets (-0.006, -0.003, +0.003, +0.006), alpha = 9, 10,241 beta nodes per slice, three starts, RK4 step 0.00125, a 2,000-unit transient and 2,400-unit observation. Late peaks select candidates. Nearby screen fragments are coalesced before selection; 23 of 24 selected candidates pass independent cycle checks. The unresolved candidate is retained. Several accepted candidates have the same parent, giving 13 additional catalogue entries after tracing branch relationships and continuing to the reference section.

The original refined atlas contains 2,587 representative samples: 31 complete 9 by 9 (alpha, m0) grids and 76 of 81 E13 points. Of these representatives, 1,125 lie inside the original beta box. Twelve families also have fold and symmetry boundaries on their grids: S01–S11 and P55. All saved final sheet samples are checked against the original matrix-exponential implementation. Two in-box representatives per family receive independent full-field variational integration. The [audit](../results/chua-layer-atlas/atlas-audit.json) records every gate, maximum discrepancy, and incomplete grid; it does not treat missing points as absent branches. The newer 5,447-sample README view has its own [audit](../results/chua-layer-atlas/readme-layer-view/audit.json); these totals overlap and must not be added as distinct samples.

For the twelve bounded sheets, fresh midpoint solves compare cubic interpolation with exact continuation. Maximum beta errors are of order 1e-9–1e-8; the largest error relative to the symmetric-cycle stability width is about 3.03%, for P55. This check does not justify interpolating P65's extremely thin stable interval or smoothing the strongly bending E09 patch. Displayed straight segments are visual guides only.

The audit is numerical, not an interval proof. Sampling can still miss thinner windows and inaccessible basins. The catalogue does not bound all possible periods, close all global continuations, or establish an exact finite or infinite total. The dataset supplies labelled branches, stability checks and coexistence examples at scales unresolved by the original grid.

Shrinking periodic-window structures are already known in experimental Chua circuits; see [Maranhão et al.](https://arxiv.org/abs/0712.3842) and [de Sousa et al.](https://arxiv.org/abs/1509.08425). Those experimental models and parameter sections do not prove an infinite attracting hierarchy in this repository's exact box. The contribution here is the quantitative refinement and verification of this particular atlas.

Reproduction commands, compact data, retained unsuccessful trials, and checksums are in the [data README](../results/chua-layer-atlas/README.md).
