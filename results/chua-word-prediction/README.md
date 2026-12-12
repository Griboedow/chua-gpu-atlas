# Word predictions and independent checks

Read the [rule, examples and two braid identities](../../docs/chua-word-prediction.md). [predictions.csv](predictions.csv) contains the main comparison. [pair-55.csv](pair-55.csv) is the separately tested pair with $m=8$ on the S08 return. [torus.svg](torus.svg) shows standard representatives.

The section is $\alpha=9$, $m_0=-8/7$, $m_1=-5/7$, $\gamma=0$. Each row has its own β. All commands below run from the repository root in Bash. Python 3.12 was used on Linux. Keep assertions enabled.

## Reproduce

The symbolic part uses the Python standard library. The first example gives a braid and its closed-form name. For words outside the two series the returned braid specifies the predicted knot, even when the name field is null.

```bash
D=research/chua_word_prediction
python "$D/model.py" CRLRRRLRLR
python "$D/quadratic_words.py" 25
python "$D/audit_words.py" > quadratic-witnesses.json
python "$D/model.py" --batch | sha256sum
```

The SHA-256 digest of the 387 symbolic forecasts with LF line endings is `844eff4a3288c7ac325f598d4e8ae43e55cf5da3b776fdb4a917b7f3d50c2c57`. This is a local reproducibility check. The model was developed with access to the earlier atlas. No independent public preregistration is claimed.

The full run solves each orbit, checks it by interval arithmetic and independently extracts diagrams. It requires the packages in [requirements.txt](../../research/chua_word_prediction/requirements.txt).

```bash
D=research/chua_word_prediction
python -m pip install -r "$D/requirements.txt"
python "$D/predict.py" --m 8 --output pair.csv
python "$D/predict.py" --word CRLLLRL --chart E05
python "$D/predict.py" --batch --jobs 4 --output regenerated.csv
python "$D/predict.py" --replay results/chua-word-prediction/predictions.csv --jobs 4
python "$D/gallery.py" > torus.svg
(cd "$D" && python -m unittest -v test_model)
```

The generator does not read the results tables. Replay requires the full ordered list, compares β and period to absolute tolerance $10^{-30}$ and supplies the archived decimal β directly to the verifier. Other saved fields must match. A nonzero exit indicates a failed or unresolved comparison. Numerical precision, step size, diagram simplification limits and package versions can affect reproducibility outside the tested cases. Do not truncate β for a test. The regression suite checks the two displayed 12-place β values separately.

## What the columns measure

| Columns | Interpretation |
|---|---|
| chart, word | Short return used to start the lift and critical word of the scalar model |
| peaks, upward_returns, symmetric, lobes, outer_visits | Predicted counts and symmetry for the full physical cycle, checked against the enclosed flights |
| radius | Target full-period transverse spectral radius from the chosen multiplier convention |
| knot | Predicted knot from the model braid, with negative torus exponent denoting a mirror |
| beta, period | Numerical solution at the return-map marker, written with 38 significant figures. The verifier checks the period to absolute tolerance $10^{-12}$, so the extra printed digits are for replay |
| interval | Status of the fixed-β existence, counts, symmetry, period and attraction checks |
| y_order, y_code | Whether the measured $|y|$ order agrees with the model's reversed scalar order, and the threshold code relative to the original C hit. These are diagnostics, excluded from the knot score |
| orbit_1, orbit_2, views | Two independently extracted knot labels and the corresponding projection indices |
| jones, comparison | Model Jones polynomial in Regina's variable and agreement of knot labels and all three polynomials |

### Scalar words and continuous parameters

[quadratic_words.py](../../research/chua_word_prediction/quadratic_words.py) tests whether the critical value itinerary is maximal in the parity order. [audit_words.py](../../research/chua_word_prediction/audit_words.py) checks all 4,095 possible strings through length 12. For each of the 380 accepted strings it encloses a critical parameter by dyadic arithmetic. The intermediate signs and a final sign change or exact zero give existence by continuity and exclude shorter critical periods. This checks the scalar model only. The batch also includes selected longer words.

[lift.py](../../research/chua_word_prediction/lift.py) uses one rounded initial guess for each of three **short** Chua returns. [return_map.py](../../research/chua_word_prediction/return_map.py) finds a trace-zero fixed point of the signed return and scales its local curvature and parameter sensitivity. Starting at the superstable quadratic orbit, it interpolates the map from $(u,v)\mapsto(u^2+c,0)$ to the two-dimensional signed Chua map in those coordinates. It simultaneously moves the target multiplier from zero to $+1/2$ for an odd word or $-1/2$ for an even word. The Chua map is evaluated with matrix exponentials and implicit flight times. [polish.py](../../research/chua_word_prediction/polish.py) solves the flight matching and trace equations at higher precision. This is a numerical boundary value calculation. It uses no target orbit, target β, target period or target diagram. It supplies one candidate per input.

### Fixed-parameter verification

[enclose.py](../../research/chua_word_prediction/enclose.py) and [verify.py](../../research/chua_word_prediction/verify.py) reconstruct the orbit at fixed β. A numerical correction supplies centers only. The interval calculation at 125 decimal digits uses section boxes of radius $10^{-62}$ and a β radius of $10^{-85}$ around the exact printed decimal. Each section time passes an interval Newton inclusion. A Krawczyk inclusion for the cyclic two-coordinate return equations proves local existence and uniqueness in the boxes. The verifier checks every first hit, transversality, $x=0$ crossings, simple extrema, primitive period and the claimed inversion symmetry or its absence. The return determinant is intersected with its Liouville enclosure. The three strict Schur inequalities verify attraction. The full-period radius must be within $10^{-12}$ of the target.

### Geometric checks

[polygon.py](../../research/chua_word_prediction/polygon.py) samples the analytic flights, splitting central passages at $x=0$. It rounds coordinates to a grid of spacing $10^{-26}$ before applying an orientation-preserving integer projection. Segment intersections, crossing depths and crossing order then use integer and rational operations. For $n\le10$ the two resolutions are 96 and 192 subdivisions per arc, and for longer words they are 192 and 384. The two view lists are fixed before comparison. A second view in the corresponding list is tried if the first simplification leaves more than 80 crossings. This choice never tests the predicted name.

[knots.py](../../research/chua_word_prediction/knots.py) simplifies via Regina and Spherogram. A crossing-free reduction identifies the unknot. For a visible connected sum each factor is identified separately. Standard torus diagrams can be matched by type III moves. A second test extracts a braid whose reclosed diagram must have the same Regina signature with reflection disabled. [torus.py](../../research/chua_word_prediction/torus.py) compares powers in the faithful Artin action on the free group. For an $s$-strand braid $B$ of exponent sum $(s-1)q$ the test is

$$
B^s=(\sigma_1\cdots\sigma_{s-1})^{qs}.
$$

With coprime $s,q$ this proves that the braid closes to $T(s,q)$ by [uniqueness of roots up to conjugacy](https://arxiv.org/abs/math/0306070). See also [Basic results on braid groups](https://arxiv.org/abs/1010.0321). The Jones polynomial is a cross-check. These original sampled polygons were only numerical approximations to the flow. The later [interval isotopy and exact diagram checks](../chua-extended-knots/README.md#all-423-card-and-critical-word-knots) certify all 389 word records with their own meshes. The [alternating S08 calculation](../chua-torus-diagrams/README.md) also tests the physical braid at orders beyond this original experiment.

## Totals

The main table contains 231 unknots, 54 square knots, nine sums of $T(2,5)$ with its mirror, 66 trefoils of either handedness, 12 mirrors of $T(2,5)$ and three each of the mirrors of $T(3,5)$, $T(3,7)$, $T(4,7)$, $T(4,9)$ and $T(5,9)$. Both diagram calculations agree with the model in every row. The additional pair contains an unknot and $T(5,-11)$.

For an independent search using only the number of voltage peaks see [verified peak-count witnesses](../chua-peak-search/README.md). The independent [knot census](../chua-peak-knots/README.md) gives exact diagrams for those records.
