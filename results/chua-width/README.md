# How wide is a Chua stability window?

A single interior orbit gives a first estimate of the β width. Three interior derivatives improve it substantially. For **115 selected windows** the three-point prediction differs from the interval result by less than **3 parts per billion** in relative width. Over [all 538 original predictions](../chua-global/SCAN.md) the maximum relative error is below 5.026 parts per million. These are measured errors on the specified examples. The formula below explains both its success and a large error in the simpler approximation.

[Find settings](../chua-design/README.md) · [Verified windows](verified.json) · [Proof for 75 peaks](../chua-contrast/README.md) · [Parameter tolerances](../chua-robust/README.md)

## Why a narrow window can disappear

The [peak search](../chua-peak-search/README.md) gives an attracting example at every count from 3 to 110 and seven higher counts. At **94 of the 115** windows there is no binary64 value of β strictly between the two verified boundaries. More integration steps at a rounded parameter cannot recover that missing parameter.

For instance K75 needs a width of about $6.57\times10^{-59}$ near β = 14.29. The other [75-peak example](../chua-contrast/README.md), P75, has a window roughly $6.69\times10^{49}$ times as wide. The two cycles even have [different knots](../../research/chua_layer_atlas/FOX75.md).

## One derivative

Use the classical line $(\alpha,m_0,m_1,\gamma)=(9,-8/7,-5/7,0)$ and vary β. Match the affine flights at $x=\pm1$ with shooting residual $F(u,\beta)$, where $u$ contains the section coordinates and flight times. A signed return closes either directly ($s=1$) or after half a period and central inversion ($s=-1$). The latter squares to the ordinary full return.

Write $\tau$ and $D$ for the signed two-dimensional return trace and determinant. When $|D|<1$, strict transverse attraction is equivalent to $|q|<1$ for

$$
q=\frac{\tau}{1+D},\qquad G=(F,\tau-q(1+D)),\qquad J=G_{(u,\beta)}.
$$

Suppose a connected branch of primitive cycles has transverse first exits, fixed itinerary, $|D|<1$, a nonsingular $J$ and a regular parameterization over $-1<q<1$ with finite endpoint limits. Solve one linear system at any known point $q_*$,

$$
Jv=(0,\ldots,0,1+D)^T,\qquad v_{\rm last}=\beta'(q_*).
$$

The [determinant identity](../chua-contrast/README.md#why-there-is-no-hidden-turn-in-β) gives

$$
|\beta'(q)|=(1-q)\psi(q),\qquad
\psi(q)=\frac{(1+D)^2\prod_i|v_{i,x}|}{|\det J|}>0,
$$

where $v_{i,x}$ is the terminal x velocity on each flight. Indeed, eliminating flight times from $F_u$ extracts those velocities. Eliminating the successive section variations leaves $I-P$ for the signed return derivative $P$. Its determinant is $(1+D)(1-q)$. Cramer's rule supplies the other factor $1+D$. Consequently β cannot reverse direction inside the interval. Integrating gives an **exact width formula** and a **single-point prediction**,

$$
W=\int_{-1}^1 (1-q)\psi(q)\,dq,\qquad
W_1=\frac{2|\beta'(q_*)|}{1-q_*}.
$$

If $\psi(q)/\psi(q_*)$ stays within $1\pm\epsilon$, then $|W/W_1-1|\le\epsilon$. The [interval proof](../chua-contrast/README.md#predicting-the-width-from-inside) can bound this variation directly from a single enclosure. Of 99 one-cell proofs, 75 give a bound below 1%. For K75 it is below $1.37\times10^{-19}$. A loose bound is inconclusive.

The marker used here has a signed return multiplier $\lambda=-s/2$, so $q_*=(\lambda+D/\lambda)/(1+D)$. The numerical program uses the full flow trace after removing the unit tangent multiplier. The interval calculation projects onto transverse sections. On a closed solution the two signed traces agree. Only the derivative along the solution graph is used.

## Three derivatives

Let $g=|\beta'|$ and $a=\sqrt{3/5}$. Continue to three interior values of $q$ and apply Gauss–Legendre quadrature,

$$
W_3=\frac{5g(-a)+8g(0)+5g(a)}{9}.
$$

Continuation may need additional intermediate Newton steps. Neither estimate solves for an endpoint. This rule integrates polynomials of degree at most five exactly. If $g$ extends to a $C^6$ function on the closed interval, then $|W-W_3|\le\max |g^{(6)}|/15750$. To see this, integrate the degree-five Hermite interpolant matching values and first derivatives at all three nodes. Its integral is the same quadrature sum, and the integrated remainder factor is $\int_{-1}^1(q^3-3q/5)^2\,dq/6!=1/15750$. The program does not estimate that sixth derivative.

**Where the simpler rule fails.** On K10 the single-marker error reaches 35.2%. The ten-peak cycle shrinks onto a five-peak parent and the regular fold argument fails at $q=1$. The [separate proof](../chua-contrast/README.md) follows squared amplitude through the limit. The regular-chart identity alone cannot guarantee a complete chart or a small error. Any encounter with grazing, a change of itinerary or a loss of regularity requires its own continuation test.

## Checks against endpoints

The errors below are $|W_j/W-1|$. The three rows overlap. The first two comparisons are retrospective. For the third, we saved the predictions before computing comparison endpoints for every tenth address starting at zero-based index 7, plus both 55-peak test addresses. This checks predictions for these addresses, without implying statistical independence. Both numerical paths use the same flow equations.

| Source | Single-point errors below 1% | Largest single-point error | Largest three-point error | Reference |
|---|---:|---:|---:|---|
| [115 peak-search witnesses](peaks.json) | 112 / 115 | 35.202% | < 3 × 10⁻⁹ | [Interval widths](verified.json) |
| [34 markers and four tests](markers.json) | 27 / 38 | 9.230% | < 5.1 × 10⁻⁶ | [Archived endpoint separations](../chua-layer-forecast/forecast.csv) |
| [40 critical-word tests](word-checks.json) | 36 / 40 | 35.202% | < 2.6 × 10⁻⁷ | Separate numerical endpoint solves |

The [389 predictions](../chua-design/words.json) contain the marker, its slope (`slope`), $W_1$ (`tangent`) and $W_3$ (`interior`). They were generated from the chart and word. Their saved SHA-256 is `fa7d319f92dad5d434c971fb4e879f6f7a86a62c8b3e6229a64fd6243ac46e71`. The 40 comparisons use numerical continuation and are distinct from the proofs of marker existence and tolerance.

## Reproduce the calculations

From the repository root, install the [solver dependencies](../../research/chua_word_prediction/requirements.txt) and leave Python assertions enabled. Start with one window.

```sh
export OPENBLAS_NUM_THREADS=1
python research/chua_layer_atlas/width.py predict results/chua-peak-search/peaks.jsonl --only K75
python research/chua_layer_atlas/width_check.py --cache /tmp/one-window --only 75
```

Run all three numerical comparisons with separate prediction and scoring commands. The score for the peak-search file uses the original numerical endpoints. The final replay below compares the stored prediction with both ends of each certified width enclosure.

```sh
python research/chua_layer_atlas/seeds.py >/tmp/roots.json
python research/chua_layer_atlas/width.py predict /tmp/roots.json --jobs 2 >/tmp/markers.json
python research/chua_layer_atlas/width.py score /tmp/markers.json
python research/chua_layer_atlas/width.py predict results/chua-peak-search/peaks.jsonl --jobs 2 >/tmp/peaks.json
python research/chua_layer_atlas/width.py score /tmp/peaks.json
python research/chua_layer_atlas/design_words.py --jobs 2 >/tmp/words.json
python research/chua_layer_atlas/design_words.py --compare /tmp/words.json --jobs 2 >/tmp/word-checks.json
```

To reproduce the interval results, use a fresh directory. The [budget](budget.json) contains the cell counts and precision, with a special [period-doubling verifier](../../research/chua_layer_atlas/contrast_flip.py) for K10. The full calculation can take several minutes.

```sh
python research/chua_peak_search/verify.py results/chua-peak-search/peaks.jsonl --jobs 2 >/tmp/checked-peaks.jsonl
python research/chua_layer_atlas/width_check.py --cache /tmp/windows --jobs 2
python research/chua_layer_atlas/width_summary.py /tmp/windows /tmp/checked-peaks.jsonl
```

[The collector](../../research/chua_layer_atlas/width_summary.py) checks the source β, peak and return counts, marker clearance and prediction error. It determines binary64 availability from both the inner and outer endpoint bounds. For each lower bound it takes the smallest representable number strictly above that bound and compares it with the upper limit. Both tests must agree. These calculations certify specific branches. Other windows can coexist or contain the same peak count.
