# Predict and verify a periodic orbit

[Atlas home](../../README.md) · [Research reports](../../docs/README.md) · [Programs](../README.md) · [Data and verification](../../results/README.md)

For a known record use [predict_layer.py](predict_layer.py) to get its counts, width, certified settings and knot evidence. To start from an exact β use [scan.py](scan.py). [Examples and scope](../../results/chua-global/SCAN.md) include changing the controls.

A trial crossing selects a neighborhood of an orbit. Join the flights between diode switches, then impose a return multiplier to pick a point in the stability window. This point is the **marker**. As the circuit changes, the solver predicts where to set β to recover that multiplier.

[Derivation](../../docs/chua-layer-forecast.md#the-rule) · [All reproduction commands](../../results/chua-layer-forecast/README.md) · [Interactive E06 example](https://griboedow.github.io/research/chua-gpu-atlas/?orbit=E06&shift=100#explore)

[Search by desired properties](../../results/chua-design/README.md) · [Estimate widths](../../results/chua-width/README.md) · [Check parameter tolerances](../../results/chua-robust/README.md) · [Identify a circuit from voltage](../../results/chua-signal/README.md)

## One forecast from scratch

Start on the outward section $x=1$ at $\beta=14.227785$ with $(\alpha,m_0,m_1)=(9,-8/7,-5/7)$ and $\gamma=0$. Look for four maxima of $x$ per period near the trial coordinates $(y,z)=(0.044048,-0.153682)$. The code uses only these inputs and the requested change in the circuit.

Run from the repository root in an activated Python 3.12 environment on Linux. This example uses the CPU and prebuilt Python packages. Keep assertions enabled for the interval checks.

```sh
cd research/chua_layer_atlas
python -m pip install -r ../chua_word_prediction/requirements.txt
export OPENBLAS_NUM_THREADS=1
PYTHONPATH="../chua_word_prediction${PYTHONPATH:+:$PYTHONPATH}" python - <<'PY'
from section import find
from card import describe
from polish import polish
from accuracy import forecast, check

# Solve at the specified beta and identify the knot.
hit, = find(4, "14.227785", "0.044048", "-0.153682", level=26)
row = hit["root"].copy()
card = describe(row)
print(card["period"], card["section_returns"], card["members"][0]["knot"])

# On the classical slice, adjust beta for a return multiplier of -1/2.
offsets = row.pop("offsets")
assert offsets == ["0", "0", "0"] and row["inv"] == 1
marker = polish(row)
print(describe(marker, marked=True)["beta"])

# Change alpha, m0 and m1. Record the prediction before checking it.
prediction = forecast(marker, ["0.006", "-0.00035", "0.00027"])
print(prediction["beta"])
result = check(prediction)
print(result["beta_error_upper"], result["peaks"], result["returns"])
PY
```

| Step | What to look for |
|---|---|
| Specified β | Period ≈ 9.56544384, one upward crossing of $x=0$ per period and an unknot |
| Starting marker | β ≈ 14.22778519454159, slightly above the trial setting |
| Predicted marker | β ≈ 14.24075582731719 after changing the three parameters |
| Interval checks | Absolute error below $1.58\times10^{-39}$ for the **full** predicted decimal, four peaks and one upward crossing |

Compare the result with **E06** in [accuracy.json](../../results/chua-layer-forecast/accuracy.json). The entry records two checks. One encloses the exact marker and bounds the prediction error. The other proves attraction at the printed β. Both concern the destination. Proving a continuous connection along a path requires [a separate calculation](BRANCH.md).

For a sampled trace and planar diagram, change the call to `card = describe(row, samples=96, pd=True)`. Inspect `txyz` and `PD` in each member. The two entries in `members` are related by inversion. The [E06 gallery card](../../docs/chua-layer-cards.md#e06) shows the member with negative mean $x$.

## Choose a starting point

| What you know | Where to start |
|---|---|
| A trial crossing and peak count | [section.py](section.py) returns a list of certified hits. The example expects one. An empty list leaves the search unresolved. |
| A sequence of outer visits | [seeds.py](seeds.py) searches for candidate markers. [Build the C++ helper](../../results/chua-layer-forecast/README.md#start-with-integer-input-only) for this route. One itinerary can select [several orbits](WINDOWS.md#a-counterexample-to-uniqueness). |
| A reference ID such as P85 | [addresses.csv](addresses.csv) supplies discrete inputs for the 34 cards and four extra examples. Follow the [batch calculation](../../results/chua-layer-forecast/README.md#high-precision-forecasts) to select an ID. |

## Follow the calculation

| Task | Implementation and checks |
|---|---|
| Reconstruct the orbit | [card.py](card.py) reports period, spectral radius of the full return, voltage range, means and knot data. [validate.py](validate.py) keeps the fixed β and multiplier equations separate. |
| Forecast β and period | [accuracy.py](accuracy.py) calls [precise.py](precise.py) for the Taylor expansion and runs both interval checks. Keep decimal strings throughout. |
| Prescribe β as well | [atlas.py](atlas.py) accepts a fourth increment in `forecast` mode. Check the resulting rows using `check --fields fixed` as described in the [comparison protocol](../../results/chua-layer-forecast/README.md#reproduce-the-comparison). |
| Locate the stability interval | [window.py](window.py) and [narrow.py](narrow.py) follow each side of the marker. [Window widths](WINDOWS.md) depend on numerical continuation even when the endpoint roots are certified. |
| Recover topology | [Voltage ranks](VOLTAGE.md) and [polygon isotopy](ISOTOPY.md) give two routes to a diagram. [Joint diagrams](LINKS.md) treat several cycles at identical parameters. |
| Investigate a turning point | [Follow the marker](BRANCH.md), [check it a second way](CONTINUATION.md), then inspect the [local fold](FOLD.md) and [bounds on both sides](APPROACH.md). |

Run `python -m unittest -v` from this directory for regression tests. The [full comparison](../../results/chua-layer-forecast/README.md#reproduce-the-comparison) also rebuilds the cards and checks the diagrams against the published examples.
