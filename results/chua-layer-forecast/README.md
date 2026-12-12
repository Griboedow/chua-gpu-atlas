# Chua layer forecasts and checks

[Rule, proof and limits](../../docs/chua-layer-forecast.md) · [Code](../../research/chua_layer_atlas/) · [Original cards](../chua-layer-cards/cards.json)

The starting slice is $(\alpha,m_0,m_1)=(9,-8/7,-5/7)$ with $\gamma=0$. All offsets are added to these rational values. The test displacement is $(0.006,-0.00035,0.00027)$. For example, P85 moves to a predicted $\beta=14.324583158582378$. The exact normalized value starts with 14.32458315858230097. Both settings support a verified attracting orbit. Keep decimal strings when working with narrow windows.

| File | Meaning |
|---|---|
| [cards.json](cards.json) | 34 reconstructed and four additional normalized cards, both partners where distinct. The period, full transverse spectrum, mean and continuous voltage range are interval outputs. |
| [forecast.csv](forecast.csv) | Predictions, error bounds and events. The base and shifted marker boxes have circuit radius $10^{-64}$ in three coordinates, shooting radius $10^{-42}$. Fixed-forecast checks use $10^{-50}$ in all four parameters and $10^{-36}$ in section coordinates. These are local proof boxes, not window widths. Gradients are numerical. |
| [voltage_marked.jsonl](voltage_marked.jsonl) | Discrete voltage ranks, counts of strip tests and predicted knot names. |
| [isotopy_normalized.json](isotopy_normalized.json), [shift-knots.json](shift-knots.json) | Independent polygon certificates at the two normalized settings. The hash identifies the integer vertices. Recompute the tests to verify the bounds. |
| [ambiguity.json](ambiguity.json), [split.json](split.json) | Two solutions with one extended address at a fixed multiplier, then two at one identical circuit setting. The split path and additional event locations are numerical. |
| [peak_windows.csv](peak_windows.csv) | Numerical continuation of the 115 separate peak-search examples. Decimal output precision does not establish accuracy. |
| [challenge.json](challenge.json), [peak-event.json](peak-event.json) | Five additional signed words, all 49 base results, the unresolved target and a validated disappearance of a maximum. |

## Start with one orbit

Run from the repository root on Linux with Python 3.12. Keep assertions enabled.

~~~sh
cd research/chua_layer_atlas
export OPENBLAS_NUM_THREADS=1
python -m pip install -r ../chua_word_prediction/requirements.txt
python section.py 4 14.227785 0.044048 -0.153682 --level 26 >/tmp/hit.json
python card.py /tmp/hit.json --samples 96 --pd >/tmp/orbit.json
~~~

This uses just a trial point on $x=1$ and a peak count. Try the inverse point on $x=-1$ with `--start -1`. The output contains both members if distinct. The time series is numerical, with equal subdivisions within each flight. The interval proof concerns the exact cycle. The PD code specifies the knot up to ambient isotopy. For an orbit outside the naming budget the diagram is retained.

## Start with integer input only

~~~sh
g++ -std=c++17 -O3 -fPIC -shared ../chua_peak_search/count.cpp -o ../chua_peak_search/count.so
python seeds.py >/tmp/roots.json
python seeds.py --signed 3 1 -1 -1 --half >/tmp/branches.json
python card.py /tmp/branches.json --marked --jobs 3
python seeds.py --lift S08 CRLRRRLRLRLRLR >/tmp/extra.json
python check_addresses.py
~~~

In the signed notation one integer is one outer visit. Its sign specifies the side, its magnitude counts maxima of $|x|$ in that visit. Use `--half` for inversion closure. The grid and Newton search have finite limits. The [short addresses](../../research/chua_layer_atlas/addresses.csv) also use relative switches and ranks of signed entry voltages on the section. Long entries use a recovered short orbit and a critical word. `check_addresses.py` disables the stored chart constants and verifies the short-code comparisons. A first match is a selection convention.

## Reproduce the comparison

~~~sh
python card.py /tmp/roots.json --marked --jobs 4 >/tmp/cards.json
python score.py /tmp/roots.json /tmp/cards.json
python atlas.py forecast /tmp/roots.json --direction 0.006 -0.00035 0.00027 >/tmp/shift.json
python atlas.py check /tmp/roots.json --fields marker --jobs 4 >/tmp/base.json
python atlas.py check /tmp/shift.json --fields fixed marker --jobs 4 >/tmp/checks.json
python atlas.py window /tmp/roots.json --jobs 4 >/tmp/edges.json
python atlas.py window /tmp/roots.json --direction 0.006 -0.00035 0.00027 --jobs 4 >/tmp/ends.json
python check_isotopy.py /tmp/roots.json --normalized --jobs 4 --output /tmp/base-knots.json
python check_isotopy.py /tmp/shift.json --normalized --jobs 4 --output /tmp/shift-knots.json
python voltage_proof.py /tmp/roots.json --marked --names --jobs 4 >/tmp/voltage.jsonl
python report.py /tmp/base.json /tmp/edges.json /tmp/shift.json /tmp/checks.json /tmp/ends.json /tmp/base-knots.json /tmp/shift-knots.json --out /tmp/forecast.csv
python time_box.py 85
python -m unittest -v
~~~

For a specified change in $\beta$, give a fourth increment to `atlas.py forecast` and check using `--fields fixed`. Use `card.py` without `--marked` for the actual printed setting. With three increments the predictor assumes a base marker. The independent solver can certify the marker with `--marked`. The proofs do not establish that the entire intervening path is regular. Only the scorer reads the historical cards. It chooses the displayed member by the signed voltage range before comparing the oriented ambient knot types. All 34 match. The legacy sampling and the true extrema are different measurements.

## Additional tests

~~~sh
python challenge.py seeds --jobs 3 >/tmp/challenge.json
python challenge.py check --input /tmp/challenge.json --jobs 4 >/tmp/stress.json
python peak_event.py /tmp/challenge.json
python split.py /tmp/roots.json
python peak_windows.py ../../results/chua-peak-search/peaks.jsonl --jobs 3 --out /tmp/widths.csv
python links.py --all --output /tmp/links.json
~~~

Details are in [window continuation](../../research/chua_layer_atlas/WINDOWS.md), [voltage ranks](../../research/chua_layer_atlas/VOLTAGE.md), [polygon isotopy](../../research/chua_layer_atlas/ISOTOPY.md) and [coexisting links](../../research/chua_layer_atlas/LINKS.md). Discovery order, last digits and solver budgets can be platform dependent. The extra examples are a stress test chosen from this project, with no claim of random or statistically independent sampling.
