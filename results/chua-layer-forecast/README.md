# Chua’s circuit · Reproduce a periodic orbit forecast

Run a prediction from an initial crossing or from a discrete itinerary. Compare the predicted β with an independent interval enclosure and check whether the orbit attracts at the printed setting.

[Rule, proof and limits](../../docs/chua-layer-forecast.md) · [Code](../../research/chua_layer_atlas/) · [Original cards](../chua-layer-cards/cards.json)

The starting slice is $(\alpha,m_0,m_1)=(9,-8/7,-5/7)$ with $\gamma=0$. All offsets are added to these rational values. The test displacement is $(0.006,-0.00035,0.00027)$. For example, P85 moves to a predicted $\beta=14.324583158582378$. The exact normalized value starts with 14.32458315858230097. Both settings support a verified attracting orbit. Keep decimal strings when working with narrow windows.

| File | Meaning |
|---|---|
| [accuracy.json](accuracy.json) · [error plot](errors.svg) | 38 forecasts at order 18, polynomial coefficients, interval enclosures, error bounds and two independent checks. |
| [challenge-accuracy.json](challenge-accuracy.json) | Higher-precision rerun of the 48 successful stress tests. |
| [branch-path.json](branch-path.json) · [continuation.json](continuation.json) · [figure](branch.svg) | Two [calculations of the continuous branch](../../research/chua_layer_atlas/BRANCH.md) from the starting marker through all four intermediate markers to its turn. |
| [approach.json](approach.json) · [fold-inverse.json](fold-inverse.json) | Four partial displacements for word14_23 and an explicit local inverse estimate at the fold. |
| [cards.json](cards.json) | 34 reconstructed and four additional normalized cards, both partners where distinct. The period, full transverse spectrum, mean and continuous voltage range are interval outputs. |
| [orbits.json](orbits.json) | Numerical samples for the [interactive figures](https://griboedow.github.io/research/chua-gpu-atlas/#explore). For each card divide the three integers by `scale` to obtain $(x,y,z)$. Sample $j$ of $N$ is at $jT/N$ from an upward zero crossing of $x$. The closing point is omitted. Use the separate diagram certificates to check topology. |
| [forecast.csv](forecast.csv) | Predictions, error bounds and events. The base and shifted marker boxes have circuit radius $10^{-64}$ in three coordinates, shooting radius $10^{-42}$. Fixed-forecast checks use $10^{-50}$ in all four parameters and $10^{-36}$ in section coordinates. These are local proof boxes, not window widths. Gradients are numerical. |
| [voltage_marked.jsonl](voltage_marked.jsonl) | Discrete voltage ranks, counts of strip tests and predicted knot names. |
| [isotopy_normalized.json](isotopy_normalized.json), [shift-knots.json](shift-knots.json) | Independent polygon certificates at the two normalized settings. The hash identifies the integer vertices. Recompute the tests to verify the bounds. |
| [ambiguity.json](ambiguity.json), [split.json](split.json) | Two solutions with one extended address at a fixed multiplier, then two at one identical circuit setting. The split path and additional event locations are numerical. |
| [peak_windows.csv](peak_windows.csv) | Numerical continuation of the 115 separate peak-search examples. Decimal output precision does not establish accuracy. |
| [challenge.json](challenge.json), [peak-event.json](peak-event.json) | Five additional signed words, all 49 base results, the original search failure and a validated disappearance of a maximum. |

For inverse questions, [choose settings by constraints](../chua-design/README.md) or [predict and verify a window width](../chua-width/README.md). The numerical tables below retain their original status. The new proofs start from the interior orbits.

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

## High-precision forecasts

After generating `/tmp/roots.json` above, run

~~~sh
python accuracy.py /tmp/roots.json --id P85 --direction 0.006 -0.00035 0.00027
python accuracy.py /tmp/roots.json --direction 0.006 -0.00035 0.00027 --jobs 4 >/tmp/accuracy.json
python plot_errors.py --accuracy /tmp/accuracy.json --out /tmp/errors.svg
~~~

The [predictor](../../research/chua_layer_atlas/precise.py) accepts a base orbit and the three increments. It uses order 18, 110 working digits and 44 Cauchy nodes per circle by default in [accuracy.py](../../research/chua_layer_atlas/accuracy.py). It refines the starting point of each segment. It never uses a correction at the final target before recording its prediction. The default `--tolerance 1e-32` controls step selection and is checked against the final interval bound. Failure to reach that tolerance stops the run.

To check a row yourself, read `predicted_beta` as a decimal string. If `marker_beta` is printed as $[c\pm r]$, verify that $|c-\text{predicted beta}|+r$ lies below `beta_error_upper`. The two contraction ratios `marker_ratio_upper` and `fixed_ratio_upper` must both be less than one. The first is for the multiplier target. The second checks the attracting cycle at the printed forecast itself. The period at a nearby exact marker can differ from the period at the printed setting. Repeating the interval tests also verifies the flights and event counts.

The period forecast sums the predicted flight times, doubling the sum for half-period closure. Compare `predicted_period` with `marker_period` in the same way. All bounds below use the full saved decimal strings.

| Test set | Cases verified at full displacement | Maximum absolute error in $\beta$ | Maximum absolute error in period at the marker |
|---|---:|---:|---:|
| Original cards and four extra examples | 38 of 38 | $<8.15\times10^{-38}$ | $<2.41\times10^{-37}$ |
| Additional signed itineraries | 48 of 49 | $<1.79\times10^{-34}$ | $<5.05\times10^{-34}$ |

These maxima cover the verified full displacements. In the 49th case, word14_23, the [continuous path check](../../research/chua_layer_atlas/BRANCH.md) proves that the selected multiplier marker cannot reach the requested displacement with the path fraction increasing. The original status in `challenge.json` records the earlier search outcome.

For a fraction $a\in[0,1]$ of the displacement and $n$ equal steps, use segment $i=\min(\lfloor na\rfloor,n-1)$, indexed from zero. Evaluate `beta_coefficients[i]` in ascending powers of $na-i$. The [interactive explorer](https://griboedow.github.io/research/chua-gpu-atlas/#explore) uses this rule. The stored error bound applies only to the full `predicted_beta` at $a=1$. The intermediate curve and numerical samples are for exploration.

## Reproduce the comparison

~~~sh
python card.py /tmp/roots.json --marked --jobs 4 >/tmp/cards.json
python score.py /tmp/roots.json /tmp/cards.json
python export_orbits.py /tmp/roots.json --cards /tmp/cards.json --out /tmp/orbits.json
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

For a specified change in $\beta$, give a fourth increment to `atlas.py forecast` and check using `--fields fixed`. Use `card.py` without `--marked` for the actual printed setting. With three increments the predictor assumes a base marker. The independent solver can certify the marker with `--marked`. The proofs do not establish that the entire intervening path is regular.

The scorer and the figure exporter use the historical cards to select the displayed member by its signed voltage range. The predictor uses no such data. All 34 knot types match after choosing the corresponding member. For A02, A04, E02 and E06 the gallery shows the inverse of the solver’s representative. For example, A04 appears as $T(2,5)$ in the gallery and $T(2,-5)$ in the CSV. The legacy sampled range and the true extrema are different measurements.

## Additional tests

~~~sh
python challenge.py seeds --jobs 3 >/tmp/challenge.json
python challenge.py check --input /tmp/challenge.json --jobs 4 >/tmp/stress.json
python peak_event.py /tmp/challenge.json
python split.py /tmp/roots.json
python peak_windows.py ../../results/chua-peak-search/peaks.jsonl --jobs 3 --out /tmp/widths.csv
python links.py --all --output /tmp/links.json
~~~

To repeat the higher-precision stress test, keep the 48 cases for which the full displacement succeeded in the original experiment. Run the separate [fold calculation](../../research/chua_layer_atlas/APPROACH.md) on the unfiltered data. The last two calculations check the continuous connection of the four intermediate markers to the starting orbit and the fold.

~~~sh
python -c 'import json,sys; json.dump([r for r in json.load(sys.stdin) if r["id"]!="word14_23"],sys.stdout)' </tmp/challenge.json >/tmp/stress-filtered.json
python accuracy.py /tmp/stress-filtered.json --direction 0.006 -0.00035 0.00027 --jobs 3 >/tmp/challenge-accuracy.json
python approach.py /tmp/challenge.json >/tmp/approach.json
python fold_inverse.py /tmp/challenge.json >/tmp/fold-inverse.json
python branch_path.py /tmp/challenge.json --jobs 4 >/tmp/branch-path.json
python continuation.py /tmp/challenge.json --jobs 4 >/tmp/continuation.json
~~~

Details are in [window continuation](../../research/chua_layer_atlas/WINDOWS.md), [voltage ranks](../../research/chua_layer_atlas/VOLTAGE.md), [polygon isotopy](../../research/chua_layer_atlas/ISOTOPY.md) and [coexisting links](../../research/chua_layer_atlas/LINKS.md). Discovery order, last digits and solver budgets can be platform dependent. The extra examples are a stress test chosen from this project, with no claim of random or statistically independent sampling.
