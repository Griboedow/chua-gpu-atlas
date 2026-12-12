# GPU surveys of Chua’s circuit

[Atlas](../README.md) · [Methods](../docs/methods.md) · [Survey data](../results/README.md#gpu-surveys-and-scaling) · [Research programs](../research/README.md)

The surveys sample circuit settings and initial states for a finite time. A positive Lyapunov exponent over that time flags a candidate for further study. To select a periodic orbit and check its stability, use the [CPU solver](../research/chua_layer_atlas/README.md).

Run the commands below from the repository root.

## Render the saved data

Try a rotating view of the classic double scroll. This example uses the [recorded trajectory](../data/illustrations/README.md) and runs on a CPU.

```sh
python -m pip install -r survey/requirements-render.txt
python -m survey.render_animations --kind trajectory --frames 12 --fps 4 --output outputs/preview
```

Open `outputs/preview/trajectory-rotation.gif`. The camera moves around one fixed curve. For the other views, replace `trajectory` with `window`, `extent` or `expanded`.

## Repeat a survey

The [installation guide](../docs/methods.md#installation) covers the OpenCL driver and [Python dependencies](requirements.txt). The [pinned packages](requirements-lock.txt) record a specific survey environment. Select a study below for its command sequence and numerical settings.

| Study | Question | Output directory |
|---|---|---|
| [Original grids](../docs/methods.md#run) | Which points near the two reference circuits show a positive exponent for one or more starts? | `outputs/` |
| [Finer grids and a local zoom](../docs/methods.md#refined-atlas-and-interpretation) | What happens near the repeating five-peak motion at β = 14.32? | `outputs/detailed/` |
| [Wide survey](../docs/methods.md#wide-exploration-of-the-outer-extent) | Which candidates survive a smaller step and a longer observation up to α = 256? | `outputs/extent/` |
| [Adaptive survey](../docs/methods.md#fourfold-expansion-with-adaptive-gpu-integration) | Where do candidates occur when the search reaches α = 1024? | `outputs/expanded/` |

The [scanner](run.py) reads the [two reference circuits](centers.json) by default. To use the [zoom configuration](window_zoom.json), pass `--config survey/window_zoom.json`. Run the [validation](validate.py) after scanning to include its results in the report.

```sh
python -m survey.run devices
python -m survey.run all --grid 51
python -m survey.validate
python -m survey.run report
```

The report command rebuilds plots and HTML from saved arrays. It requires no OpenCL device. The [GPU integrator](chua_gpu.py) and [event detector](detail_analysis.py) share the same [OpenCL kernel source](kernels.cl). The [CPU reference](independent_reference.py) uses SciPy DOP853.

Each report uses the Plotly bundle in `outputs/`. The adaptive study also reads `outputs/extent/verified.npz` from the wide survey. You can obtain these files from [the results archive](https://github.com/Griboedow/chua-gpu-atlas/releases/tag/v1.1.0) or run the earlier stages.

## Check the offline reports

Each output directory contains an `index.html` after report generation. Optional browser checks use Node.js, Playwright and Microsoft Edge. They write screenshots and a `browser-check.json` alongside each report.

```sh
node survey/check_report.cjs
node survey/check_details.cjs
node survey/check_extent.cjs
node survey/check_expanded.cjs
```

The [packaging script](package_results.py) collects the reports, arrays and notices into a ZIP with file checksums. Run `python -m survey.package_results --help` for the version and destination options.
