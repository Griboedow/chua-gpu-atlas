# Can both voltage plots come from one Chua circuit model?

A published laboratory figure places a voltage trace beside a phase portrait. The first shows how $U_1$ changes with time. The second plots $U_2$ against $U_1$. **How much vertical space must the second plot occupy, given the first?**

For [Figure 10(b) of Kuznetsov et al. (2023)](https://doi.org/10.1007/s11071-022-08078-y), the answer exceeds **6.30 V** under the calibration and recording assumptions below. The entire vertical axis of the printed portrait runs from −3 to +3. Even allowing for sample timing gives an upper limit of **6.154 V** under the stated extra assumptions. These readings cannot all describe the same ideal receiver.

This is a retrospective test of a published experiment. It does **not** locate the cause of the discrepancy. Relative channel gains, clipping, axis conventions, data processing, different time spans or departures from the ideal circuit could change the comparison. The axis labels alone cannot settle those questions. We have no raw oscilloscope data.

[Replay the test](#reproduction) · [Voltage reconstruction](../../docs/chua-voltage-reconstruction.md) · [Earlier period comparison](../../docs/chua-saddle-period.md) · [Atlas](../../README.md)

## Two checks on the printed data

First, drive the linear part of the circuit with the plotted first voltage. Predict the second voltage without fitting it to the portrait. Test the procedure on the authors’ numerical panel (a) as a control, then on the hardware panel (b).

| Input and clock convention | Predicted vertical span | Full vertical scale | Predictions within 3 pixels of the portrait |
|---|---:|---:|---:|
| Numerical trace, 40 model time units across the frame | 10.51 model units | 12 | 93.0% |
| Hardware, 11.255 ms across the frame | 12.95 V | 6 V | 50.7% |
| Hardware, 218 samples between the two marked early peaks | 14.41 V | 6 V | 44.0% |

These are **numerical diagnostics**. The two time calibrations are deliberately separate. Each uses the printed convention, with no attempt to force them to match. The [code](../../research/chua_lab/receiver.py) takes the median dark row per column, interpolates linearly, starts the receiver at zero and discards 12 model time units. It propagates the linear system with SciPy and measures distance from each predicted point to the nearest dark pixel in the portrait. This one-way distance checks image geometry and cannot establish agreement in time.

Second, an interval calculation dispenses with the guessed initial state, centerline and interpolation. It uses only part of the late trace. **Even changing the initial current or the diode law cannot remove this constraint** while the measured input and the model's linear equations remain fixed.

## Calibration assumptions

1. Read the two lower plots as the same run in volts, with their displayed gains and a common time span. The plotted portrait includes the portion of the trace used in the test. Its vertical range is at most 6 V if the entire continuous trajectory fits in the frame. The sample-only version below allows additional excursions.
2. Use the [publisher's 1,200-pixel image](https://media.springernature.com/lw1200/springer-static/image/art%3A10.1007%2Fs11071-022-08078-y/MediaObjects/11071_2022_8078_Fig10_HTML.png), counting rows and columns from zero. The $U_1$ frame spans 320 rows for 20 V. In each column from 590 through 704 use all near-neutral dark ink in rows 380 through 692. The largest RGB value must be below 190 and the channel spread below 25. Extend the first and last ink rows by four pixels each, equivalent to **0.25 V extra per side**. Assume every continuous input value in that column's half-pixel strips falls in this envelope. This is a measurement assumption about the rendering. The source PNG alone cannot certify it.
3. Assume a constant horizontal scale $d$ between 0.060 and 0.071 dimensionless time units per pixel. The article uses a clock of $788\,\Omega\times311\,\mathrm{nF}=245.068\,\mu\mathrm{s}$. Its numerical conversion and parameter ratios use the 311 nF capacitor as $C_2$, despite the label order in equation (10). The full-frame interpretation gives $d=11255/(679\cdot245.068)\simeq0.06764$. The [marked spacing](../chua-saddle-period/figure10-peaks.csv) gives $d\simeq545/(34.56\cdot245.068)\simeq0.06435$. The chosen interval covers both with room for clock uncertainty.
4. Use $12.1812\le\beta\le12.2790$ and $0.04328\le\gamma\le0.04363$ from the [Table 2 parameter box](../chua-saddle-period/interval.json). Allow both parameters and the clock to vary independently throughout their respective ranges.

The paper uses a common voltage normalization of about 1.16. Dividing **both** channels by the same number rescales both bounds equally. The gains $K_1$ and $K_2$ in its circuit description set the diode characteristic. They do not specify the relative probe gains. The grid scales given for the photographs in Figure 9 apply to those photographs. Here we use only the labels on Figure 10, with the timing uncertainty described above.

## Why the first voltage bounds the second

Use $X=U_1$, $Y=U_2$, $Z=-R I_L$ in volts and time in units of $R C_2$. The last two equations of the paper's system (2) give

$$
\binom{Y}{Z}'=A\binom{Y}{Z}+\binom{X}{0},
\qquad A=\begin{pmatrix}-1&1\\-\beta&-\gamma\end{pmatrix}.
$$

Put $a=(1+\gamma)/2$ and $\omega=\sqrt{\beta+\gamma-a^2}$. The receiver is underdamped. The identity $(A+aI)^2=-\omega^2 I$ makes the state transition a scalar matrix at $T=6\pi/\omega$. Specifically, $e^{AT}=qI$ with $q=e^{-aT}$. After this delay the unknown current drops out of the voltage equation,

$$
Y(t)=qY(t-T)+I(t),\quad
I(t)=\int_0^T e^{-as}\left(\cos(\omega s)+\frac{\gamma-a}{\omega}\sin(\omega s)\right) X(t-s)\,ds.
$$

For two column centers $t_i,t_j$, let $S$ denote the span of $Y$ over a record containing these times and their two delayed times. Subtract the equations and use the same span for both differences. This gives the necessary bound

$$
S\ \ge\ \frac{|I(t_i)-I(t_j)|}{1+q}.
$$

It works for arbitrary forcing, including a nonperiodic transient. Constant offsets cancel. No choice of branch, saddle phase, knot or diode parameters enters the argument.

## Interval calculation

The [archived column limits](columns.csv) give the input enclosure for each time bin. In each clock cell of width 0.0001, integrate the **difference** of the two inputs against the shared kernel. Split each pixel into 24 equal pieces. For a piece starting $u$ pixels behind either center, multiply the interval integrand over that whole piece by its nonnegative overlap length

$$
d\max(0,\min(1/24,T/d-u)).
$$

This handles a final partial pixel for every clock and both receiver parameters. Every piece fits a single input column up to endpoints of measure zero. The calculation uses outward-rounded Arb arithmetic. The columns in the table were selected after inspecting the data. Each pair is a deterministic witness for that entire range of clocks.

| Time per pixel | Column centers | Certified lower bound on $S$ |
|---|---|---:|
| 0.060–0.063 | 690, 704 | > 8.90 V |
| 0.063–0.065 | 689, 703 | > 8.70 V |
| 0.065–0.067 | 688, 702 | > 8.00 V |
| 0.067–0.069 | 687, 701 | > 7.20 V |
| 0.069–0.070 | 687, 701 | > 6.75 V |
| 0.070–0.071 | 686, 701 | > 6.30 V |

The [record](record.json) gives the smallest computed lower endpoint in each group. Repeating with 48 subdivisions and 160-bit arithmetic preserves all six inequalities. The proof concerns the explicit envelopes and scales. A gain change on one voltage channel, for example, changes the question.

## Could the samples miss an excursion?

Suppose the portrait contains every sampled pair, with $|Y|\le3$ V at those samples, $|X|\le10$ V throughout, and consecutive samples no more than $h=0.011$ model units apart. The reported 2.5 µs step corresponds to about 0.01020. Assume the sampled intervals cover all the times used above.

On a single sample interval write $W=\operatorname{osc}Y'$, $E=\operatorname{osc} Z$ and $M=\sup|Y|$. At fraction $s$ through a gap of length $l$, the deviation from linear interpolation is bounded by $ls(1-s)W$, by comparing the average slopes on either side. Hence

$$
M\le3+hW/4,\qquad W\le20+2M+E.
$$

The first equation of the receiver gives $|\overline Z|\le6/l+10+M$ by time averaging. Since $|Z|\le|\overline Z|+E$, integration of the second equation yields

$$
E\le h\beta M+\gamma\{6+h(10+M+E)\}.
$$

Substitution gives $W<28$ over the stated box, so the continuous span is below $2(3+0.011\cdot28/4)=6.154$ V. This still conflicts with the lower bound. If data were decimated before plotting, this particular upper bound may not apply.

## Reproduction

From the repository root, run the certificate without downloading the article.

```sh
python -m pip install python-flint==0.9.0
python research/chua_lab/receiver.py
python research/chua_lab/receiver.py --refine
```

For the independent numerical diagnostics, save the linked PNG as `figure10.png` and run

```sh
python -m pip install numpy scipy Pillow
python research/chua_lab/receiver.py --image figure10.png
```

The program verifies the [original image digest](../chua-saddle-period/figure10-ratios.json) and checks every archived row before computing the diagnostics. No image is redistributed.

**A decisive follow-up** would record the two simultaneous voltage channels with their individual gains, timestamps, probe attenuation and untrimmed range. The same span inequality can test a raw record directly. This comparison checks the model and measurement chain together. It cannot certify or rule out a hidden attractor on the device.
