# Can one voltage trace identify Chua’s circuit?

**Yes, exactly when the trace crosses a diode breakpoint**, for an ideal continuous record in the model below with calibrated voltage. A single genuine crossing gives all five parameters, the two unmeasured state variables and even an unknown constant time scale. There is no periodicity assumption. A touch followed by a return to the same region does not count.

This is an identifiability result for exact functions. In sampled data, the same inverse problem can be very poorly conditioned. The [numerical estimator](../../research/chua_signal/identify.py) uses integrals and assumes calibrated time as well as voltage. It accepts a single channel without a catalogue, period, itinerary or initial state.

[Try the simulator](../../docs/chua-simulator.md) · [Proof](#why-one-crossing-suffices) · [Benchmark](#what-can-be-recovered-from-samples) · [Atlas overview](../../README.md)

## Try a voltage trace

Download a CSV from the [simulator](https://griboedow.github.io/research/chua-gpu-atlas/docs/chua-simulator.html?preset=four#simulate). Keep the `t,x` columns in dimensionless units. The program ignores any other columns. Use evenly spaced samples with the breakpoints at $x=\pm1$. A longer record with several resolved crossings is preferable.

The [browser calculator](https://griboedow.github.io/research/chua-gpu-atlas/results/chua-signal/README.html#signal) fits five parameters to weak equations locally. Its sensitivity diagnostic uses the Frobenius condition number of the column-normalized matrix. It accepts 80 to 50,000 samples in a simple numeric CSV up to 5 MB. The Python program adds time-domain refinement and recovers the other state variables. The benchmark below tests the Python program.

Run from the repository root with Python 3.12. Choose an unused path for the output.

~~~sh
python -m pip install numpy scipy
export OPENBLAS_NUM_THREADS=1
python research/chua_signal/identify.py chua-trajectory.csv --states /tmp/recovered.csv
~~~

For a self-contained example, generate a clean voltage trace from the archived E06 orbit and recover its parameters.

~~~sh
python research/chua_signal/benchmark.py --example E06 >/tmp/voltage.csv
python research/chua_signal/identify.py /tmp/voltage.csv
~~~

Expect $\alpha\approx9$, $\beta\approx14.227788$, $\gamma$ near zero and slopes close to $-8/7,-5/7$. The [reference value](../chua-knot-atlas/E06-d70-n192.json) of $\beta$ begins with 14.22778519454. The difference matters if you are trying to locate an extremely narrow window.

The output includes the estimated parameters, initial $(y,z)$, two relative residuals and a condition number. The optional CSV supplies `t,x,y,z` with the original voltage samples and estimated $y,z$. Use [orbit verification](../../docs/chua-simulator.md#check-a-candidate-orbit) for a separate check of a periodic candidate. A parameter estimate alone cannot establish its period, stability or knot.

## Model and statement

Use the continuous three-segment equations, with $u=\operatorname{clip}(x,-1,1)$,

$$
\dot x=\alpha y-a x-bu,\qquad
\dot y=x-y+z,\qquad \dot z=-\beta y-\gamma z,
$$

$$
a=\alpha(1+m_1),\qquad b=\alpha(m_0-m_1).
$$

Assume $\alpha,\beta>0$, $\gamma\ge0$, $m_0\ne m_1$ and unrestricted initial state. The record is $x(t_0+\kappa\tau)$ on an interval of observation time $\tau$, with $\kappa>0$. The starting time $t_0$ just chooses the origin. A crossing occurs in the interior of the record and changes the affine region.

**Theorem.** Within this model the full parameter vector is uniquely determined by the record if and only if a crossing occurs. In that case the clock rate $\kappa$ and the state throughout the record are also unique. The statement holds with a known or unknown clock rate. At a transverse switch one-sided derivatives through order seven suffice. At a switch of order three, order nine suffices.

## Why one crossing suffices

At a threshold $x=\pm1$, a nonzero first derivative gives a transverse switch. If $\dot x=0$, the second derivative is $\alpha\dot y$ on both sides. A nonzero value here gives a touch. If both vanish, the third derivative is $\alpha\dot z$ on both sides. It must be nonzero at a crossing, since otherwise the state would be an equilibrium and uniqueness would force a constant trajectory. These conclusions also follow by taking the first nonzero Taylor term in each adjacent affine flow. Each candidate flow has the same such term through order three, so the sign selects a valid region on each side.

Write $m=1$ or $3$ for the crossing order. Let $[f^{(j)}]$ denote right minus left derivatives in $\tau$ and form the formal series

$$
J_f(s)=\sum_{j\ge0}[f^{(j)}]s^{-j-1}.
$$

All four signals $x,y,z,u$ are continuous. Therefore $J_{df/d\tau}=sJ_f$. On one side $u=x$, on the other $u$ is constant, so $J_u$ starts with a nonzero term of order $s^{-m-1}$.

Use the scaled coefficients

$$
a_*=\kappa a,\quad b_*=\kappa b,\quad
c_*=\kappa(1+\gamma),\quad d_*=\kappa^2(\beta+\gamma),
\quad Q(s)=s^2+c_*s+d_*.
$$

Eliminating $J_y,J_z$ from the three equations gives

$$
P(s)J_x+b_*Q(s)J_u=0,\qquad
P(s)=(s+a_*)Q(s)-\kappa^2\alpha(s+\kappa\gamma).
$$

The rational function $J_x/J_u=-b_*Q/P$ has no cancellations since $Q(-\kappa\gamma)=\kappa^2\beta>0$. Its first six coefficients, from $s^{-1}$ through $s^{-6}$, determine it uniquely. Indeed the difference of two possible fractions has denominator of degree six and would be $O(s^{-7})$ at infinity. Its polynomial numerator must vanish. With monic $Q,P$ and $b_*\ne0$, all their coefficients are fixed.

Series division needs derivatives of $x$ only through $m+6$, and of $u$ through $m+5$. [The rational calculation](../../research/chua_signal/crossing.py) solves six linear equations for the three lower coefficients of $P$ and all three coefficients of $b_*Q$. In particular, if $P=s^3+As^2+Bs+C$, then

$$
a_*=A-c_*,\quad G=d_*+a_*c_*-B=\kappa^2\alpha,\quad
\kappa=c_*-\frac{a_*d_*-C}{G}.
$$

The last equality uses $a_*d_*-C=G\kappa\gamma$. Recover the original parameters by

$$
\alpha=G/\kappa^2,\quad \gamma=c_*/\kappa-1,\quad
\beta=d_*/\kappa^2-\gamma,\quad
m_1=\frac{a_*}{\kappa\alpha}-1,\quad m_0=m_1+\frac{b_*}{\kappa\alpha}.
$$

In model time, $y=(\dot x+a x+bu)/\alpha$ and $z=\dot y-x+y$. Both extend continuously through the event. The state there determines the whole trajectory.

## Why a switch is necessary

Without a crossing the trajectory stays in one closed affine region. In the middle, changing $m_1$ leaves the motion unchanged. For an outer region, fix $\kappa=1$ by using model time and let $u=\sigma$ be its constant sign. With $c=1+\gamma$, $d=\beta+\gamma$ and $D=d/dt$, the scalar equation is

$$
(D^3+AD^2+BD+C)x+e\sigma=0,
\quad A=a+c,\quad B=d+ac-\alpha,\quad C=ad-\alpha\gamma,\quad e=bd.
$$

A continuum of admissible settings gives this same equation. Vary $\gamma$ slightly within its allowed range and set

$$
a=A-1-\gamma,\quad d=\frac{C+\gamma(a(1+\gamma)-B)}{a-\gamma},
\quad \alpha=d+a(1+\gamma)-B,\quad \beta=d-\gamma,\quad b=e/d.
$$

If the original $a=\gamma$, hold $\gamma$ fixed and vary $d$ instead. Then $C$ is independent of $d$. In either case all strict inequalities persist for sufficiently small changes. Reconstruct $y,z$ as above for each choice. The scalar equation guarantees the third state equation, and the unchanged $x$ stays in the same region. This proves nonuniqueness even with a known clock.

## What if the instrument gain and offset are unknown?

Suppose the exact record is $V=V_0+Lx$ with unknown $L>0$. The sampled-data programs still require calibrated inputs. This extension uses one-sided derivatives and an ideal affine instrument.

Every crossing causes a nonzero jump in derivative $m+1$, since $J_x/J_u$ starts with $-b_*/s$. Away from crossings, even at a touch, the signal is analytic. **Two distinct crossing levels** therefore give $V_0-L$ and $V_0+L$ directly.

For **one distinct crossing level** $V_*$, try each possible label $x=\sigma$ with $\sigma=\pm1$. The sign of $\sigma(V-V_*)$ chooses the outer side when positive. For this assignment the jumps of $V$ and of its clipping to the middle region are both multiplied by $L$ compared with the model signals. In the jump ratio the gain cancels. [The exact inversion](../../research/chua_signal/crossing.py) thus recovers the clock and a candidate parameter vector before solving for the instrument calibration.

Here is a full test of the two assignments. Use model time and define

$$
W=V-V_*,\qquad h_j=\alpha(1+m_j),\qquad
F_j(s)=(s+h_j)(s^2+cs+d)-\alpha(s+\gamma),\qquad
C_j=h_jd-\alpha\gamma,
$$

where $c=1+\gamma$ and $d=\beta+\gamma$. In the middle ($j=0$) and outer ($j=1$) regions, respectively, the regular equations are

$$
F_j(D)W + C_0 \sigma L=0.
$$

Indeed $x=\sigma+W/L$ and the constant term on the outer side contains $C_1+bd=C_0$.

- If $C_0\ne0$, one side supplies $L=-F_j(D)W/(C_0\sigma)$, then $V_0=V_*-\sigma L$. Require $L>0$ and $\sigma W\ge-2L$ over the whole record, since crossing the opposite threshold would produce a second level.
- If $C_0=0$, require $F_j(D)W=0$. For a compatible labeling the gain is then free subject to these inequalities. This occurs exactly when $(1+m_0)(\beta+\gamma)=\gamma$. Larger gains can always be used. The circuit parameters remain fixed.
- Reversing the assignment replaces $J_u$ by $J_x-J_u$ in the jump calculation, up to a common rescaling of both signals. It preserves $\alpha,\beta,\gamma,\kappa$ and exchanges $m_0,m_1$. Thus a known slope order, such as $m_0<m_1$, fixes the assignment. Otherwise the swapped gain must satisfy $C_1L'=-C_0L$. Since $C_1\ne C_0$, it is possible only when $C_0C_1<0$. In that case $L'=-C_0L/C_1$ works exactly when $-\sigma W\ge-2L'$ throughout the record.

These tests suffice for a record generated by the model. The scalar equations above are preserved on every visited side, and swapping the slopes and the sides together preserves the derivative jump relation. In particular $[\ddot x]=-b[\dot u]$ makes the reconstructed $z$ continuous, while $x,\dot x,u$ give continuous $y$. This constructs the alternative state. For the atlas slopes $-8/7,-5/7$ and zero loss, $L'=L/2$. A sufficiently short record around a single crossing admits both descriptions if the slope order is unknown.

An unknown instrument polarity also allows the central symmetry $(x,y,z)\mapsto(-x,-y,-z)$. The theorem excludes $\alpha=0$, a flat instrument and equal slopes, where voltage may carry no information about switching. For $\beta=0$, $P$ and $Q$ have a common factor and the coprimality argument fails.

## What can be recovered from samples?

The [benchmark](benchmark.csv) contains **114 numerical fits**. It uses one cycle each of the 34 archived [orbit reconstructions](../chua-knot-atlas/README.md) and four additional trajectories integrated with DOP853. The latter include the double scroll, two [positive-loss starts](../../docs/chua-explicit-hidden.md) and a different circuit with $\alpha=10.25,\ \beta=15.9,\ \gamma=0.05,\ m_0=-1.12,\ m_1=-0.68$. The fitter receives only time and voltage. The other coordinates and actual parameters are used for scoring.

Each trace is sampled at about 120 points per unit time. We test clean samples and one independent Gaussian noise realization at each of two standard deviations in the units of $x$. These are synthetic data. Reported maxima summarize this finite experiment.

| Voltage noise SD | Largest absolute error in β, 34 orbits | Largest absolute error in β, all 38 | Largest relative RMS error in either hidden coordinate, all 38 |
|---:|---:|---:|---:|
| 0 | 0.0000045 | 0.000021 | 0.0022% |
| 0.001 | 0.0048 | 0.0048 | 0.17% |
| 0.01 | 0.048 | 0.075 | 4.8% |

Values are rounded up. Coordinate errors are divided by the standard deviation of that reference coordinate. In the noisy outer cycle at SD 0.01 the fitted $\gamma$ is about 0.0018 instead of 0.0435 despite a relative integral residual below 0.001. The signal poorly constrains this parameter. Even the clean P85 estimate misses the reference $\beta$ by about $3.5\times10^{-7}$, much larger than the [estimated window width](../chua-layer-forecast/forecast.csv) near $6\times10^{-10}$. A good waveform fit need not reproduce the same motion after a restart.

## How the numerical estimator works

The code avoids differentiating measurements. Use $\kappa=1$ and write $P(D)x+bQ(D)u=0$ in the distributional sense, which retains the terms at diode switches. For a compactly supported test function $\phi$, each derivative of order $j$ is moved to $(-1)^j\phi^{(j)}$. We fit the six coefficients using translated, rescaled copies of $(1-r^2)^6$ on $|r|\le1$ and zero outside.

An exact trace with a switch admits six independent such moment equations if arbitrary smooth test functions are allowed. Otherwise some polynomials $L,M$ of degree at most two, not both zero, satisfy $L(D)x+M(D)u=0$. The regular part on each side gives $LJ_x+MJ_u$ a polynomial of nonnegative powers only. The coefficients of those powers are exactly the point-mass terms and their derivatives, which must also vanish. Thus $MP=bLQ$, impossible by coprimality and the degree of $P$. The numerical choice of a finite test set still requires a rank check.

The fitted coefficients supply a starting estimate of $\beta,\gamma$. For each trial pair the program integrates the driven linear subsystem for $(y,z)$ with spline input $x$. It solves for $\alpha,\alpha y(0),\alpha z(0),a,b$ by linear least squares on averaged increments of the first equation. The remaining nonlinear search has just two variables. The code tries a spectral starting point when the linear inversion fails or has condition number above 1,000.

`weak_condition` measures the condition of the column-normalized moment matrix. `weak_relative_residual` and `integral_relative_residual` divide the two residual norms by their respective right-hand-side norms. Large condition numbers, few switches or inconsistent residuals warrant further measurements. The fit is local, with no global optimality or finite-noise guarantee. No uncertainty in the diode law, nonlinear scope response or extra breakpoints is modeled.

## Reproduce the checks

~~~sh
cd research/chua_signal
export OPENBLAS_NUM_THREADS=1
python -m unittest -v
python benchmark.py >/tmp/benchmark.csv
~~~

[Tests](../../research/chua_signal/test_signal.py) check rational reconstruction at both breakpoints, in both crossing orders, with zero and positive loss and two clock rates. They also check gain and offset recovery, the exchanged slopes and free-gain cases, incompatible derivative data, ambiguity without switching, invalid input and two numerical fits. [Benchmark code](../../research/chua_signal/benchmark.py) specifies the starts, sampling convention and seed.

Earlier studies include [Dedieu and Ogorzałek (1997), section D](https://people.eecs.berkeley.edu/~chua/papers/Dedieu97.pdf) on structural identifiability and [Suarez-Castañón et al. (2003)](https://doi.org/10.1016/j.physleta.2003.08.039) on recovering states and parameters from an output by integration. This note gives a direct criterion and inversion in the atlas conventions. We make no priority claim. For known parameters and a periodic input, see the [one-voltage Fourier reconstruction](../../docs/chua-voltage-reconstruction.md).

[Back to the simulator](../../docs/chua-simulator.md) · [Questions and answers](../../docs/chua-faq.md) · [Predict a periodic orbit](../../docs/chua-layer-forecast.md)
