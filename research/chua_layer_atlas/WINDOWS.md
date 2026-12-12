# Which stability interval contains the chosen Chua cycle?

Fix a cycle on the base slice, specified by its switching itinerary, a shooting
seed and one signed multiplier $-s/2$. Here $s=+1$ for direct closure and
$s=-1$ for a half period followed by inversion. Choose a straight path in
$(\alpha,m_0,m_1)$ from the base slice. Follow the marked solution along this
path, then follow that orbit in both directions in $\beta$. Stop at the first
observed loss of strict stability on each side.

This gives a numerical answer for a **specified branch**. An itinerary alone
can describe multiple attractors even when all entry ranks and the circuit
parameters are fixed. The example below certifies this ambiguity.

## Reproduce

Run from this directory after installing the dependencies and generating the
base markers with `seeds.py`. Keep Python assertions enabled for interval checks.

```sh
export OPENBLAS_NUM_THREADS=1
python seeds.py > /tmp/roots.json
python atlas.py window /tmp/roots.json --fields window edges --direction 0.015 0.0015 0 > /tmp/windows-A.json
python split.py /tmp/roots.json > /tmp/split.json
python split.py /tmp/roots.json --mesh 2 > /tmp/split-fine.json
python peak_windows.py ../../results/chua-peak-search/peaks.jsonl --jobs 3 --out /tmp/peak_windows.csv
python peak_windows.py ../../results/chua-peak-search/peaks.jsonl 7 10 19 35 97 108 201 --mesh 2 --out /tmp/subset.csv
python test_windows.py
```

## A counterexample to uniqueness

Take the E09 seed and the path $p(u)=(9,-8/7,-5/7)+u(0.015,0.0015,0)$.
At $u=0.724$ and **the same** $\beta=14.4425596$, `split.py` encloses
two attracting cycles with the following common data.

| Quantity | Both cycles |
|---|---|
| Closure | Half period followed by inversion |
| Signed outer word | $(1,-1,-1,-1,-1)$ |
| Ranks of the five signed entry values of $y$ | $(5,4,2,3,1)$ |
| Voltage maxima per period | 11 |
| Upward returns | 3 |

The full periods start at approximately 28.31877031588 and 28.33158771682.
The interval checks in `validate.patch` apply on the same four-dimensional
parameter box of radius $10^{-50}$ per coordinate. Each orbit has five
outward hits before inversion. Multiplying $y$ at each hit by its side
identifies a hit with its inverse. Each of the 25 cross-orbit absolute
differences exceeds $3.32\times10^{-5}$. Hence no time shift, with or
without inversion, identifies the two cycles. Strict comparisons within
each orbit verify the ranks. The ranks refer to this slice. E09 at the
base slice has ranks $(5,3,2,4,1)$.

The rest of the split calculation is numerical. Write $T$ for the signed
transverse trace and $D$ for the signed determinant. For a solution curve
at a fixed $u$, a pair of boundary points can appear where a Schur margin
$g=1\mp T+D$ has a zero local minimum. The script solves the flight
equations together with $g=0$ and $\partial_\ell g=0$, using projection
onto a local chord as the coordinate $\ell$. It checks the signs
$\partial_\ell^2g>0$ and $\partial_u g<0$ by finite differences.

| Signed multiplier | $u$ | $\beta$ |
|---|---:|---:|
| $+1$ | 0.721360513 | 14.442539515 |
| $-1$ | 0.726774094 | 14.443281940 |

At $u=1$ the scan finds at least three stable pieces. The originally chosen
marker at $\beta\approx14.447380315$ belongs to the last row.

| Lower $\beta$ | Upper $\beta$ |
|---:|---:|
| 14.44237765334 | 14.44252628159 |
| 14.44514996777 | 14.44521775381 |
| 14.44727961395 | 14.44738637962 |

Independently transporting the two original boundary roots would pair
14.44514996777 with 14.44738637962. Subtracting these numbers overestimates
the width containing the marker by a factor of about 21.

## General algorithm and local geometry

For the flight equations $F(z,p)=0$, $z$ collects all entry $(y_i,z_i)$,
flight times $t_i$ and $\beta$. With $E_i=\exp(A_i t_i)$ and terminal
velocity $f_i$, the transverse derivative at the next hit is

$$
P_i=(E_i)_{yz,yz}-\frac{(f_i)_{yz}}{(f_i)_x}(E_i)_{x,yz}.
$$

Thus $T=\operatorname{tr}(sP_{n-1}\cdots P_0)$ and
$D=s\exp(\sum_i t_i\operatorname{tr} A_i)$ on a closed solution.
The normal velocity factors in the determinant telescope, leaving the
orientation sign. The strict Schur conditions are exactly
$1-T+D>0$, $1+T+D>0$, $1-D>0$. For a reflected half period the full
multipliers are squares of the signed ones.

`window(row, params=(9,-8/7,-5/7), mesh=1, gradient=True, roots=False)`
uses a tangent predictor and an orthogonal Newton correction. The parameter
argument gives absolute values. A pseudo-arclength step can cross a fold
even when $\beta$ ceases to be a good coordinate. Large corrections, changes
in margin derivatives and near-zero local minima trigger subdivision.
Flight checks reject incorrect directions, grazing, early hits and
possible repetitions. A failed continuation is unresolved.

| Event | Equation | Interpretation to investigate |
|---|---|---|
| `unit` | $1-T+D=0$ | Fold for a simple turning point |
| `minus_unit` | $1+T+D=0$ | Period doubling of the direct return |
| `half_minus_unit` | $1+T+D=0$ | Symmetry breaking of the full cycle |
| `complex_pair` | $D=1$, $-2<T<2$ | Complex multipliers on the unit circle |

The event names are spectral tests. Proving a specific bifurcation can
require further nondegeneracy and normal form calculations.

The result includes the marker, `lower`, `upper`, `width` and their local
derivatives in the order $(\alpha,m_0,m_1)$. For any regular augmented
system $H=0$, solve $H_z z_p=-H_p$ with Fréchet derivatives of the matrix
exponentials. Subtract the endpoint derivatives to get `width_gradient`.
The derivative is local to the selected endpoints and can fail when the
first event changes. Each edge reports `abs_margin_rate`, the absolute
derivative along unit Euclidean arclength in the shooting variables.
At a simple fold, `fold_curvature` estimates $\beta''$ by differentiating
$F=0$ twice with $\beta'=0$. Setting `roots=True` retains the full
endpoint seeds for independent interval checks.

On all 38 generated markers at the base slice and at shifts
$(0.015,0.0015,0)$ and $(0.011,-0.0007,0.0004)$, repeating with
`mesh=2` changed endpoint estimates by under $2\times10^{-12}$ and
widths by under $6\times10^{-4}$ in relative terms in this run.
These are empirical comparisons. They cannot exclude an unsampled event.

## Narrow windows

At the base parameters, `narrow.narrow_window(row, mesh=1, digits=170)`
uses high precision and the regular coordinate $q=T/(1+D)$. For
$|D|<1$, strict stability is equivalent to $-1<q<1$. Continue the augmented
equation $T-q(1+D)=0$ from the marker to both endpoints. The block solver
eliminates flight time variations and reduces each Newton correction to a
three-variable linear solve. Geometry checks still use floating-point
flight tests. Decimal strings preserve sub-ULP separations. Parameter
gradients are unavailable in this mode. If the normalized trace turns,
this parametrization can fail.

A repeated itinerary may lose primitivity at $q=1$. The solver tests for
a parent by successively halving $1-q$, checking square-root decay of the
difference between the two half trajectories, and solving the shorter
$-1$ equation. The limit can have half the period or restored symmetry.
For K10 the upper endpoint near 14.35234042771 is a period-halving
candidate with a five-peak parent. With `roots=True`, this edge supplies
`parent` in place of a singular repeated `root`.

All 115 compact peak-search inputs gave numerical widths in the reference
run. The smallest estimate was $1.391300296\times10^{-99}$ for K137.
For 95 inputs the width is below one binary64 spacing at the marker,
and in 94 cases rounding each endpoint to binary64 yields identical
numbers. Use the decimal `width` column directly.

A validated marker, two validated spectral events, or agreement of two
meshes each leaves open whether every intervening point lies on one
transverse, attracting continuation. The procedure does not enumerate
all windows for an itinerary or prove existence for arbitrary input.
