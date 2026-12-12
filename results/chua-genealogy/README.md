# Chua circuit families from one voltage trace

**Two comparisons per turning point distinguish all 34 marked cycles up to central inversion.** They also identify all 34 corresponding markers after a simultaneous change of three circuit parameters. Each family has its own marked value of $\beta$. The same procedure applies to new orbits, where a match against this finite list can only suggest a candidate.

Try E02 and E07. Both have six voltage peaks, the same knot, the same outer visits and even the same [signed voltage word](../../research/chua_layer_atlas/VOLTAGE.md). Their absolute amplitudes separate them. For the numerical relationships below, SB means symmetry breaking and PD means period doubling.

## How to recognize a marker

Record all successive **signed** minima and maxima $x_i$ of the first voltage during one primitive period. Wrap indices around the end of the record. A period with $p$ maxima has $N=2p$ entries.

1. For each $i$, record a bit $b_d(i)=1$ if $|x_i|>|x_{i+d}|$, and zero if smaller.
2. Write $2b_2(i)+b_5(i)$ as a digit. For $N=10$ use only $b_2(i)$ because the two five-peak markers have equal absolute values half a period apart. Reject ties in any comparison used.
3. Rotate the string to its lexicographically smallest rotation, retaining leading zeros. Compare strings of the same length.

| Family | Peaks | Cyclic code |
| --- | ---: | --- |
| E02 | 6 | `012121031203` |
| E07 | 6 | `021210312121` |
| S08 | 5 | `0001100011` |
| S11 | 5 | `0010100101` |

The code survives a change of time origin, time scale or nonzero voltage gain. It needs the correct voltage zero, time direction and number of turning points. If each measured extremum differs from the true value by at most $\epsilon$, a measured difference in absolute amplitudes exceeding $2\epsilon$ has the correct sign by the triangle inequality. The smallest certified lower bound on any comparison in either table is $10^{-6}$ in normalized voltage units. Thus errors below $5\times10^{-7}$ preserve the true codes if all extrema have been located correctly. Estimating extrema from sampled noisy data is a separate problem.

## What was checked

The [normalization](../chua-layer-forecast/README.md) fixes the real multiplier of the inversion half-return at $+1/2$ for a symmetric cycle, or of the full return at $-1/2$ for an asymmetric cycle. The section has $\gamma=0$. Each table has 34 markers. Each asymmetric marker represents both inverted cycles.

| Table | $(\alpha,m_0,m_1)$ | Distinct codes | Same code as base |
| --- | --- | ---: | ---: |
| [Base](base.jsonl) | $(9,-8/7,-5/7)$ | 34 | 34 |
| [Shifted](shifted.jsonl) | base plus $(0.006,-0.00035,0.00027)$ | 34 | 34 |

Interval arithmetic encloses every turning point and separates the amplitudes compared. Comparing the complete orders of absolute amplitudes instead would change six signatures, A01, A05, P55, P65, P75 and P85. The short rule was selected by inspecting both tables. This is a reproducible two-section result. It supplies neither an independent blind test nor a bound along every path between the sections.

## Which markers can a regular continuation connect?

Read the rows cumulatively. Each row assumes all previous conditions along the entire path. Counts include each unordered pair of different base markers once.

| Required along the path | Test | Pairs excluded out of 561 |
| --- | --- | ---: |
| Continuous family of embedded primitive cycles in the $C^1$ topology | Jones span and number of terms, unchanged by mirroring | 286 |
| Odd vector field and hyperbolic cycles with regular local return maps | Central symmetry | 398 |
| Transverse switching at $x=\pm1$ | Cyclic sequence of outward sides | 535 |
| Simple extrema and transverse crossings at $x=0$ | Bands cut by $-1,0,1$ | 558 |
| No ties of signed extremum values | Cyclic signed ranks | 560 |
| Strict absolute comparisons at the specified lags | Two-lag code | 561 |

The [certified polygons](../chua-layer-forecast/isotopy_normalized.json) represent the actual knots. A continuous path of embedded smooth curves preserves ambient isotopy. Central inversion mirrors the knot and reverses the exponents in its Jones polynomial. A mismatch in span or term count therefore excludes either choice of representative. Agreement leaves the question open.

For a hyperbolic cycle the local fixed point of the return map is unique. In an odd field its inverse is another cycle. If they coincide, local uniqueness forces them to keep coinciding nearby. If distinct, their compact images remain separated nearby. This proves local constancy of symmetry. Simple crossings and extrema persist, and strict inequalities cannot change sign continuously. These last tests depend on the observable. A tie may occur while the cycle remains attracting. **The final count does not classify global connected components.**

## How to read the family graph

[Download the graph](graph.json) or [rebuild and test it](../../research/chua_genealogy/README.md).

- **16 numerical bifurcation edges.** The [registry](../chua-layer-prediction/extended-family-registry.json) traces daughters back to their parents. Reversing those chains gives, for example, E06 with 4, then 8, then 16 peaks. The two S08 steps are symmetry breaking and a period doubling. Its daughter tracking used a near-edge fallback. S11 uses the [second boundary calculation](../chua-layer-census/second-boundaries.json). S01 and S02 use the [daughter search](../../docs/chua-link-search.md). No threshold is inferred from a daughter sample.
- **Five numerical return sequences.** The [short returns](../../docs/chua-return-families.md), [long extensions](../../docs/chua-return-geometry.md) and [nested returns](../../docs/chua-nested-returns.md) group successive odd block counts. A sequence describes return geometry. Matching peak counts alone cannot establish descent.
- **Three certified links at the stated parameters.** The [S02 and S08 pair](../../docs/chua-link-certificate.md) is non-split with zero linking number. Each of the [two daughter pairs](../../research/chua_layer_atlas/LINKS.md) bounds an embedded annulus with zero framing. These statements concern coexistence at a point. Proving a connected path to the parent would need a separate continuation argument.

The graph records selected positive evidence. An absent edge makes no assertion about whether two branches can meet.
