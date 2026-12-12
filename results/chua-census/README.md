# The smallest stable cycle has three voltage peaks

**Computer-assisted theorem.** Fix the continuous three-segment Chua circuit with
$\alpha=9$, $\gamma=0$, $m_0=-8/7$, $m_1=-5/7$, breakpoints $\pm1$ and
$14\le\beta\le14.7$. Count strict local maxima of $x$ in one **full least period**.
Every nonconstant periodic orbit with one or two such peaks has a transverse
multiplier of modulus greater than one. This includes orbits with tangencies.

The [three-peak witness](../chua-peak-search/peaks.jsonl) at
$\beta\approx14.2133943127449$ has six transverse flights and a stable return.
Its independently enclosed period is about $8.8996157362$. Thus **three is the
sharp minimum across the interval** for orbitally asymptotically stable cycles.
Existence at every parameter is a different question. This result leaves the
number of unstable cycles, and the census for three or more peaks, unspecified.

There is also a consequence for **arbitrarily long cycles**. If successive
exterior visits always alternate sides and each visit together with the preceding
middle flight contains exactly one strict extremum, the cycle is unstable.
Case 5 below uses only local adjacency and expansion, independent of word length.

## Reproduce the result

Run from the repository root with a C++17 compiler and, for the positive witness,
the Python dependencies of [the peak search](../chua-peak-search/).

```sh
g++ -std=c++17 -O3 -ffp-contract=off research/chua_census/census.cpp -o /tmp/census
/tmp/census > /tmp/cover.csv && cmp /tmp/cover.csv results/chua-census/cover.csv
python research/chua_peak_search/verify.py results/chua-peak-search/peaks.jsonl 3
```

For a short test, `/tmp/census 21` checks the five cases over the entire
closed interval $[14.21,14.22]$ containing the witness. The full run uses 70
closed parameter intervals $[14+j/100,14+(j+1)/100]$, $0\le j<70$.
An unresolved row gives a nonzero exit status. [The 350 recorded rows](cover.csv)
are a replay log. The [program](../../research/chua_census/census.cpp) computes
the exclusions from scratch without using the log, the witness or catalogue data.

| Case | Exit signs | Extrema allowed per pair | Maximum subdivision depth | Boxes bisected |
| --- | --- | --- | ---: | ---: |
| 1 | + | 4 | 21 | 287,131 |
| 2 | ++ | 2, 2 | 21 | 2,825,164 |
| 3 | −− | 3, 1 | 14 | 1,285,069 |
| 4 | +−− | 2, 1, 1 | 6 | 1,347,086 |
| 5 | −−−− | 1, 1, 1, 1 | 14 | 787,533 |

Every row has zero unresolved cases. The CSV records the number of initial boxes
after the individual flight tests, the largest number surviving graph pruning in
any round, and the cumulative number bisected. Several boxes can describe the same
periodic orbit.

## Why five cases suffice

Use the field and the estimates in [the flight bounds](../../docs/chua-orbit-bounds.md).
Here $h_0=-9/7$, $h_1=18/7$. We first extend those estimates to possible
nontransverse contacts. At $x=\eta=\pm1$ and $\dot x=0$ we have $y=-\eta/7$.
If $\dot y\ne0$, the leading term in $x-\eta$ is $9\dot y\,t^2/2$ in local time.
This is an isolated touch. Keep it inside the same affine flight and count its
extremum. If $\dot y=0$, then $z=-8\eta/7$ and $\ddot y=\beta\eta/7$, so

$$
x(t)=\eta+\frac{9\beta\eta}{42}t^3+o(t^3).
$$

Indeed $\dot x=9(y+\eta/7)+O(|x-\eta|)$ and integration with Grönwall's
inequality first gives the order of the displacement, then its stated coefficient.
The cubic crossing is outward with the same derivative sign on both sides.
Every contact is isolated, hence there are finitely many on a period circle.
Inward crossings are transverse. These observations preserve the flight count,
analytic flight representation and estimates in the linked proof. A flight
may touch a boundary inside its closed region. Its switches cannot be extrema.

A pair consists of a middle flight of duration $s$ and its following exterior
flight of duration $t$. Use the odd symmetry to start each pair at $x=1$ moving
inward. Its exit sign $\sigma$ is positive for a return to the same side and
negative for a crossing to the opposite side. Signs multiply to $+1$ around
a full cycle. Every exterior flight has an odd positive number of strict extrema.
The middle flight has an odd number for $\sigma=+1$ and an even number for
$\sigma=-1$, by the signs of $\dot x$ just inside the two ends. There are $2K\le4$
extrema in all. This gives exactly the five budgets above up to cyclic permutation,
including all smaller admissible counts. For example, with two side changes one
pair can use three extrema only if the other uses one.

Every flight has at most three extrema, since there is always at least one
elsewhere. Thus the flight bound gives $s,t<10.75$, rounded up to 11 in the
cover. The full period exceeds $2/15$. The state bound $\|X\|_\infty<103$
implies $|\dot x|<940$ in the middle and at its boundaries, so $s>1/512$ when
$\sigma=-1$. All these local bounds also hold for arbitrarily many pairs of
the type in case 5, since each such flight has at most one extremum.

## A three-variable enclosure of each pair

Write $\lambda_i=r>0$, $\lambda_o=-R<0$ for the real eigenvalues of the two
matrices, and $-a\pm i\omega$, $A\pm i\Omega$ for their respective complex pairs.
For each region $j=i,o$, the first row of the real spectral projector is

$$
\ell_j=\frac{(\lambda_j^2+\lambda_j+\beta,\ 9\lambda_j,\ 9)}
 {p'_{h_j}(\lambda_j)},\qquad
p_h(z)=(z+h)(z^2+z+\beta)-9z ,
$$

where $h_i=h_0$, $h_o=h_1$. Put $u=\ell_o X$ and
$\rho=\ell_o(3/2,0,-3/2)^T=(h_1-h_0)\ell_{ox}/R$.
Then $\dot u=-Ru+R\rho\,\operatorname{clip}(x,-1,1)$, so $|u|\le\rho<1$
on every bounded complete solution by integration from the infinite past.

Use coordinates $w=-\dot x$, $c=\rho-u$ at the normalized inward section. At
the middle exit let $v=\sigma\dot x$, $d=\rho-\sigma u$. At the next inward
crossing let $W=-\sigma\dot x$, $P=\rho-\sigma u$. Thus $c,d,P\in[0,2]$.
Define

$$
m=\ell_{iz}/\ell_{oz},\qquad b=(\ell_{iy}-m\ell_{oy})/9,\qquad
k=\ell_{ix}-\ell_{iy}/7+m(\rho-\ell_{ox}+\ell_{oy}/7).
$$

The middle real voltage mode starts at $U=k-bw-mc$ and ends at $\sigma Q$
where $Q=k+bv-md$. Consequently $U=\sigma e^{-rs}Q$.
For any homogeneous flight relative to its equilibrium, with real mode $u_0$,
initial voltage $x_0$, velocity $v_0$, real eigenvalue $\lambda$ and pair
$\mu\pm i\nu$, use

$$
\begin{aligned}
 C&=e^{\mu \tau}\cos(\nu\tau),\quad S=e^{\mu \tau}\sin(\nu\tau)/\nu,\quad
 M=x_0-u_0,\quad N=v_0-\lambda u_0,\\
 x(\tau)&=u_0e^{\lambda\tau}+MC+(N-\mu M)S,\\
 \dot x(\tau)&=\lambda u_0e^{\lambda\tau}-(\mu^2+\nu^2)MS+(C+\mu S)N .
\end{aligned}
$$

The three box variables are **$(s,c,t)$**. For the middle flight set
$B=e^{-rs}$, $c_0=k-mc$ and evaluate $C,S$ at $s$ with $\mu=-a,\nu=\omega$.
Solving $x(s)=\sigma$ gives

$$
D=\frac{1-B(C+(a+r-1/b)S)}s,\qquad
Q=\frac{1-\sigma(C+(a-c_0/b)S)}{sD},\qquad
w=\frac{c_0-\sigma BQ}b.
$$

Use the velocity formula for $v$ and $d=(k+bv-Q)/m$. The program intersects
algebraically equivalent evaluations and the integral bound

$$
d\in e^{-Rs}\big(\rho-\sigma(\rho-c)\big)+(1-e^{-Rs})[0,2\rho].
$$

If positivity of $D$ is uncertain the program retains the full ranges for
$w,v,d$. Normalizing the exterior by $\sigma$ gives the voltage

$$
x(t)=3/2-d e^{-Rt}+(d-1/2)C+
       (v-(R+A)d+A/2)S,\qquad \mu=A,\quad\nu=\Omega.
$$

Impose $(x(t)-1)/t=0$, intersect $v$ with its solution when division is safe,
and enclose $W=-\dot x(t)$ and $P=d e^{-Rt}$. Closed boxes include zero
duration as a limit. First differences avoid discarding short flights.

At each multiple of $1/8$ guaranteed inside a flight, check compatibility with
the closed region. Count only forced alternations of the velocity sign, including
the one-sided signs at both ends. An uncertain sample is skipped. Missed excursions
or extra extrema can only retain more boxes.

## Why a closed walk can be discarded

Each box joins input rectangle $(w,c)$ to output rectangle $(W,P)$. A periodic
orbit requires a closed walk with successive rectangles overlapping. Remove
boxes without possible predecessors or successors. For a single pair require
self-overlap, and for two pairs require both directions with the same neighbor.
These short walks also require total time at least $0.13$, strictly below
$2/15$. The slack exceeds binary64 addition errors on at most four times bounded
by 11. Bisect surviving boxes and repeat. Initial widths are $1/16$ in $s$ and
$1/8$ in $t$, with a nonuniform partition of $[0,2]$ in $c$.

Unstable walks can be removed using the derivative of the inward return.
At a fixed time the variational matrix is the product of the affine flight
exponentials. To see this even at grazing, a perturbation of size $\epsilon$
remains $O(\epsilon)$ on a fixed time interval by Lipschitz continuity. The
linearization remainder is $O(\epsilon)$ and vanishes except when the base
voltage is within $O(\epsilon)$ of a breakpoint. This set of times has measure
$o(1)$ by isolation of contacts. Variation of constants gives a final error
$o(\epsilon)$. The variational matrices depend continuously on the initial
point by convergence of the coefficients almost everywhere. The transverse
inward section therefore gives a differentiable local return near the prescribed
end time even if a nearby trajectory makes additional contacts.

For a section displacement $(\delta w,\delta c)$ start the homogeneous middle
variation at $\delta x=0$, $\delta\dot x=-\delta w$, $\delta U=-b\delta w-m\delta c$.
Call its endpoint $(X,V)$ and its final real mode $\Delta=e^{rs}\delta U$.
Express the same variation in normalized exterior coordinates using

$$
x_0=\sigma X,\qquad v_0=\sigma(V-(h_1-h_0)X),\qquad
u_0=\sigma(\Delta-(k-m\rho)X-bV)/m .
$$

Propagate by the homogeneous formula to $(X_f,V_f)$. With
$Y=-W/9-1/7$ and $Z=(\rho-P-\ell_{ox}-\ell_{oy}Y)/\ell_{oz}$,
the time correction $X_f/W$ gives

$$
\delta W=-V_f-h_1X_f-9(1-Y+Z)X_f/W,\qquad
\delta P=-u_0 e^{-Rt}-RP X_f/W .
$$

The code bounds both columns and applies them to $(1,[-q,q])$ for $q$ the
binary64 value of $0.02$. If $|\delta W|\ge g>0$ and $|\delta P|\le qg$, the
cone is preserved and the first component expands by at least the factor $g$.
A failed bound gives zero and excludes nothing. A product of factors greater
than one around a cycle implies a multiplier of modulus greater than one by
iteration of the return derivative. This implies orbital instability.
For cases 1–3 the test uses the individual closed walks. For cases 4–5 it
requires **every surviving box** to have factor greater than one. In case 5
all positions share a single list and use only predecessor and successor tests,
which proves the stated extension to arbitrary lengths.

## Arithmetic and limits of the proof

The exclusion is a computer-assisted interval calculation, without a formal
proof assistant. The replay uses IEEE 754 binary64, round to nearest, separate
operations, no fast math and assertions enabled. The recorded build used GCC
14.2. Each rounded arithmetic endpoint, including square roots, is padded
outwards by $2^{-49}(1+|x|)$. This exceeds the binary64 unit roundoff $2^{-53}$
by a factor of 16 even before the absolute term, covering rounding in the padding
itself and subnormal errors. Interval Newton starts with opposite polynomial
signs and encloses the real root for every parameter in the closed interval.
The remaining quadratic has negative discriminant as checked by the positive
frequency bound.

For $B=e^{-r\tau}$ (or $e^{-R\tau}$), $C,S$ as above, the program encloses
$(B-1)/\tau$, $(C-1)/\tau$ and $S/\tau$ at the time midpoint. Halve the argument
to at most $0.14$, sum through degree 17 of the underlying exponentials, and
apply doubling identities. All exponents have modulus below 4 and frequencies
exceed 2.5. The divided remainder is bounded by
$4e^{0.56}0.56^{17}/18!<10^{-14}$ before doubling. Extension to the full time box
uses the mean value theorem with $B'=-rB$, $C'=\mu C-\nu^2 S$ and $S'=C+\mu S$.
The derivative of a first difference is bounded by half the supremum of the
second derivative from zero to the upper endpoint, by integration. The exterior
amplitude is below 2 for times below 3 and below 16 up to 11 since $A<0.2$.
The ratio of $B$ to its midpoint value lies in $[1/2,2]$ at radius below $0.1$.

All intersections are necessary conditions. Each split covers its parent.
A success requires elimination of an entire required list. The depth and size
guards report unresolved cases if the cover cannot finish.
