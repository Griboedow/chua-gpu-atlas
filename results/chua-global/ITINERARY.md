# When the voltage word fixes every diode switch

On the entire [lossless atlas box](README.md), a primitive attracting cycle with outward word $(LLRR)^q$ has exactly $8q$ diode switches. It cannot graze a switching plane **anywhere on its layer**. This applies to every positive integer $q$ whenever the cycle exists. The [single-excursion family](../chua-finite-width/README.md) realizes this word for every $q\ge27$.

## Reading any cyclic word

At $x=e$ with $\dot x>0$ write R, and at $x=-e$ with $\dot x<0$ write L, where $e=1-h_0/h_1$. Use one least period. The [sign and visit theorem](../chua-stopping/README.md#reading-the-sign-word) gives the following test for any length $J$.

1. Fewer than three marks are impossible. If both signs occur, every run must have length at least two. Join the first and last runs when their signs agree.
2. With both signs present, assign each run of length $m$ a minimum of $\max(2,\lceil(m+2)/4\rceil)$ exterior visits. Sum these minima to get $v$. With only one sign put $v=\max(2,\lceil J/4\rceil)$.
3. The possible switch counts under these tests are $2v,2v+2,\ldots,2J$. The least period is below $59J$. The peak count lies between $J$ and $\lfloor(63J-1)/2\rfloor$. For a centrally symmetric cycle $J$ is even and the second half of the word is the sign reversal of the first.

If $v=J$, each visit contributes exactly one mark. The exterior sides follow the word letter by letter, separated by a middle flight. In particular every run of $(LLRR)^q$ has length two and needs two visits. Thus $J=4q$, there are $4q$ exterior and $4q$ middle flights, and there are no other switches. The tests alone are necessary conditions. Even if the symmetry test passes there can be asymmetric cycles with that same word.

## A bound on every grazing

All actual switches are transverse and only exterior quadratic touches are possible by the [crossing proof](../chua-rotation/README.md). Normalize the sign so the exterior is $x_o\ge1$. With time measured from the switch put

$$
f(t)=x_o(t)-e=-d e^{-Rt}+D e^{At}\cos(\Omega t+\phi),\qquad d\ge0,\quad D>0 .
$$

Write $-H=1-e$. A touch is a local minimum at $f=-H$. The [positive sample exclusion](../chua-rotation/README.md#2-small-inputs-cross-the-equilibrium-level) guarantees $f>0$ somewhere **before the first possible touch or inward switch**. Indeed `outer` in [the verifier](../../research/chua_rotation/rotation.cpp) allows zero return speed, and all its prefix checks apply up to a first touch. Hence a touch must follow an inward zero $s$ of $f$. Choose the last such zero before the touch. First suppose there is no further mark during this visit.

Continue the exterior formula without stopping it. For $p=2\pi/\Omega$ we have $f(s+p)\ge0$, with strict inequality if $d>0$, and $f'(s+p)<0$ since $f'(s)<0$. On $(s,s+p)$ the set where $f'<0$ consists only of an initial and a final interval. Indeed $e^{-At}f'=Rd e^{-(R+A)t}+h(t)$ for a sinusoid $h$ of period $p$. In each negative lobe of $h$, the inequality $(-h)e^{(R+A)t}>Rd$ holds on an interval by log concavity. Both $s$ and $s+p$ belong to such intervals on consecutive lobes.

The visit must end before $s+p$, since otherwise a positive value just before $s+p$ would force another mark. Up to that end the only possible minimum after $s$ is at the end of the initial decreasing interval. If it is a touch, the function then increases from $-H$ and on its final decreasing interval remains above $f(s+p)\ge0$. There can be no inward switch before $s+p$ after such a touch. This contradiction proves the assertion.

If another mark does follow $s$, the next outward zero must be before $s+p$ by the same positive-value test. Up to that zero there is room for at most one minimum at $-H$. Therefore a visit with $j_f$ marks has at most $j_f-1$ grazings. With $N$ actual switches and $G$ grazings in a period, sum over all $N/2$ visits to get

$$
G\le J-N/2\le J-v,\qquad N+G\le J+N/2\le 2J.
$$

This bounds all contacts with either diode plane, including those that do not change affine regions. It also limits the number of extra variables needed in the [neutral boundary test](../chua-stopping/DECISION.md).

As the word is constant along the layer, the single-mark property holds throughout whenever $v=J$. For such words the entire layer admits transverse real-analytic flight charts. This removes the need to identify itineraries through grazings in their [component problem](CLASSIFICATION.md). Stability boundaries can still be complicated.

## Check a sequence

~~~sh
python research/chua_global/word.py 'LLRR LLRR LLRR'
python research/chua_global/word.py RLR
~~~

The first example forces 24 switches. The second is excluded by a single L between two R letters, counting the word cyclically. The [interactive version](https://griboedow.github.io/research/chua-gpu-atlas/results/chua-global/README.html#global) also looks up all matching catalogue records.
