# Three outward passages are the sharp minimum

**Computer-assisted theorem.** Consider any nonconstant periodic orbit of the [lossless three-segment circuit](../chua-contact/README.md) in the closed box

$$
9\le\alpha\le9.015,\qquad 14\le\beta\le14.7,\qquad
-1.30\le h_0\le-1.27,\qquad 2.57\le h_1\le2.58.
$$

If both transverse multipliers have modulus at most one, count the outward passages $J$ through $|x|=1-h_0/h_1$, the strict voltage maxima $K$ and the actual diode switches $N$ in the least period $T$. Record the sign of $x$ at each passage. Let $b_{\rm ch}$ be the number of sign changes in that cyclic word, including its closing step. Then

$$
\boxed{3\le J\le K,\qquad N\ge4,\qquad N/2\le J\le 2N-2b_{\rm ch}.}
$$

$$
\boxed{T<\min(59J,75N),\qquad 2K<\min(63J,77N).}
$$

The [certified three-peak orbit](../chua-census/README.md) attains $J=K=3$ with strict attraction. The [four-peak witness](../chua-peak-search/README.md) at $\beta\approx14.22778519454$ attains $N=4$. Thus the first two counts in the [global classification](../chua-global/CLASSIFICATION.md) are empty throughout all four parameter ranges, even if neutral multipliers are allowed. The peak bound extends the earlier result on the classical one-dimensional scan. The witnesses establish sharp minima across the box. They make no existence claim at any other parameter.

## Reading the sign word

A visit begins at an outward switch through $|x|=1$ and ends at the next inward switch. A touch stays inside its visit. Every visit contributes passages on a single side. In a **mixed** cyclic word each maximal same-sign block of length $m$ needs $v$ visits with

$$
\boxed{2\le v\le m\le 4v-2.}
$$

In fact its first visit contributes at most five passages, every intervening visit contributes at most four, and the last contributes exactly one. A word entirely on one side has at least two visits and at most four passages per visit. These rules exclude isolated signs at any count. For example $++-$ is impossible. A block of seven plus signs between minus signs needs at least three visits. For a fixed word the allowed switch counts under these tests are precisely the even integers from $2v_{\min}$ to $2J$, where

$$
v_{\min}=
\begin{cases}
\max(2,\lceil J/4\rceil),& b_{\rm ch}=0,\\[2mm]
\displaystyle\sum_{\text{blocks}}\max(2,\lceil(m+2)/4\rceil),& b_{\rm ch}>0.
\end{cases}
$$

First exclude $J<3$ and all singleton blocks of mixed words. To see the interval claim, choose each block's visit count between its lower bound and $m$. Allocate one passage to each visit, then fill the remaining capacities in order. The total capacity covers $m$, so every such count works combinatorially. The independent integer intervals sum to an integer interval. This describes exactly what these necessary tests permit. Realization by a trajectory is a separate question.

In particular, $J=3$ forces a word entirely on one side, while $J=4$ with both signs forces $++--$ up to cyclic shift and exactly eight switches. The [verified word](../chua-separation/README.md#replay) of S08 at $\beta\approx14.32991005$ is LLRR, so the mixed minima $J=4$ and $N=8$ are attained together.

Even when repetitions are initially allowed in a search, every traversal with $J=3,4,5$ in the closed multiplier range is primitive. Repeating a shorter cycle at least twice would require $J\ge6$, since its transverse multiplier moduli would likewise be at most one.

[Visit proof](#how-many-passages-can-one-visit-contribute) · [Small-count verifier](../../research/chua_stopping/small.cpp) · [Replay](cover.csv) · [Stopping at general counts](DECISION.md)

## Why two cases suffice

The [equilibrium crossing proof](../chua-rotation/README.md) applies with non-strict multiplier bounds. Its large-speed alternative invokes the [alternation exclusion](../chua-alternation/README.md), which gives a multiplier of modulus **strictly greater** than one. The determinant estimate becomes $\log D\le0$, still giving $T<15T_{\rm out}<64J$. All its contact and crossing exclusions are unchanged. In particular every switch is transverse, exterior quadratic touches are allowed, and each exterior visit contributes $j_f\ge1$ passages with duration $t<2+9j_f/4$.

Group each middle flight with the next exterior flight. A same-side pair means that the middle flight exits on the side where it began. The [per-visit proof below](#how-many-passages-can-one-visit-contribute) uses only the crossing results. It shows that mixed words need at least four visits and four passages, and a same-side pair contributes at most four passages. It also gives $c<1/256$ for the inward deficit.

To exclude one-visit cycles and $J\le2$, only these cases remain, including repetitions. The first time bound uses $t<2+4(2.12)<21/2$. The second uses $t<2+9/4$.

| Case | Same-side pairs | Maximum passages per exterior | Upper time bound per exterior | Parameter boxes visited | Surviving cells summed over rounds | Unresolved |
|---|---:|---:|---:|---:|---:|---:|
| 1 | 1 | 4 | $21/2$ | 5,348 | 9,575,668 | 0 |
| 2 | 2 | 1 | $17/4$ | 1,172 | 4,640,838 | 0 |

An exterior touch stays in its flight. A middle flight can contain arbitrarily many extrema in the test. This avoids inferring $J$ from the number of switches or peaks.

## How a cell is rejected

Use the [section coordinates and flight formulas](../chua-rotation/README.md#coordinates-of-one-pair) with input $(w,c)$ and output $(W,P)$. Normalize the inward start to $x=1$ by odd symmetry. Write $\sigma=\pm1$ for the exit sign, $s$ for middle duration and $t$ for exterior duration. We cover $(s,c,t)$, enclosing the remaining quantities by the existing verifier. Both ends obey

$$
0\le c<1/256,\qquad 0<w,\qquad w+9c/2<39/16,
$$

and similarly for $(W,P)$. For $s\ge7$ a single cell uses $e^{-rs}\le10^{-6}$, $|C_i|\le0.003$, $|S_i|\le0.0012$ from $r>2.16,\ a>0.93,\ \omega>2.5$. The middle formulas in this cell use the equivalent undivided identities or divide numerator and denominator by the same positive dummy value. No time cutoff is needed for the tail test.

For clarity put $k_0=k/b,\ m_0=m/b$ using the [section constants](../chua-alternation/README.md#one-pair-with-three-free-variables). Write $B_i=e^{-rs}, B_o=e^{-Rt}$, $C_\ell=e^{\mu l}\cos(\nu l)$ and $S_\ell=e^{\mu l}\sin(\nu l)/\nu$ with the relevant duration $l$ and eigenvalue $\mu+i\nu$. Subscripts $i,o$ mean middle and exterior. At the outward switch the real middle mode in signed coordinates is $Q=k+bv-md$, where $v$ is outgoing speed and $d$ the outgoing deficit. With $H=-h_0/h_1$ the exterior endpoint must obey

$$
0=H(1-C_o+A S_o)+(Q/b-k_0)S_o+
d\,[C_o-B_o+(m_0-R-A)S_o].
$$

This is the exterior return equation after substituting $v=Q/b-k_0+m_0d$. It narrows $d$ when the last coefficient excludes zero. The same substitution narrows $v-Rd$ in the final velocity. For exterior time at most $9/4$, the short-time return tests of the crossing proof also apply. For longer durations, repeated time doubling from durations at most $2.75$ gives the same flight functions. At guaranteed sample times $l/8$ discard any certified violation of the exterior region. Starting from the strictly negative displacement $x_o-e$ at entry, each certified negative then positive sample pair forces an outward passage. Discard cells exceeding their budget. Samples of uncertain sign are skipped.

### A necessary trace bound for the whole orbit

The new test uses **one matrix per pair**. For the map between inward sections, with sign normalization at the exit, compute its Jacobian multiplied by $WB_i$. This factor is strictly positive on every candidate orbit. Scaling avoids division by tiny terminal speeds or tiny $B_i$.

Here are the formulas to audit `jac` in the verifier. For an input variation $(dw,dc)$ put

$$
\begin{aligned}
U&=-b\,dw-m\,dc,\qquad L_i=a^2+\omega^2,\\
G&=B_i[-U C_i+(-dw-(r+a)U)S_i],\\
J_v&=B_i[L_i S_i U+(C_i-aS_i)(-dw-rU)].
\end{aligned}
$$

The middle endpoint variation of voltage and middle velocity at fixed time, multiplied by $B_i$, is $(U+G,rU+J_v)$. For $\Delta=h_1-h_0$, $D_0=r-R+1+h_0$ and $\eta=\rho R/(r+R)$, set

$$
u=\sigma[\eta U-(D_0G+J_v)/m_0],\qquad
M=\sigma(U+G)-u,\qquad
N=\sigma[rU+J_v-\Delta(U+G)]+Ru.
$$

Here $u$ is the signed exterior real mode of the variation. Indeed the middle real projection on a variation equals $bD_0\,\delta x+b\,\delta\dot x_i+m\,\ell_o\delta X$. On the real middle eigenvector normalized to unit voltage the exterior projection is $\eta$. This follows by applying $\ell_o$ to the difference of the two linear generators, $\Delta e_1 e_1^\top$. The term $-\Delta(U+G)$ converts the voltage derivative to the exterior generator. The field is continuous, so the fixed-time variation has no jump. The [flow derivative](../chua-contact/README.md) justifies this multiplication also for exterior touches.

With $L_o=A^2+\Omega^2$, the scaled terminal variations and the actual exterior acceleration are

$$
\begin{aligned}
x_*&=uB_o+MC_o+(N-AM)S_o,\\
v_*&=-RuB_o-L_oS_oM+(C_o+A S_o)N,\\
a_*&=-R^2P-L_o(P-H)-2A(W+RP).
\end{aligned}
$$

Projection back to the inward section adds time variation $x_*/W$ in these scaled variables. Hence the scaled Jacobian sends the input to

$$
(-Wv_*-a_*x_*,\ -WuB_o-RP x_*).
$$

Multiply these matrices in cyclic order. The sign normalization returns to the starting sign. The trace of the product divided by $\prod WB_i$ equals the sum of the two transverse multipliers. If they lie in the closed unit disk, this sum has modulus at most $1+D$ by the two-dimensional Schur inequalities, with

$$
D=\exp Z,\qquad Z=\sum [(-1-h_0)s-(1+h_1)t]\le0.
$$

The checker compares **before division**. For upper bounds on $Z$ of $-5,-3,-2,-1,0$ it uses $1.007,1.05,1.14,1.37,2$ respectively as safe upper bounds on $1+D$ (for instance use $e>2.718$). In a tail cell it uses the coarse bound 2. Here $J\le4$ implies $T<256$, placing every candidate pair's contribution in $[-1000,1000]$.

### Cover and replay

The initial partition uses 28 equal parts in $\beta$, two in $\alpha$, five in $h_0$ and three in $h_1$, with closed outward-rounded endpoints. Each position of an admissible cycle must survive the flight tests, must have output overlapping the next input, and must pass the cyclic trace test. For two positions the same candidate list is used twice. Each cell needs at least one partner with **both** overlaps and an admissible trace, including itself if applicable. Bucketing by the integer part of 16 times the speed retains every overlapping pair. Rejection of cells without a partner is therefore safe. The remaining cells are bisected in one coordinate, or the parameter box is bisected and its surviving list checked again in both children. Starting a child from the saved list cannot lose a cycle, since every one of its positions had to survive in the parent. Empty lists prove exclusion. An unresolved subdivision returns a nonzero exit code.

First run the [visit proof](#how-many-passages-can-one-visit-contribute). Reproduce the two cases from the repository root with strict IEEE arithmetic as in the [crossing verifier](../chua-rotation/README.md#reproduction). That proof and the [alternation proof](../chua-alternation/README.md) supply the initial bounds.

~~~sh
g++ -std=c++17 -O3 -ffp-contract=off research/chua_stopping/small.cpp -o /tmp/small
/tmp/small > /tmp/small.csv && cmp /tmp/small.csv results/chua-stopping/cover.csv
python research/chua_peak_search/verify.py results/chua-peak-search/peaks.jsonl 3 4
~~~

For a short check run `/tmp/small 8`. The CSV columns are the zero-based $\beta$ index, case number, parameter boxes visited including parents, deepest additional parameter split, surviving cells summed over rounds, and unresolved leaves. The 56 rows are a replay log. The verifier takes no data from the atlas or the log.

## How many passages can one visit contribute?

[Second verifier](../../research/chua_stopping/visits.cpp) · [Replay](visits.csv)

We prove a maximum of **four** for a same-side exit from the middle and **five** for an opposite-side exit. The proof starts with the crossing bounds $0\le c\le1/16$ and $w+9c/2\le39/16$. It requires no restriction on $J$, $K$ or the durations.

First tighten the inward deficit to $c<1/256$ on every candidate orbit. Every output satisfies $P=d e^{-Rt}$, with $d\le2$. Thus $t\ge13/8$ gives $P\le2e^{-3.9(13/8)}<1/256$. For shorter times the second verifier uses the original input range $0\le c\le1/16$, the endpoint speed bounds at both ends, and the short-time return tests to exclude $P\ge1/256$. Every input is the previous output, proving the new cap. The checker always applies this first test before restricting the remaining tests to inputs below the tighter cap.

In an exterior visit let $f=x_o-(1+H)$ and write

$$
f(l)=-d e^{-Rl}+\mathcal D e^{Al}\cos(\Omega l+\phi),\qquad
\mathcal D^2=(d-H)^2+\left(\frac{v-Rd-A(d-H)}{\Omega}\right)^2,\qquad
p=\frac{2\pi}{\Omega}.
$$

Within any one positive cosine lobe the set $f>0$ is an interval. For $d>0$ this follows from strict concavity of $\log\cos(\Omega l+\phi)+(R+A)l$ there. For $d=0$ it follows directly. Consequently, $k\ge2$ outward passages require $k$ distinct positive lobes.

Suppose $f$ has no positive value before time $q$ in the flight. Its first positive lobe contributing a passage has center later than $q-p/4$. The center of the negative lobe immediately preceding the $k$-th contributing lobe lies inside the visit and has time

$$
l_*>q+(k-7/4)p.
$$

At that center, $f\ge-H$ forces $\mathcal D e^{A l_*}\le H$. Hence $k$ passages are impossible if

$$
\mathcal D^2> H^2\exp[-2Aq-(4k-7)\pi A/\Omega].
$$

For same-side exits the verifier checks this with $k=5,\ q=0$. For opposite-side exits it uses $k=6$ and tries $q=0,1/16,\ldots,17/16$. For $q>0$ it proves strict negativity on all of $[0,q]$ by evaluating the exterior formula on intervals of length $1/32$. The checker uses $3.14159<\pi$ and the positive Taylor sum through degree 20 as a lower bound for the exponential with the **positive** exponent, then divides. All enclosures of the flight data, including the $s\ge7$ tail, use the same formulas as above.

### Why a side change requires two visits

Set $w_*=127/64$. For a middle flight exiting on the opposite side the verifier establishes $w>w_*$ at its inward start. If its following exterior flight has $t\le9/4$, the short-time return tests also exclude $W\ge w_*$ at the next inward switch. Both checks use the new deficit bound.

For **either** exit side suppose that the visit contains a negative cosine crest. This includes every visit with two or more passages by the positive-lobe argument above, and every visit of duration $t\ge9/4$ since $p<2.12$. At the last such crest the oscillatory amplitude is at most $H$. Thus at the endpoint $\mathcal D e^{At}\le H e^{Ap}<1.53H$, using $A<0.2$ and $e^{0.424}<1.53$. The endpoint quadratures give

$$
(W+RP+A(P-H))^2
=\Omega^2[\mathcal D^2 e^{2At}-(P-H)^2].
$$

Using $0.492<H<0.506$, $P<1/256$ and $\Omega<3.13$ gives

$$
W<0.1012+3.13\sqrt{(1.53\cdot0.506)^2-(0.492-1/256)^2}
<1.983<w_*.
$$

Every opposite-side pair therefore consumes an input speed above $w_*$ and produces one below $w_*$. The next pair must return to the same side. The visit immediately **before** any side change must have exactly one passage, since two would force the speed below $w_*$. This proves the claimed block rule, including the last-to-first adjacency. A mixed word has an even number of changes, at least two. The count of blocks is $b_{\rm ch}$ and the sum of their visit counts is $N/2$. Summing their individual inequalities gives $J\le 2N-2b_{\rm ch}$. For a single side the same bound follows directly with $b_{\rm ch}=0$.

For each visit the crossing proof gives $t<2+j_fp$, and $\Omega>2.97$ gives $p<2.12$. The nonpositive integrated divergence and the parameter bounds therefore yield

$$
T\le(1+3.58/0.27) T_{\rm out}<
\frac{385}{27}(N+2.12J)<\min(59J,75N).
$$

Apply $2K<T+2N$ from the [extrema estimate](../chua-rotation/README.md#why-the-count-controls-the-period) and $N\le2J$ to obtain the maximum-count bounds.

~~~sh
g++ -std=c++17 -O3 -ffp-contract=off research/chua_stopping/visits.cpp -o /tmp/visits
/tmp/visits > /tmp/visits.csv && cmp /tmp/visits.csv results/chua-stopping/visits.csv
~~~

Each row lists the zero-based $\beta$ index, parameter boxes visited, deepest additional parameter split, section boxes tested and unresolved leaves. Across all 28 rows this took 10,596 parameter boxes and 2,022,322 section boxes, with zero unresolved leaves. As in the small-count proof, the subdivision limits are work budgets. Reaching a limit with any unresolved case returns a nonzero exit code.
