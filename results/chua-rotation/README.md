# A period bound that survives diode grazings

Count the passages of the voltage **outward through an exterior equilibrium level**. On the classical transect these levels are $x=\pm 3/2$. For the full [lossless Chua circuit](../chua-contact/README.md) with $h_j=\alpha(1+m_j)$ put

$$
H=-h_0/h_1,\qquad e=1+H,\qquad
J=\#\{0\le \tau<T:\ |x(\tau)|=e,\quad x(\tau)\dot x(\tau)>0\}.
$$

Here $T$ is the **full least period**. A strict sink is a nonconstant periodic orbit with both transverse multipliers strictly inside the unit disk.

**Computer-assisted theorem.** On every strict sink throughout the closed box

$$
\gamma=0,\qquad 9\le\alpha\le9.015,\qquad 14\le\beta\le14.7,\qquad
-1.30\le h_0\le-1.27,\qquad 2.57\le h_1\le2.58,
$$

all contacts with $|x|=e$ are transverse. Every exterior flight has at least one outward passage through that level. All actual switches at $|x|=1$ are transverse as well. A grazing can occur only as a quadratic touch from the exterior. In particular

$$
\boxed{J\ge1,\qquad T<64J,\qquad N\le 2J,\qquad J\le K<34J.}
$$

$N$ counts actual region changes, and $K$ counts strict voltage maxima. The integer $J$ and even the cyclic list of signs at its passages are constant on each connected component of strict sinks up to phase. Central inversion reverses all the signs and preserves $J$.

The point of the bound is to fix a finite search domain **before** continuing a component. For example, observing seven passages bounds the entire component by $T<448$ with at most fourteen actual switches, even if a pair of diode contacts appears or disappears. Equal passage counts alone do not prove that two cycles belong to one component.

[Interval verifier](../../research/chua_rotation/rotation.cpp) · [Replay data](cover.csv) · [Reproduction](#reproduction)

## Why the count controls the period

In each exterior flight, change sign if necessary so the normalized voltage $x_o$ is at least one. Measure time from the outward switch. The voltage relative to the exterior equilibrium has the form

$$
f(\tau)=x_o(\tau)-e
       =-d e^{-R\tau}+D e^{A\tau}\cos(\Omega\tau+\phi),
\qquad d\ge0,\quad D>0.
$$

Here $3.9<R<4$, $0<A<0.2$ and $2.97<\Omega<3.13$. At the endpoints $f(0)=f(t)=-H<0$, where $t$ is the exterior duration.

We prove below that $f$ has only simple zeros and that some $\tau_0\le 2$ strictly inside the flight has $f(\tau_0)>0$. Set $p=2\pi/\Omega<9/4$. Further samples at $\tau_0+jp$ remain positive while in the flight, since the oscillatory contribution grows and the negative term decays. Samples halfway between are strictly negative. If the flight has $j_f$ outward crossings, then $j_f\ge1$ and

$$
t<\tau_0+j_fp \le 2+\tfrac94j_f\le\tfrac{17}4j_f .
$$

Indeed reaching that time would force at least $j_f+1$ positive samples separated by negative ones. Each exterior visit contributes two switches. A touch inside a closed flight contributes none. There must be a visit, since no single affine piece has a nonconstant periodic solution by the [spectral bounds](../../docs/chua-orbit-bounds.md).

Write $S_{\rm tot},T_{\rm out}$ for total middle and exterior durations. The [flow derivative](../chua-contact/README.md) is the product of flight exponentials, including at a grazing. Its determinant is the product of the transverse multipliers, since the flow multiplier is one. Taking logarithms gives

$$
0>(-1-h_0)S_{\rm tot}-(1+h_1)T_{\rm out}.
$$

Consequently $T<15T_{\rm out}<15(17/4)J<64J$.

Each outward passage has a strict exterior maximum before the corresponding inward passage, so $J\le K$. For an upper bound, multiply $\dot x$ on a flight by $\exp(-\lambda\tau)$ with $\lambda$ the real eigenvalue of that region. The derivative of the result is an exponential times a nonzero sinusoid. The complex mode cannot vanish because the endpoint displacements from the affine equilibrium have equal nonzero modulus. The sinusoid's frequency is below $\pi$ in both regions, by $\Omega<3.13$ and $\omega^2<1.30\cdot14.7/2.16$. Its zeros are spaced more than one unit apart. By Rolle's theorem the velocity has fewer than $l+2$ zeros on a flight of length $l$. Summation gives $2K<T+2N<68J$.

The simple zeros persist in a neighborhood of each sink by the implicit function theorem. Compactness of the remaining portion of its period circle excludes any extra zeros nearby. This proves local constancy and hence the component claim, including when a contact with $|x|=1$ changes type. Marking one outward equilibrium-level passage therefore gives a cyclic cover of degree $J$ on that component.

The counts $J_+,J_-$ on the two sides are also the **clockwise winding numbers** of the planar curve $(x,y)$ about $(e,0)$ and $(-e,0)$ respectively. At either level $\dot x=\alpha y$, so each counted passage is a positive crossing of the upper vertical ray at $+e$ or the lower vertical ray at $-e$ in the clockwise convention. The curve avoids both ray origins by transversality.

## Coordinates of one pair

Take a middle flight of duration $s$ and its following exterior flight of duration $t$. Normalize by odd symmetry to start inward at $x=1$ and denote by $\sigma=\pm1$ the side of the outward switch. Inward switches are transverse. An outward switch may be cubic with zero speed. Isolated touches stay in the same closed affine flight.

Use the [section coordinates and spectral projectors](../chua-alternation/README.md#one-pair-with-three-free-variables) of the alternation proof. With $u=\ell_o X$ the exterior real voltage mode and $\rho=(h_1-h_0)\ell_{ox}/R$, one has $0<\rho<1$ and

$$
\dot u=-Ru+R\rho\operatorname{clip}(x,-1,1),\qquad |u|\le\rho
$$

on bounded complete trajectories. In the following table the last row becomes the first row of the next pair after sign normalization.

| Section | Speed | Deficit |
|---|---|---|
| Inward at $+1$ | $w=-\dot x$ | $c=\rho-u$ |
| Outward at $\sigma$ | $v=\sigma\dot x$ | $d=\rho-\sigma u$ |
| Next inward at $\sigma$ | $W=-\sigma\dot x$ | $P=\rho-\sigma u$ |

The [coordinate bound](../../docs/chua-orbit-bounds.md#coordinate-bound) gives speeds below $940$ in the middle and on the switches. Thus $s>1/512$ if $\sigma=-1$. All deficits lie in $[0,2]$. In each region put $C=e^{\mu\tau}\cos(\nu\tau)$ and $S=e^{\mu\tau}\sin(\nu\tau)/\nu$ for the complex eigenvalue $\mu+i\nu$. In the middle use $(-a,\omega)$ at time $s$. With $r,b,k,m$ as in the alternation proof the [two possible exit signs](../chua-census/README.md#a-three-variable-enclosure-of-each-pair) give

$$
\begin{aligned}
B&=e^{-rs},& c_0&=k-mc,\qquad U=c_0-bw=\sigma BQ,\\
Q&=\frac{1-\sigma(C+(a-c_0/b)S)}{1-B(C+(a+r-1/b)S)},&
w&=(c_0-U)/b,\\
v&=rQ+\sigma\big((U-1)(a^2+\omega^2)S+
                         (C-aS)(-w-rU)\big),&
d&=(k+bv-Q)/m .
\end{aligned}
$$

The verifier uses first differences at short durations and retains all speeds and deficits if positivity of the denominator is inconclusive. It intersects equivalent expressions and the integral enclosure

$$
d\in e^{-Rs}\big(\rho-\sigma(\rho-c)\big)+(1-e^{-Rs})[0,2\rho].
$$

For the normalized exterior use $(A,\Omega)$ and set

$$
M=d-H,\quad V=v-Rd,\quad Z=V-AM,\quad D^2=M^2+(Z/\Omega)^2.
$$

Then $f=-d e^{-R\tau}+MC+ZS$. At return $f(t)=-H$, $P=d e^{-Rt}$, $W=-f'(t)>0$. Thus the three free interval variables for one pair are $(s,c,t)$ in addition to the circuit parameters.

## Three exclusions

### 0. No large maximal deficit

For every pair the checker excludes

$$
P\ge 1/16,\qquad P\ge c.
$$

It suffices to check $t\le1$ because $P\le2e^{-Rt}$. For a short same-side middle flight, if $s\sup|\dot x|<1/16$, the driving term $\rho(1-x)$ in the deficit equation stays below $1/16$. The terminal deficit is then strictly below $\max(c,1/16)$ after the positive exterior duration. This handles the limit of vanishing durations. All other cases use the return enclosures.

Choose an inward switch with maximal deficit on a periodic orbit. Apply the exclusion to the preceding pair. It follows that **every inward switch has $c<1/16$**.

### 1. Large speeds force instability

Use $G(w,c)=w+\tfrac92 c$. For $c\le1/16$ the verifier proves that

$$
G(W,P)\ge39/16\ \Longrightarrow\
G(w,c)>39/16,\quad \sigma=-1,
$$

and in this case the middle flight is strictly decreasing and the exterior has exactly one strict extremum.

For $t\ge9/4$ this premise is impossible. A negative crest of the cosine lies in the last $9/4$ time units, so $f\ge-H$ there implies $D e^{At}\le H e^{0.45}<0.795$. Also $P<0.001$, $0.492<H<0.506$, and $|P-H|>0.49$. Resolving the oscillatory derivative into its two quadratures at the endpoint gives

$$
G(W,P)\le \tfrac92P+AH+\Omega\sqrt{D^2 e^{2At}-(P-H)^2}<2.1.
$$

For the remaining durations the checker proves the implication on closed boxes. In the large-output case it checks $\dot x<0$ throughout the middle on eight intervals. Outside it establishes either $t<\pi/\Omega$ or both $V>0$ and $t<1.2<2\pi/\Omega$. For the first alternative it suffices to prove $t<0.99$ or both $t<1.2$ and $S(t)>0$.

To see why these tests suffice, write $f'=Rd e^{-R\tau}+e^{A\tau}h(\tau)$ with $h$ a sinusoid and $h(0)=V$. In either alternative the flight meets at most one negative lobe of $h$. On that lobe $f'<0$ means $(-h)e^{(A+R)\tau}>Rd$. This set is an interval by strict log concavity, including the case $d=0$ by direct positivity. Since $f'(t)<0$ and the flight starts outward, there is exactly one strict extremum.

A single large input on a periodic orbit now forces every preceding pair to satisfy the large-output conclusion. Following the cycle backwards exhausts its pairs. Such a cycle is unstable by the independent [alternation theorem](../chua-alternation/README.md). Every strict sink therefore has **$G(w,c)<39/16$ at each inward switch**.

### 2. Small inputs cross the equilibrium level

For $c\le 1/16$ and $G(w,c)\le39/16$ the verifier first excludes a middle endpoint with $v=0$ and nonpositive signed acceleration. The acceleration there is the same from both affine fields because the velocity vanishes. It equals

$$
-R^2d-(A^2+\Omega^2)M-2ARd.
$$

Truncate the middle flight at its first contact with either switching plane. All middle endpoint tests still apply, including the speed bound at the initial inward switch. At a stationary contact approached from the middle the signed acceleration must be nonpositive, even for a cubic switch. This contradicts the exclusion. Thus a strict sink has no middle touches or cubic switches. By the [contact analysis](../chua-contact/README.md), only exterior quadratic touches remain possible.

The checker also proves three facts about the exterior solution extended by its own affine formula.

1. $D>0.02$.
2. On $[0,2]$ the equations $f=f'=0$ have no common solution.
3. Before any possible inward return there is a positive sample of $f$ at time at most $2$.

For the third check it scans 64 closed time cells in order. Until a cell is proved positive, all earlier cells must exclude an inward return. If positivity is first proved only in a subdivision, the parent cell has already excluded a return. The second check continues through time $2$ even after positivity has been proved. A positive acceleration enclosure on an interval starting at zero proves strictly positive velocity at all positive times there, since $v\ge0$.

For $\tau\ge2$ a simultaneous zero would require

$$
D e^{A\tau}=d e^{-R\tau}\sqrt{1+((R+A)/\Omega)^2}<0.002,
$$

contradicting the first check. This completes the proof for all durations.

## Reproduction

From the repository root, run

~~~sh
g++ -std=c++17 -O3 -ffp-contract=off research/chua_rotation/rotation.cpp -o /tmp/rotation
/tmp/rotation > /tmp/rotation.csv && cmp /tmp/rotation.csv results/chua-rotation/cover.csv
~~~

Also replay the [alternation verifier](../chua-alternation/README.md#reproduction) for the instability step. The rotation verifier computes its own enclosures and reads no results files. Each row of the [log](cover.csv) records a completed exclusion. Counts include internal subdivision nodes. The last column gives the maximum depth after the initial eight closed $\beta$ slabs. Unresolved cells at depth 16 or failed assertions give a nonzero exit. These are computer-assisted interval calculations, without proof-assistant verification.

### Coverage and arithmetic

The parameter box is built from integer ratios using padded intervals. At each parameter node the program takes a hull of spectral bounds over $3^4$ subboxes. It covers both signs and the indicated deficit ranges. Middle durations through seven are covered in initial slabs of length at most $1/8$. The final slab stands for **all** $s\ge7$. There the checker replaces $B,C,S$ by $[0,10^{-6}]$, $[-0.003,0.003]$, $[-0.0012,0.0012]$ using $r>2.16$, $a>0.93$, $\omega>2.5$. It uses $0\le e^{-Rs}\le10^{-9}$. The finite placeholder for $s$ divides both numerator and denominator of the same ratio and cancels. Any earlier region tests use only times at most six. For $s\ge2.5$ the bound $e^{-Rs}\le10^{-4}$ also suffices.

The exterior checker imposes $(f(t)+H)/t=0$ using first differences, intersects $v$ with the solution where possible, and tests the closed region at preceding multiples of $1/8$. Two redundant identities tighten the bound on $W$. Write $Y=W+RP+A(P-H)$. Then

$$
Y^2=(\Omega^2 M^2+Z^2)e^{2At}-\Omega^2(P-H)^2,\qquad
S(t)Y=M e^{2At}-C(t)(P-H).
$$

For $z=2At\in[0,1)$ the code uses the degree-four Taylor polynomial of $\exp(z)$ plus $[1,3]z^5/120$. For short flights a further test excludes inward return if the coefficient of $v$ is nonnegative and the rest of the right-hand side is positive in

$$
\frac{f'(t)}{t}=\frac{C+AS}{t}\,v
   +Rd\,\frac{e^{-Rt}-C-AS}{t}-(A^2+\Omega^2)M\frac{S}{t}.
$$

The [rate and time enclosures](../chua-alternation/README.md#arithmetic-and-rate-enclosures) use IEEE 754 binary64, round to nearest, separate operations, assertions enabled and outward endpoint padding $2^{-49}(1+|x|)$. Here the ratio bound $[1/2,2]$ for the decaying exponential is used for rate-induced exponent variations below $1/2$, valid since $\exp(1/2)<2$. All exterior function evaluations have time below three. Closed subdivisions retain all shared faces, including zero duration as a limit. Unknown signs and inconclusive return tests require further subdivision or another sufficient bound.
