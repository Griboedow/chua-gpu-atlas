# Why simple alternation cannot attract

**Computer-assisted theorem.** In the full lossless atlas box, a nonconstant periodic orbit whose strict voltage maxima all exceed $1$ and whose strict minima are all below $-1$ is unstable. This holds for any number of peaks, without assuming transverse diode contacts. In particular **every attracting cycle has a maximum at or below $1$ or a minimum at or above $-1$**.

Let $K$ count maxima over one full least period. In the excluded case the modulus of a transverse multiplier exceeds $(129/128)^{2K}$. This extends case 5 of the [small-peak census](../chua-census/README.md) to four varying parameters. The other four cases of that census are separate checks on its original slice.

[Interval verifier](../../research/chua_alternation/alternation.cpp) · [Replay log](cover.csv) · [Reproduction](#reproduction)

## The geometric condition

Use the [continuous Chua field](../chua-contact/README.md) with $h_j=\alpha(1+m_j)$ and

$$
\gamma=0,\qquad 9\le\alpha\le9.015,\qquad 14\le\beta\le14.7,\qquad
-1.30\le h_0\le-1.27,\qquad 2.57\le h_1\le2.58 .
$$

Follow a cycle from an inward switch until the next inward switch. There is a middle flight and then an exterior flight. A touch stays inside a single closed flight. The [contact analysis](../chua-contact/README.md) proves that a tangent switch changing region must be cubic and outward. Inward switches are transverse. A switch is never a strict extremum. Strict extrema alternate and all other stationary points are isolated inflections.

The hypothesis is equivalent to **successive exterior visits alternating sides, with exactly one strict extremum per middle and exterior pair**. Indeed, between consecutive extrema the voltage is strictly monotone and passes both thresholds under the stated voltage inequalities. Conversely every exterior visit must contain a strict extremum. If it is the only one in the pair, the middle flight is monotone, and the exterior extremum is strictly outside. In particular there are $2K$ pairs.

The [flight bounds](../../docs/chua-orbit-bounds.md) apply with closed flights by the contact analysis. Write $s,t$ for the middle and exterior durations. The state bound of 103 gives $|\dot x|<940$ in the middle and on the switches, hence $s>2/940>1/512$. The middle has zero strict extrema, giving $s<4.75$. For the exterior apply the more precise flight estimate with $k=1$, real decay rate $R>3.9$, pair growth rate $A<0.2$ and frequency $\Omega>2.5$. It gives

$$
t\le (1+A/R)\frac{3\pi}{\Omega}
       +\frac{\log(1+2R/\sqrt{A^2+\Omega^2})}{R}
  < (1+0.2/3.9)\frac{3\pi}{2.5}+\frac{1.5}{3.9}<4.875 .
$$

These bounds apply equally to a bounded complete solution with such pairs extending indefinitely in both time directions. The coordinate bound needs only boundedness for all time and the duration estimate uses only one flight.

## One pair with three free variables

Normalize by odd symmetry to start at $x=1$ moving inward. The pair ends at $x=-1$ moving inward, where the sign is reversed for the next pair. Write $\lambda_i=r$, $\lambda_o=-R$ for the real eigenvalues and $-a\pm i\omega$, $A\pm i\Omega$ for the complex pairs. For $j=i,o$, use $h_i=h_0,h_o=h_1$ and put

$$
\begin{aligned}
p_h(z)&=(z+h)(z^2+z+\beta)-\alpha z,\qquad
\Delta_j=p'_{h_j}(\lambda_j),\\
\ell_j&=(\lambda_j^2+\lambda_j+\beta,\ \alpha\lambda_j,\ \alpha)/\Delta_j,\\
L_i&=a^2+\omega^2,\qquad L_o=A^2+\Omega^2,\qquad H=-h_0/h_1.
\end{aligned}
$$

The row $\ell_j$ gives the voltage contribution of the real mode, by the residue of the resolvent. For $u=\ell_o X$ and $\rho=(1+H)(\ell_{ox}-\ell_{oz})=(h_1-h_0)\ell_{ox}/R$ one has

$$
\dot u=-Ru+R\rho\operatorname{clip}(x,-1,1).
$$

Integration from the infinite past gives $|u|\le\rho$ and the interval check gives $0<\rho<1$. Use the following three pairs of section coordinates.

| Event | Speed | Deficit |
|---|---|---|
| Inward at $+1$ | $w=-\dot x$ | $c=\rho-u$ |
| Outward at $-1$ | $v=-\dot x$ | $d=\rho+u$ |
| Inward at $-1$ | $W=\dot x$ | $P=\rho+u$ |

Speeds are in $[0,940]$, deficits in $[0,2]$. At the inward start and outward switch the real middle modes are $U=k-bw-mc$ and $-Q=-(k+bv-md)$, respectively, with

$$
m=\frac{\Delta_o}{\Delta_i},\quad
b=\frac{r+R}{\Delta_i},\quad
k=b(r-R+1+h_0)+m\rho
  =b\frac{-h_0\beta}{rR}.
$$

The first expression for $k$ follows by eliminating $y,z$ between the rows $\ell_i,\ell_o$ at the section. For the second set $w=c=0$ there. The inner and outer accelerations agree since $\dot x=0$. They give $\Delta_i k-L_i=L_o H$. Now use $L_i=-h_0\beta/r$ and $L_o=h_1\beta/R$.

Use the [homogeneous flight formulas](../chua-census/README.md#a-three-variable-enclosure-of-each-pair) with $C=e^{\mu\tau}\cos(\nu\tau)$ and $S=e^{\mu\tau}\sin(\nu\tau)/\nu$. In the middle set $(\mu,\nu)=(-a,\omega)$, $\tau=s$, $B=e^{-rs}$ and $c_0=k-mc$. Solving the opposite-side boundary condition gives

$$
D=\frac{1-B(C+(a+r-1/b)S)}s,\qquad
Q=\frac{1+C+(a-c_0/b)S}{sD},\qquad
U=-BQ,\qquad w=\frac{c_0-U}b .
$$

Thus $(s,c,t)$ suffice. If the denominator cannot be proved positive, keep the full ranges of $w,v,d$. Otherwise compute $v$ by the velocity formula, $d=(k+bv-Q)/m$, and intersect with the integral estimate

$$
d\in e^{-Rs}(2\rho-c)+(1-e^{-Rs})[0,2\rho].
$$

For the exterior change signs so the voltage is positive and set $(\mu,\nu)=(A,\Omega)$. The normalized exterior voltage is

$$
x_o(\tau)=1+H-d e^{-R\tau}+(d-H)C+
          \big(v-(R+A)d+AH\big)S.
$$

Impose $(x_o(t)-1)/t=0$ using first differences that extend continuously to $t=0$. Intersect $v$ with the solution of this equation when division is safe. Then $W=-\dot x_o(t)$ and $P=d e^{-Rt}$. At guaranteed sample times $j/8$ reject violations of the closed region, positive velocity in the middle, or negative then positive velocity outside, in normalized coordinates. Uncertain signs cause no rejection. These are necessary tests only.

## Using the neighbors without enumerating cycles

Each output $(W,P)$ is the next input $(w,c)$. Apply a succession of bounds to all pairs simultaneously. The table gives implications verified on the full boxes. Each decimal threshold in the table denotes its nearest binary64 value, used identically in a conclusion and in the next hypothesis.

| Stage | Assumed upper bound on $c$ | Assumed lower bound on $W$ | Proved lower bound on $w$ | Proved upper bound on $P$ |
|---:|---:|---:|---:|---:|
| 1 | 2 | 0 | 0 | 0.125 |
| 2 | 0.125 | 0 | 1.52 | 0.125 |
| 3 | 0.125 | 1.52 | 1.65 | 0.08 |
| 4 | 0.08 | 1.65 | 1.8 | 0.08 |
| 5 | 0.08 | 1.8 | 2.1 | 0.08 |
| 6 | 0.08 | 2.1 | 2.5 | 0.08 |

For instance stage 1 bounds the deficit at every following inward switch. Every pair also has a predecessor, so stage 2 may start from that deficit bound. Stage 2 bounds all input speeds and therefore all successor speeds in stage 3. Induction gives $w,W\ge2.5$ and $c,P\le0.08$ for stage 7. The argument applies to arbitrarily long cycles and to chains infinite in both directions.

### Stage 7. An expanding cone

The [flow derivative](../chua-contact/README.md) is the product of the linear flight exponentials, even across a cubic crossing. The map from one inward section to the next uses the transverse hit near the specified terminal time. Perturbed orbits may have additional contacts. Only the two chosen sections have to be transverse.

For a section displacement $(\delta w,\delta c)$ start the homogeneous middle variation at voltage zero, velocity $-\delta w$ and real mode $-b\delta w-m\delta c$. Denote its final voltage, velocity and real mode by $X,V,\Delta$. Apply the homogeneous exterior formula to

$$
x_0=-X,\qquad v_0=-(V-(h_1-h_0)X),\qquad
u_0=-(\Delta-(k-m\rho)X-bV)/m .
$$

This changes to the opposite sign and to exterior velocity coordinates at fixed time, as in the [census derivative](../chua-census/README.md#why-a-closed-walk-can-be-discarded). Call the result $X_f,V_f$. The normalized exterior acceleration at the end is $-2AW+L_o H-\Delta_o P$. Adding the time correction $X_f/W$ gives

$$
\delta W=-V_f-\left(-2A+\frac{L_o H-\Delta_o P}{W}\right)X_f,\qquad
\delta P=-u_0 e^{-Rt}-RP X_f/W .
$$

Check the two columns, then apply their enclosure to $(1,[-q,q])$ with $q$ the nearest binary64 value to $0.012$. In each retained cell the verifier gives $g>129/128$ such that $|\delta W|\ge g$ and $|\delta P|\le qg$. Thus the cone $|\delta c|\le q|\delta w|$ is invariant and the absolute first component grows by at least $g$. Iterating the derivative over one full period $n$ times gives growth by at least the $n$th power of the product of all $2K$ gains. The spectral radius formula proves the claimed multiplier bound. After a full period the normalized coordinates have their initial sign, so this is a multiplier of the original orbit.

## Reproduction

From the repository root, run

~~~sh
g++ -std=c++17 -O3 -ffp-contract=off research/chua_alternation/alternation.cpp -o /tmp/alternation
/tmp/alternation > /tmp/alternation.csv && cmp /tmp/alternation.csv results/chua-alternation/cover.csv
~~~

For a short replay use the executable with one box number, for example $0$. The full check uses equal closed subdivisions, 35 for $\beta$ and two each for $\alpha,h_0,h_1$. With indices starting at zero, the box number is $j_\beta+35(j_\alpha+2j_0+4j_1)$. The program subdivides each parameter box into $5^4$ smaller boxes for the spectral estimates and takes an interval hull. It checks all seven stages independently on each of the 280 parameter boxes using binary subdivision in $(s,c,t)$. Every split covers the parent, including its boundary. Failure to resolve a cell gives a nonzero exit status.

The [log](cover.csv) is output only. Its 1,960 rows record the certification flag, number of cells visited including internal nodes, maximum depth starting at zero and the least gain used in stage 7, printed with enough digits for binary64 round-trip. The run with GCC 14.2 visited 21,552,686 cells with maximum depth 30. All rows succeeded. This is a computer-assisted interval proof, without formal proof-assistant verification.

### Arithmetic and rate enclosures

The [census arithmetic](../chua-census/README.md#arithmetic-and-limits-of-the-proof) is used with IEEE 754 binary64, correct rounding to nearest, separate operations and assertions enabled. Pad every rounded endpoint outward by $2^{-49}(1+|x|)$, including square roots. The closed parameter grid is built from integer ratios using this arithmetic. The program brackets the real eigenvalue by opposite polynomial signs and encloses it by seven interval Newton steps. The remaining quadratic is checked to have positive squared frequency. The identity $\Delta_j=(\lambda_j-\mu)^2+\nu^2$ gives the derivative denominator.

For the flight functions evaluate the time and rate midpoints first. All complex exponents at the midpoint rates have modulus below 4. Indeed the middle has $\omega^2\le1.30\cdot14.7/2.16$ and $a<1$, the exterior has $\Omega^2\le2.58\cdot14.7/3.9$ and $A<0.2$. Halve the argument to at most the binary64 value of $0.14$, sum through degree 17 of the underlying exponentials, pad the first differences by $10^{-14}$ and double back. The divided tail is bounded even using $0.141$ for the reduced time, since $4e^{0.564}0.564^{17}/18!<10^{-14}$.

The following extra step controls interval growth when all rates vary. Write $r_*$ for either positive real rate, so $B=e^{-r_*\tau}$. At fixed time $\tau$ use straight segments from the rate midpoints to the rate box, with differentials

$$
dB=-\tau B\,dr_*,\quad
dC=\tau(C\,d\mu-\nu S\,d\nu),\quad
d(\nu S)=\tau(\nu S\,d\mu+C\,d\nu).
$$

Start from $0\le B\le1$ and $|C|,|\nu S|\le E$ with $E=1$ in the middle, $E=2$ outside below time 3 and $E=3$ otherwise up to time 5. Integrate along the segments and intersect repeatedly using the current enclosures. The same boxes cover all intermediate rates, so each step remains valid. For the rate differentials of the first differences $(B-1)/\tau,(C-1)/\tau,\nu S/\tau$, omit the factor $\tau$ on the right, with continuous extension at zero. Divide the last expression by the frequency.

Finally extend in time using $B'=-r_*B$, $C'=\mu C-\nu^2 S$ and $S'=C+\mu S$. For each first difference the time derivative is bounded by half the corresponding second derivative supremum from zero up to the time bound, by integration. For $B$ the ratio to a reference value lies in $[1/2,2]$ if the exponent changes by less than $0.4$. These bounds justify the intersections in the flight evaluator. Width comparisons and the choice of coordinate to bisect affect cost only.
