# A full-dimensional set of accumulation points

[Overview](EXPONENTIAL.md) · [Reading the code](MARKER.md) · [Width](FOLD.md) · [A different question about coexistence](../chua-computable/README.md)

Keep the classical circuit fixed except for $\beta$. Call a value $\beta_0$ an accumulation point here if **every** open interval containing it contains exponentially many distinct attracting knot types as a function of the outward budget $Q$. More precisely require a $c>0$, independent of the interval, such that for every such interval and all sufficiently large $Q$ there are at least $2^{cQ}$ types with $J\le Q$ and Schur margin at least $1/2$. Allow the threshold on $Q$ to depend on the interval. Require the representatives at each budget to share one voltage word, and their closed stability windows to be disjoint and contained in the interval.

**Theorem.** In every neighborhood of the asymmetric homoclinic contact the set of these points has Hausdorff dimension **one**. In fact one can obtain compact subsets of dimension arbitrarily close to one with the same $c$ on each subset. This is a result about retuning the circuit. It supplies neither positive Lebesgue measure nor even one sink at the limit parameter itself.

## Variable positive runs

Fix an integer $r\ge2$ and $0<\eta<0.05$. We use finite words starting with $CRL^G R$ in the [block equation](FOLD.md), allowing at most $r$ consecutive positives after this prefix. Require a final negative run of length at least $d/5$. We first explain how to choose the constants. The order of choices matters. All constants in the following estimates may depend on $r,\eta,G,n$ but are independent of $d$ and of the rest of the word.

For each fixed $r$, the reference inverse in the tail has
$$
0<c_r\le|\xi_i|\le u_r<2,\qquad i\ge G+1,\quad i<d.
$$
Indeed $u_r$ can be taken as $r+1$ successive positive square roots $x\mapsto\sqrt{2+x}$ starting at zero, and $c_r=\sqrt{2-u_r}$. This includes the negative letter before the longest allowed positive run.

By the doubling identity every derivative subproduct over positions $1,\ldots,d-1$ of length $k$ lies in absolute value between $C_r^{-1}2^k$ and $C_r 2^G 2^k$. For the initial part use $2|\xi_i|\ge2\sqrt2$. Thus **the inverse norm is bounded independently of $G$** as well as of $d$. Take a small state tolerance $\zeta>0$. By the contraction and determinant estimates of [the fold calculation](FOLD.md#1-a-uniform-inverse), choose $|t|$, $|a+2|$ and the map errors sufficiently small that

- the incomplete solutions have $|X_i-\xi_i|<\zeta$ for $i>0$ and all derivatives through order two are uniformly close to their reference values,
- products of $2|X_i|$ lie between $C_r^{-1}(2-\eta/4)^k$ and $C_r 2^G(2+\eta/4)^k$,
- the factors $1\pm\|M_0^{-1}(M-M_0)\|$ raised to $2d-1$ change the determinant estimate by at most the factors $(1\pm\eta/4)^d$ in the respective directions.

These choices are possible uniformly. For the first assertion the implicit solves for derivatives have bounded right sides, bounded perturbations tending to zero in row norm, and bounded inverses. For the second each relative perturbation is at most $\zeta/c_r$. All further decreases of $\zeta$ and of the map errors used below can be arranged at this stage.

At the reference point $R_a\to-2/3$ as $G\to\infty$ by dominated summation of the inverse products. Also $R_t\to0$, $R_{tt}\to-2$ uniformly as $d\to\infty$ by the geometric estimates in [Section 2](FOLD.md#2-the-remaining-equation), replacing 8 by $C_r$. Thus we may ensure $R_a<-1/2$ and $R_{tt}<-1.8$. Shrink the $t$ interval relative to the $a$ interval so the variation in $R$ from moving $t$ is less than a quarter of the $a$ radius, and $a'$ is small enough for strict concavity of $a(t)$. Now take $G\ge\max(300,r+1)$ large enough to put $R(0,-2)$ strictly within an eighth of that radius in the reference problem. Take $n$ sufficiently large and then $d$ sufficiently large, so $R_t(0,a)$ is uniformly small compared with the $t$ radius. This last assertion follows directly by back substitution from $X_{d,t}=1$ with $Y_{i,t}=O_r(\epsilon)$, where $\epsilon$ bounds the small errors. The same inverse products now have base at least $2-\eta$. These choices give a unique interior fold and a whole closed window, with
$$
c(2-\eta)^d\le V_f\le C(2+\eta)^d .
$$
The width and margin conclusions of [Section 3](FOLD.md#3-converting-a-fold-to-a-whole-window) follow with those bases. Fixed higher derivatives are bounded by implicit differentiation for fixed $n$, as in [the gap proof](GAPS.md). For $r=2,\eta=0.01$ one can also keep $G=300$ and the explicit chart there. When smaller errors in the comparison below are needed one can shrink the chart and increase $n$.

## Comparing different lengths

Put $\lambda=2-\eta$, $\mu=2+\eta$. Suppose two words have identical letters at positions $1,\ldots,l-1$, with $l<\min(d_1,d_2)$. For any $a_1,a_2$ in the respective closed windows,
$$
|a_1-a_2|\le C\lambda^{-l}.
$$
If the letters at $l$ differ and $l$ is sufficiently large, we also have
$$
|a_1-a_2|\ge c\mu^{-l}.
$$
All constants here are independent of lengths and letters. This statement includes two windows of different periods.

**Upper estimate.** Compare first at the same $t,a$. Align the last $\min(T_1,T_2)$ negative positions backwards from $C$ even if the periods differ. The [terminal estimate](GAPS.md#why-the-long-runs-are-present) gives $v_0=|\Delta Y_0|\le 2^{-20l}$ after choosing small enough errors. Indeed the negative inverse from zero stays between $-1.5$ and $-0.6$, so the same induction applies. Put $u_i=|\Delta X_i|$, $v_i=|\Delta Y_i|$. On matching letters,
$$
A_i u_i\le u_{i+1}+2v_i,\quad
A_i=|X_i^{(1)}|+|X_i^{(2)}|-\epsilon,\qquad
v_{i+1}\le\epsilon(u_i+v_i).
$$
By the arithmetic-geometric mean inequality on each factor, every $k$-fold consecutive product of the $A_i$ is at least $C_r^{-1}(2-\eta/2)^k$. This uses the product bound for each of the two states and a sufficiently small $\epsilon$.

Take maxima $U,V$ of $\lambda^{l-i}u_i,\lambda^{l-i}v_i$ over $1\le i\le l$. Back substitution from $u_l\le5$ and a geometric sum give $U\le C_{r,\eta}(1+V)$. The second recurrence gives $V\le1+\epsilon(U+V)$ since $v_1\le\epsilon v_0$. Absorb the small term, giving $u_i+v_i\le C\lambda^{i-l}$. In particular the two reduced equations differ by $O(\lambda^{-l})$ on the common chart. Because $|R_a|>1/2$, the functions $a(t)$, hence their maxima, differ by this order. The width estimate gives the asserted upper bound for the windows.

**Lower estimate.** Compare actual points of the two windows. The bound just proved on the reduced equations and a one-sided three-point derivative formula with step $\lambda^{-l/3}$ give a difference $O(\lambda^{-2l/3})$ of their $t$ derivatives at common arguments. At the two actual orbits $|R_{j,t}(t_j,a_j)|=O(\lambda^{-d_j})$. Since $R_{2,tt}<-1.8$ and $R_{2,ta}$ is bounded, this gives $|t_1-t_2|=O(\lambda^{-2l/3})$. At $(t_1,a_1)$ the second equation therefore has residual at most
$$
C\left(|a_1-a_2|+\lambda^{-4l/3}\right)
$$
by Taylor expansion at $(t_2,a_2)$. At these common arguments the difference in the two states at position 1 is bounded by the same expression, using the terminal estimate.

To propagate this bound use the norm $\max(u_i,Bv_i)$ with $B$ a large fixed constant. By the mean value inequality each step costs at most
$$
\max\{2|X_i^{(1)}|+u_i+\epsilon+2/B,\ (B+1)\epsilon\}.
$$
Choose $B$ large, then $\epsilon$ small, using $|X_i^{(1)}|\ge c_r/2$. The product through step $l-1$ is bounded by $C\mu^l$. Indeed the terms from $\epsilon+2/B$ can be absorbed by raising the upper base $2+\eta/4$ to $\mu$. The remaining correction is bounded by $\exp(C_r'\sum u_i)$, uniformly bounded by the backwards estimate at the common arguments. At $l$ the signs differ, so $u_l\ge c_r$. Since $\lambda^{4/3}>\mu$, the lower bound follows. This argument also applies with $r=2,\eta=0.01$ on the original chart. For example $B=10^5$ suffices for the forward estimate.

## Passing to infinitely many choices

Start with $CRL^G R^{H_0}$ for $H_0$ large enough that the lower estimate applies from then on. Follow it by infinitely many groups of $r$ free binary letters $L,R$ and a forced $R$. At each group boundary truncate and finish with enough negatives to occupy half the completed word. Take any point of its closed window. The upper estimate makes these choices Cauchy with a limit independent of the completion whenever the common prefix grows and the hypotheses hold. The lower estimate separates two limits at first disagreement $l$ by at least $c\mu^{-l}$ in $a$. The change to $\beta$ merely rescales all distances by the fixed positive $s_n$.

Give the free letters independent fair weights. At depth $j$ the $2^{rj}$ cylinders have pairwise distance at least $c'\mu^{-j(r+1)}$ and mass $2^{-rj}$ each. A ball smaller than half this distance meets at most one. Taking successive scales shows that its mass is at most a constant times its radius to the power
$$
s=\frac{r\log 2}{(r+1)\log(2+\eta)}.
$$
Summing over a cover proves Hausdorff dimension at least $s$ for this compact set of limits.

Finally fix any one such limit and any neighborhood of it. Keep a sufficiently long finite initial segment ending at a group boundary, then append $R^{100}$ and use that whole prefix as $A$ in [the two-letter marker construction](MARKER.md). The upper estimate puts every sufficiently long resulting window inside the neighborhood. Two different compositions of the same total length have a first mismatch, so the lower estimate separates the closed windows. The marker proof gives different knot types. With $d=\lfloor Q/(4n)\rfloor$ there are at least
$$
2^{(\log_2\theta)Q/(16n)-O(1)}
$$
of them, where the subtracted constant can depend on the neighborhood. Take for example $c=(\log_2\theta)/(32n)$. This proves the claimed property throughout the compact set.

Given any neighborhood of the contact choose $n$ sufficiently large for the whole rescaling interval to lie in it. We may do this separately for each $r,\eta$. Letting $r$ increase and $\eta$ decrease gives dimension at least one, which is also the ambient upper bound. The proof does not interchange the infinite word limit at fixed $n$ with the rescaling limit $n\to\infty$.
