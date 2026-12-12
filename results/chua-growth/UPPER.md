# An explicit upper bound on the number of layers

For an integer $Q\ge1$ let $L(Q)$ count [global layers](../chua-global/CLASSIFICATION.md#1-the-objects) with at most $Q$ outward crossings in one **least** period. Count a centrally inverted pair once. The result here is

$$
\boxed{L(Q)\le H(Q)=2^{18Q^2+58Q\log_2 Q+O(Q)}.}
$$

There is **no lower cutoff on the stability margin**. The bound also holds before identifying centrally inverted partners and for the number of connected components after restricting parameters to **any affine section** of the box. On a line this counts windows with their separate orbit branches. At one parameter value [Section 5](#5-a-sharper-ceiling-for-coexistence-at-one-setting) improves the leading coefficient from 18 to 8 for coexisting primitive sinks. Since $J\le K$, the same caps apply to components with a representative having at most $Q$ voltage maxima.

Here is a formula with all constants specified. Put $n=20Q+46$, $r=6Q+13$ and $D=44005Q^2$. Then

$$
H(Q)=2^{Q+2}(4Q)^4\,
2^{r(r-1)/2} D^n \big(n(D+6)+1\big)^r .
$$

This is a coarse worst-case ceiling. It gives no stopping test for whether the last component has been found. For layers with a representative above a [prescribed Schur margin](../chua-effective/README.md#counting-layers-at-a-prescribed-margin) one can get a smaller exponential bound in $Q$.

The main difficulty is that one list of switches can describe many connected components. Also, a trajectory with the right endpoints can pass through the wrong region between them. The proof bounds the number of components using at most four intermediate times in addition to the switch times. These four come from the number of free parameters.

## 1. Analytic equations with the region test postponed

Work in the lossless atlas with $h_i=\alpha(1+m_i)$ and

$$
p=(\alpha,\beta,h_0,h_1)\in
B=[9,9.015]\times[14,14.7]\times[-1.30,-1.27]\times[2.57,2.58].
$$

Write $C$ for a nonempty intersection of $B$ with an affine subspace, $d=\dim C\le4$. Use coordinates on the affine hull of $C$. Its relative interior is specified by at most eight strict linear inequalities after dropping faces containing the whole section. Every component of primitive sinks over $C$ meets the relative interior by [local continuation](../chua-global/CLASSIFICATION.md#1-the-objects).

The [crossing theorem](../chua-rotation/README.md) counts $J$ at $|x|=1-h_0/h_1$ with $x\dot x>0$. It gives $v\le J$ for the number $v$ of exterior visits and transversality at every actual region change. The [period](../chua-stopping/README.md) and [state](../chua-contact/README.md#fixed-period-and-fixed-peak-count) estimates give $T<59Q$ and $\|X\|_\infty<103$ when $J\le Q$. Start with an exterior entry and list the signs of the $v$ visits in order. Interleaving the middle flights gives $f=2v$ flights. There are fewer than $2^{Q+1}$ lists, even retaining cyclic duplicates.

Fix one list. Let $X_i$ be the initial state of flight $i$ and $t_i$ its duration. Extend the assigned affine field to all of state space with flow $\phi_i$ and linear part $E_i(t_i)=D_X\phi_i(t_i,X_i)$. Form the set $R$ of tuples satisfying the following conditions.

- Take $p$ in the relative interior, $\|X_i\|_\infty<104$, $t_i>0$ and $\sum t_i<59Q$.
- Set $x_i=\sigma$ at the start of an exterior flight of sign $\sigma$ and at the start of the middle flight immediately following it. Require $\sigma\dot x_i>0$ and $\sigma\dot x_i<0$ respectively.
- Require $X_{i+1}=\phi_i(t_i,X_i)$ cyclically. For $M=E_f(t_f)\cdots E_1(t_1)$, $\tau=\operatorname{tr}M-1$ and $\Delta=\det M$, require $1-\Delta$, $1+\tau+\Delta$, $1-\tau+\Delta$ all positive.

Even if some flight strays outside its region, $R$ is a real analytic manifold of dimension $d$ when nonempty. The adjacent fields agree on each joining plane. Consequently $M$ carries the nonzero initial velocity to itself. Transversality allows successive local elimination of the times by the implicit function theorem. In the derivative of the resulting return to the initial switching plane, the corrections from the times are multiples of the corresponding velocities. Hence this derivative is conjugate to the map induced by $M$ modulo velocity. The three strict Schur inequalities put its two eigenvalues inside the unit disk. The return fixed point therefore gives a local analytic graph over $p$.

Delete from $R$ every tuple having a flight strictly outside its assigned closed region at some intermediate time. The remaining set $S$ gives true strict sinks with possible repetitions. Touches are allowed, and the product $M$ is the true variational matrix by [continuation through contacts](../chua-contact/README.md). Projection to $(p,X_1,T)$ is continuous. Both traversal multiplicity and the primitive outward count are [locally constant](../chua-global/CLASSIFICATION.md#1-the-objects) here. Thus distinct counted components represented by this list must come from distinct components of $S$. We can keep repetitions and extra crossing counts in the equations.

## 2. At most four witnesses of a wrong region

Let $g$ be the product of the positive left sides defining the strict inequalities of $R$, writing the state bounds as $104^2-X_{ij}^2>0$. Also include the two positive spectral frequencies of Section 3 in $g$. Its factors extend continuously to the compact closure. At every omitted limit point some inequality becomes an equality, so $g$ tends to zero there.

Choose an arbitrarily small regular value $\lambda>0$ of $g$ on $R$ by Sard's theorem. Double the compact part $g\ge\lambda$ by setting

$$
Y=\{(z,w):z\in R,\quad g(z)=\lambda+w^2\}.
$$

This is a compact smooth $d$-manifold without boundary, possibly empty. At $w=0$ use regularity of $\lambda$. Let $A$ be the preimage of $S$ in $Y$ and $U=Y\setminus A$. A strict region violation persists with the same intermediate time near each violating tuple, so $U$ is open. Any finite choice of points from distinct components of $S$ lifts simultaneously for sufficiently small $\lambda$, and their lifts still belong to distinct components of $A$. It suffices to bound $b_0(A)$ uniformly in $\lambda$.

Use Betti numbers over $\mathbb F_2$. The compact pair $(Y,A)$ admits [compatible triangulation](https://modnet.imj-prg.fr/preprints/papers/archive/1057.pdf) since all flow expressions are restricted analytic on the bounded ranges and the region test is definable there. For $d\ge1$ the exact sequence of the pair and [Poincaré duality with compact supports, Hatcher, Theorem 3.35](https://pi.math.cornell.edu/~hatcher/AT/AT.pdf) on $U$ give

$$
H^0(Y)\longrightarrow H^0(A)\longrightarrow H^1(Y,A)
\simeq H_c^1(U)\simeq H_{d-1}(U).
$$

The first isomorphism follows by excision using arbitrarily small open neighborhoods of the subcomplex $A$ retracting onto it. Thus $b_0(A)\le b_0(Y)+b_{d-1}(U)$. For $d=0$ use just $b_0(Y)$.

A witness over a point of $U$ chooses a flight $i$, one of at most two sides of its region, and $0<u<t_i$ where the voltage strictly violates that side. Let $W_k$ record a point and $k$ ordered witnesses, allowing repetitions. The map $W_1\to U$ has local sections by retaining one witness. The homological descent inequality gives

$$
b_{d-1}(U)\le \sum_{k=1}^{d} b_{d-k}(W_k).
$$

For clarity, take the double complex with column $p\ge0$ the singular chains of $W_{p+1}$ and horizontal differential the alternating deletion of one witness. Augment by the chains of $U$. Restrict throughout to simplices projecting into a single domain of a local section. Subdivision for the induced open covers preserves vertical homology. The augmented rows are exact, since over each small simplex of $U$ we can prepend one chosen lift of it as a contracting homotopy. The unaugmented total complex therefore computes the homology of $U$. Taking vertical homology first bounds the rank in degree $d-1$ by the displayed sum. See also [Gabrielov and Vorobjov, §3.4](https://www.math.purdue.edu/~gabriea/GV02.pdf).

Each $W_k$ is a disjoint union of at most $(2f)^k$ systems indexed by the discrete choices. Including $Y$ as $k=0$ gives at most $2(4Q)^4$ systems per list.

## 3. Three Pfaffian functions per time, plus one shared function

A Pfaffian chain here is a list of analytic functions on the full real coordinate space. Each first partial derivative is polynomial in the coordinates and the functions up to and including that entry. We track the maximum degree of these derivatives separately from the polynomial degree of our equations in coordinates and chain entries.

For $h=h_0,h_1$ introduce three spectral variables each by matching coefficients in

$$
(z+h)(z^2+z+\beta)-\alpha z=(z-\eta)((z-a)^2+\omega^2),
\qquad \omega>0 .
$$

The [spectral brackets](../../docs/chua-orbit-bounds.md#spectrum) give unique analytic values and $\omega<4$ since $\omega^2\le |h|\beta/|\eta|<10$. Use forward time for both matrices, so $\eta$ is negative outside. For a time $s$ in the appropriate region put

$$
A_h=\begin{pmatrix}-h&\alpha&0\\1&-1&1\\0&-\beta&0\end{pmatrix},
\quad P=\frac{(A_h-aI)^2+\omega^2 I}{(\eta-a)^2+\omega^2},
\quad S_0=I-P .
$$

Then the flow is $c+E(s)(X-c)$ with $c=0$ in the middle and $c=\sigma(1-h_0/h_1)(1,0,-1)^T$ outside, where

$$
E(s)= e^{\eta s}P+
e^{as}\left(\cos(\omega s) S_0+
\frac{\sin(\omega s)}{\omega}(A_h-aI) S_0\right).
$$

Let $s_j$ run over the $f+k$ durations and witness times, with the corresponding $\eta_j,a_j,\omega_j$. A single extra chain entry makes all trigonometric expressions globally regular. Set $m=600Q$ and introduce coordinates $v_j$ by

$$
b_j=\frac{\omega_j s_j}{2m}=2v_j Z,\qquad
Z=\frac{1}{1+\sum v_j^2},\qquad \sum v_j^2<1.
$$

Indeed $\sum |b_j|<4\cdot 5\cdot59Q/(2m)<1$. The radial map $v\mapsto 2v/(1+\|v\|_2^2)$ carries the open Euclidean unit ball homeomorphically onto itself, so this extension preserves topology. On the whole coordinate space use the chain

$$
Z,\qquad e^{\eta_j s_j},\qquad e^{a_j s_j},\qquad u_j=\tan(2v_j Z)
\qquad (1\le j\le f+k).
$$

There are no poles since $|2v_j Z|\le1$ everywhere. The chain has length $1+3(f+k)\le r$ and derivative degree at most six by $\partial Z/\partial v_i=-2v_i Z^2$ and the tangent derivative. The angle equations now yield

$$
\cos(\omega_j s_j)+i\sin(\omega_j s_j)
=\frac{(1+i u_j)^{2m}}{(1+u_j^2)^m}.
$$

With positive common denominator $h_1\omega((\eta-a)^2+\omega^2)(1+u_j^2)^m$, the entries of the flow and linear part have numerator and denominator degrees at most $b=2m+8$. Each Schur expression has degree at most $3fb$ after clearing denominators by the cube of their product over the $f$ flights. Thus the doubled equation $g=\lambda+w^2$ has cleared degree at most $9fb+9f+13$. Besides the three Schur factors, $g$ uses degree at most $6f$ for the state bounds, $f$ for positive durations, $2f$ for crossing velocities, eight for parameter faces, two for frequency signs and one for the time cutoff.

Replace every cleared strict inequality $F>0$ by $Fy^2=1$ with its own real coordinate. This gives disjoint copies of the original set, one for each choice of signs. There are at most $5f+14$ such inequalities from $R$ including frequency signs, plus three per witness and one for the open unit ball. Counting section, spectrum, flights, double, witnesses, angles and inequalities gives at most

$$
4+6+4f+1+k+(f+k)+(5f+15+3k)\le n
$$

coordinates. All equations now have degree at most $22000 Q^2$, since $9fb+9f+13\le22000Q^2$ and the individual inequalities including the extra squares have smaller degree.

## 4. Counting with explicit constants

Here is the bound for one lifted system. Denote its equations by $F_i=0$ in $\mathbb R^N$ with $N\le n$. To handle a possibly singular and unbounded zero set $V$, take any finite collection of independent homology classes in $V$ and choose a radius $R_0>1$ containing their cycle representatives. The compact semianalytic set $V\cap\overline B_{R_0+2}$ has an open neighborhood retracting onto it, by triangulation. For sufficiently small $\epsilon>0$ the compact sublevel

$$
D_\epsilon=\left\{x:\ \sum_i F_i(x)^2+\epsilon\|x\|_2^2\le\epsilon c^2\right\},
\qquad R_0<c<R_0+1,
$$

lies in that neighborhood by compactness, uniformly in $c$. It contains the chosen cycles. Their classes stay independent since the retraction maps back into $V$ and fixes the representatives. Choose $c$ giving a regular level by Sard's theorem.

The total Betti number of $D_\epsilon$ is at most that of its boundary, by Mayer–Vietoris in the sphere $S^N$ using $D_\epsilon$ and the closure of its complement. In positive degrees below $N$ the boundary homology surjects onto that of $D_\epsilon$, every component meets the boundary and the top homology vanishes. A generic linear height is Morse on the compact smooth boundary. Its critical points solve the level equation together with $N-1$ directional derivatives perpendicular to the height direction. Regularity of the level and the nonsingular tangential Hessian make these solutions nondegenerate. By the Morse inequalities their count bounds the total Betti number.

No new chain entries are needed. All $N$ equations have degree at most $2\cdot22000Q^2+6-1\le D$. We use [Khovanskii's bound as stated by Gabrielov and Vorobjov, Lemma 2.5 and Theorem 3.1](https://www.math.purdue.edu/~gabriea/GV02.pdf). For $N$ equations of degrees at most $B_0$ with a common chain of length $r_0$ and derivative degree $\alpha_0$ on $\mathbb R^N$, it gives at most

$$
2^{r_0(r_0-1)/2} B_0^N
\big(\min(N,r_0)\alpha_0+N(B_0-1)+1\big)^{r_0}
$$

nondegenerate solutions. Here $N\le n$, $r_0\le r$, $\alpha_0\le6$ and $B_0=D$, giving the bound

$$
2^{r(r-1)/2} D^n\big(n(D+6)+1\big)^r .
$$

This bounds the size of every finite collection of independent classes and hence the total Betti number of each system. Multiplying by the list and witness counts proves the claimed $H(Q)$. Its quadratic term in $\log_2 H(Q)$ comes entirely from the Pfaffian chain length. Whether the unrestricted layer count itself has such a quadratic term remains open.

## 5. A sharper ceiling for coexistence at one setting

Fix **all** four parameters and let $N_p(Q)$ count primitive sinks with $J\le Q$ up to phase, retaining both inversion partners. Put $\rho=4Q+1$. Then

$$
\boxed{N_p(Q)\le 2^{Q+1}\binom{78Q}{2Q}\,
2^{\rho(\rho-1)/2}\,4^{6Q}
\big(\rho^2+18Q+1\big)^\rho
=2^{8Q^2+8Q\log_2 Q+O(Q)}.}
$$

Here it suffices to bound the number of nonsingular solutions of the original flight equations without any inequalities. Each physical sink contributes at least one such solution by the two successive implicit solves of Section 1. Distinct sinks cannot give the same states, times and list.

For each duration choose $\ell_j=\lfloor\omega_j t_j/\pi\rfloor$ and take $u_j=\tan((\omega_j t_j-\ell_j\pi)/2)$. There are at most $\binom{76Q+f}{f}$ choices of the nonnegative integer vector, since $\sum\ell_j<4\cdot59Q/\pi<76Q$. At any of the chosen solutions the change
$$
t_j=(\ell_j\pi+2\arctan u_j)/\omega_j
$$
is locally nonsingular, including at $u_j=0$. For fixed choices use the chain on the entire real space
$$
Z=\prod_{j=1}^f(1+u_j^2)^{-1},
\qquad \exp(\eta_j t_j),\qquad \exp(a_j t_j)\qquad(1\le j\le f).
$$

The coefficients of $t_j$ in the exponents and the frequency are now constants. There is no need to put $\arctan u_j$ itself in the chain. Differentiating the exponentials uses only the reciprocal $(1+u_j^2)^{-1}=Z\prod_{i\ne j}(1+u_i^2)$. Differentiating $Z$ gives $-2u_j Z^2\prod_{i\ne j}(1+u_i^2)$. Both chain length and derivative degree are at most $2f+1\le\rho$.

Substitute the prescribed initial voltages $x_j=\pm1$ directly. This leaves $3f$ equations of flight matching in $3f$ coordinates. Clearing $1+u_j^2$ in each flight gives degree at most four, since the cosine and sine numerators are $(-1)^{\ell_j}(1-u_j^2)$ and $(-1)^{\ell_j}2u_j$. The extra solutions of the extended systems do not affect the upper bound. Khovanskii's theorem with $3f\le6Q$, multiplied by the number of lists and integer vectors, gives the result.
