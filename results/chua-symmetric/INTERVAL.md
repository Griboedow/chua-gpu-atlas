# Verifying a full sheet by polynomial enclosures

[Global separation of symmetric cycles](README.md) · [Starting values](../../research/chua_symmetric/seeds.py) · [C++ verifier](../../research/chua_symmetric/boxes.cpp) · [Batch driver](../../research/chua_symmetric/boxes.py) · [First exits, gluing and orbit tests](../../research/chua_join/repetitions.py)

A narrow window in $\beta$ can move many times its own width when a slope changes. We solve for $\beta$ while fixing one flight duration. The same unknowns then describe a sheet of cycles on both sides of a stability boundary. Polynomial enclosures retain the dependence between coordinates, which is essential when testing a whole cell of parameters at once.

## What one cell proves

For a critical word of odd length $N$, take a signed half cycle with $4N$ flights. Each group of four consists of an exterior flight, a middle flight returning to the same diode, a second exterior flight and a middle flight to the other diode. The first group starts at $x=1$ and the group signs alternate. There are $m=12N+1$ unknowns $X$, consisting of $(y_i,z_i,t_i)$ at the start of each flight, followed by $\beta$. The terminal state is the negative of the initial state.

Use normalized coordinates $s=(u,v,w,\tau)$ in $[-1,1]^4$. The fourth control specifies a single duration $X_k=T$ at a zero-based index $k$. The other three controls span the full ranges of the atlas.

$$
\begin{aligned}
\alpha&=9.0075+0.0075u,&
h_0&=-1.285+0.015v,&
h_1&=2.575+0.005w,\\
T&=c_0+c_1u+c_2v+c_3w+H\tau,\qquad H\ne 0.
\end{aligned}
$$

The [seed generator](../../research/chua_symmetric/seeds.py) estimates neutral timings near the corners to choose $k,c_i,H$ and initial guesses. The input coefficients as read in binary64 define an exact affine chart. No assertion about a corner or a neutral point relies on the estimates.

Let $F(X,s)$ be the flight equations below with final row $X_k-T$ and $J=D_XF$. For every closed cell the verifier gives a polynomial predictor $P$ of total degree at most three in the four normalized **cell** coordinates, and two strictly positive radius vectors $d<r$. The result holds pointwise on the entire cell.

- The equations have a unique solution with $|X-P|\le r$ componentwise. It satisfies $|X-P|<d$ and depends continuously on the controls.
- The Jacobian $J$ is nonsingular throughout the larger enclosure.
- On both end faces $\tau=\pm1$ the linearized equations with $\beta$ held fixed are nonsingular for **both** choices of multiplier $+1,-1$ at the signed seam.

The [separate verifier](../../research/chua_join/repetitions.py) checks first exits, glues neighboring cells, confirms the stability margin signs on the faces and compares the enclosed solutions with the specified witnesses. The algebraic inclusion alone makes no claim that a flight avoids an early switch.

## Equations in contracting directions

In a region of slope parameter $h$, the affine center is $(c,0,-c)$ with $c=0$ in the middle and $c=\pm(1-h_0/h_1)$ in the exterior. For a root $\lambda$ of

$$
p(\lambda)=(\lambda+h)(\lambda^2+\lambda+\beta)-\alpha\lambda,
$$

use $L=\lambda+h$, $q=L/\lambda$. The row $(1,L,q)$ is a left eigenvector by direct substitution. Its coordinate at a state $Y=(x,y,z)$ relative to the center is

$$
a(Y)=x+Ly+qz+c(q-1).
$$

For each flight use the real root and the root with positive imaginary part. The code encloses them and checks that their real parts are nonzero. Put $\varepsilon=1$ for negative real part, $\varepsilon=-1$ otherwise. Let $U,V$ be the initial and final states in that order if $\varepsilon=1$, in reverse order otherwise. Each modal equation is

$$
E a(U)-a(V)=0,\qquad E=\exp(\varepsilon\lambda t).
$$

Real and imaginary parts supply three real scalar equations per flight. The three distinct eigenvalues have independent left eigenvectors, so these conditions are equivalent to affine flight matching. The exponent always has negative real part. This choice avoids exponentially large fundamental matrices on long flights.

At fixed controls the state columns follow directly from the equation, including the negative sign where the final state repeats the initial section with inversion. The duration column is $\varepsilon\lambda E a(U)$. For the $\beta$ column use

$$
\lambda_\beta=-L/p'(\lambda),\qquad q_\beta=-h\lambda_\beta/\lambda^2,\qquad
a_\beta(Y)=\lambda_\beta y+q_\beta(z+c).
$$

The derivative is $E(a_\beta(U)+\varepsilon\lambda_\beta t\,a(U))-a_\beta(V)$.

## Polynomial inclusion and neutral faces

A floating-point iteration generates $P$ and a constant approximate inverse $C$ per cell. All of these numbers are treated as exact dyadics in the subsequent tests. Bound, entry by entry,

$$
b\ge |CF(P,s)|,\qquad
A\ge |I-CJ(P+\delta,s)|\quad (|\delta|\le r).
$$

The final tests use the same $A$ for both $a=d$ and $a=r$, and require

$$
\max_i \frac{b_i+(Aa)_i}{a_i}<1.
$$

In the weighted maximum norm this makes $X\mapsto X-CF(X,s)$ a strict contraction into the interior of each box. The derivative estimate makes $CJ$ and hence both $C$ and $J$ invertible. This proves existence, uniqueness and the asserted regularity. Only the final inequalities matter. Intermediate choices of the predictor, weights and preconditioner have no certification role.

On each face let $J_\sigma$ be the same bordered matrix with the two seam **state columns in the last flight only** multiplied by $\sigma=\pm1$. Thus $J_+=J$. For each sign solve $J_\sigma w=e_m$ with $e_m$ the last unit vector. A new constant preconditioner and cubic predictor for $w$ give the same contraction test for this linear system over the entire enclosure. The bottom entry of $w$ must exclude zero. By the cofactor formula this entry is the determinant after deleting the last row and column divided by $\det J_\sigma$.

At a transverse flight the endpoint condition uniquely determines the time perturbation from the starting section perturbation. Eliminating the time variables therefore identifies the kernel of that minor with the eigenspace of the signed section return for $\sigma$. In particular neither sign can occur as an eigenvalue on either face. This test permits a sign check at one point of each connected face, after the first exits and gluing have been established.

## One stability window on every fiber

Here a fiber fixes all three controls $\alpha,h_0,h_1$ and varies $\beta$. We count windows of the specified global layer. Other layers can coexist on that fiber. The [width calculation](../../research/chua_symmetric/widths.hpp) proves the following stronger statement for each of the 120 sheets.

**Theorem.** For every choice of the three controls in the closed box there is exactly one open stability interval of the specified layer in $\beta$, with a unique cycle up to phase at each point of that interval. Both endpoint functions of the three controls are real analytic locally, including local extensions across the parameter faces. The lower endpoint has signed multiplier $-1$ and the upper endpoint has signed multiplier $+1$.

### Detecting all neutral points

For a fixed triple of controls, let $P_s$ denote the signed half return on a transverse section, $D_s$ its derivative determinant and $b_s$ its derivative trace. The signed return follows the first half of a cycle and applies central inversion. The full return has the squared multipliers. Transversality holds by the first-exit proof, and the [width verifier](../../research/chua_symmetric/widths.hpp) checks throughout each cell

$$
\ell=\sum_i(-1-h_i)t_i<0,\qquad -1<D_s=-\exp(\ell)<0,
$$

where $h_i$ in the sum means the slope parameter of flight $i$. The determinant formula follows from Liouville’s identity. Central inversion reverses ambient orientation and the signed flow multiplier is one. The two remaining Schur conditions for attraction are

$$
M_\sigma=1+D_s-\sigma b_s>0,\qquad \sigma=\pm1.
$$

Their sum is strictly positive, so their zeros cannot coincide.

Keep $T$ as the variable. Use the same bordered matrices $J_\sigma$ as in the face proof. For each sign the verifier proves nonsingularity over every full cell and encloses

$$
V=J_+^{-1}e_m=\frac{dX}{dT},\qquad
W_\sigma=J_\sigma^{-1}e_m,\qquad
g_\sigma=(W_\sigma)_\beta .
$$

Indeed $F_T=-e_m$. The cofactor identity above gives $g_\sigma=0$ precisely at $M_\sigma=0$. In particular $g_+=d\beta/dT$ everywhere. In any cell where the enclosure of $g_\sigma$ contains zero, solve an additional linear system

$$
J_\sigma Y=-\big(D_XJ_\sigma[V]\big)W_\sigma
$$

**at possible zeros** of $g_\sigma$. The system gives $Y_\beta=dg_\sigma/dT$ there by differentiating $J_\sigma W_\sigma=e_m$. In computing the right hand side the code omits the $\beta$ column times $(W_\sigma)_\beta$, which vanishes at those zeros. This omission does not apply to $V_\beta$. The sign $\sigma$ only modifies the differentiated seam columns, leaving the underlying orbit unchanged. The final row of $J_\sigma$ is constant.

In detail, for one mode put $R=\varepsilon\lambda$, $E=\exp(Rt)$ and $a_0=a(U)$ with the endpoint order above. Let $\delta_\sigma a(U)$ be the state part of the linear form $a$ applied to the two $W_\sigma$ state coordinates at $U$, taking account of the seam sign, and likewise at $V$ in the flight notation. The state and time terms of $J_\sigma W_\sigma$ in this equation are

$$
E\big(\delta_\sigma a(U)+R a_0 (W_\sigma)_t\big)-\delta_\sigma a(V).
$$

The routine `change` differentiates this expression along the orbit derivative with $W_\sigma$ held fixed, then negates it. In particular $E'=E(RV_t+\varepsilon\lambda_\beta V_\beta t)$ and the coefficients $L,q$ have derivatives $\lambda_\beta V_\beta,q_\beta V_\beta$. The estimator `solve_linear` uses the same polynomial residual test as the face computation, now including the error of this right hand side.

### From derivative signs to a width

The [replay results](widths.json) show that for each sheet and each sign $\sigma$ all cells admitting a possible zero certify the same nonzero sign of $dg_\sigma/dT$ there. Two distinct zeros of a continuously differentiable real function, both simple and crossing in the same direction, would require another zero between them crossing in the opposite direction or failing simplicity. Thus each $g_\sigma$ has at most one zero on a fiber.

At $\tau=-1$ the face sign check gives $M_-<0$ and hence $M_+>0$. At $\tau=+1$ it gives $M_+<0$ and hence $M_->0$. Each margin therefore vanishes exactly once. Their zeros occur in that order as $\tau$ increases, since the sum stays positive. The interval between them is the entire strict part of the sheet on the fiber. Its ends are analytic functions of the controls by the implicit function theorem applied to $g_\sigma$, since the crossing derivatives are nonzero and the affine flights are transverse.

The strict part of the graph is path connected. It is the interval between two continuous graphs over a rectangular base. It contains the certified primitive marker. The [number of traversals is locally constant](../chua-global/CLASSIFICATION.md#1-the-objects) on strict roots with the return time retained. Hence all its cycles are primitive. The [isolation argument](../chua-join/BARRIERS.md#an-isolating-chart) now identifies this connected strict image with the entire global layer.

Write $T_\sigma$ for the duration at the zero of $g_\sigma$. In all 120 cases $dg_+/dT<0$ at $T_+$, giving a strict maximum of $\beta$ there regardless of the sign of $H$. There is no other stationary point, so $\beta$ maps the strict interval bijectively to an open interval and the exact width is

$$
\boxed{W=\beta(T_+)-\beta(T_-)=
  \int_{T_-}^{T_+}g_+(T)\,dT>0.}
$$

The integral uses oriented limits. The positive continuous width has a positive minimum over the compact three-control base. The field `upper` gives a simple, generally conservative uniform upper bound $2|H|\max |g_+|$ from the interval enclosures. The fields `direction_plus` and `direction_minus` are the crossing signs in increasing $T$. The cell counts `plus_cells` and `minus_cells` count boxes needing the extra derivative test. They can exceed the number of roots.

## Different approaches to the two ends

One observable prediction goes beyond the width. Let $\rho$ be the larger modulus of the **full-period transverse** multipliers at a point of the stable interval. Put $\beta_\pm=\beta(T_\pm)$. For every sheet and every fixed triple of controls, the deficit from one satisfies

$$
\begin{aligned}
1-\rho &\sim c_-\,(\beta-\beta_-)
&&\text{as }\beta\downarrow\beta_-,\\
1-\rho &\sim c_+\,\sqrt{\beta_+-\beta}
&&\text{as }\beta\uparrow\beta_+.
\end{aligned}
$$

Both coefficients are positive. They can be computed locally from the same signed return. With primes denoting derivatives in $T$, put $D_\pm=D_s(T_\pm)$. Then

$$
c_-=\frac{2|M_-'(T_-)|}{(1-D_-)|g_+(T_-)|},\qquad
c_+=\frac{2|M_+'(T_+)|}{1-D_+}
\sqrt{\frac{2}{-g_+'(T_+)}} .
$$

Indeed the time elimination used above multiplies the unbordered determinant by nonzero analytic factors. For each flight these are the changes of modal coordinates, the nonzero velocity normal to the section and any nonsingular propagation used to reverse a mode. After elimination the section matching equations have identity endpoint blocks up to sign. Successively substituting the section variables leaves the signed two-dimensional return with the seam multiplier. Thus the minor is a nonvanishing analytic factor times $M_\sigma$, and $M_\sigma$ has a simple zero in $T$ because $g_\sigma$ does.

At the end with sign $\sigma$, one signed multiplier tends to $\sigma$ and the other to $\sigma D_\sigma$. They are real with opposite signs since $D_s<0$. Squaring them gives the full-period multipliers, so $1-\rho\sim 2M_\sigma/(1-D_\sigma)$ on approaching that end from the stable side. At $T_-$ the nonzero derivative $g_+(T_-)$ gives linear conversion from duration to $\beta$. At $T_+$ the derivative vanishes and $g_+'(T_+)<0$ gives a quadratic fold. This proves both formulas. In particular the linearized decay time in cycles, $-1/\log\rho$, grows with different exponents at the two ends. This argument makes no assertion about the existence or stability of a new branch at the signed $-1$ crossing.


## Arithmetic and error budget

The code uses IEEE 754 binary64, round to nearest, gradual underflow, no reassociation and no fused contraction. The numerical estimates below apply to [`boxes.cpp`](../../research/chua_symmetric/boxes.cpp) with assertions enabled and the replay flags in the [main note](README.md). There are no calls to a transcendental library in the enclosure tests. Unchecked matrix inverses, Newton corrections and coefficients from [`seeds.py`](../../research/chua_symmetric/seeds.py) only choose trial values.

### Four-variable Taylor models

A real model stores 35 signed coefficients for all monomials through total degree three and a uniform absolute error. All cell coordinates have modulus at most one. Bound a polynomial by the sum of absolute coefficients. Complex models store two real models, with scalar norm $|\Re|+|\Im|$ for estimates. This norm is submultiplicative.

For a product of models $(P,r),(Q,s)$ let $p_i,q_i$ be the sums of absolute coefficients at total degree $i$ and $p,q$ the totals. Retain the polynomial convolution through degree three. Add to its error

$$
\sum_{i+j>3}p_iq_j + r(q+s)+ps.
$$

There is additional roundoff padding below. For a reciprocal choose a polynomial $U$ by two approximate Newton iterations. If $\|1-vU\|\le e<0.2$, enclose $1/v$ around $U$ with radius $\|U\|e/(1-e)$. Discarding error terms in the generation of $U$ is safe because the residual is checked afresh.

For each cubic eigenvalue equation choose a polynomial $R$ by approximate Newton iterations. With the constant complex preconditioner $a$ computed from the center, take $\delta\ge2\|a p(R)\|$, rounded up. Require $\delta<0.01$ and $\|1-a p'(R+z)\|<0.49$ throughout $|\Re z|,|\Im z|\le\delta$. This proves contraction in the complex norm on the ball of radius $\delta$ for each parameter. For the real mode the predictor has zero imaginary coefficients, so uniqueness and conjugation make the root real. For the complex mode the imaginary enclosure is strictly positive. These tests also justify implicit differentiation of the roots.

To exponentiate $v=v_0+d$, use the degree-20 exponential series for $v_0/64$ of norm below $0.625$, then square six times. The initial analytic tail is below $2(0.625)^{21}/21!$. The computed series is enlarged by $2^{-42}$ in each part before the squarings. Indeed the absolute majorant of the Horner recurrence is at most $e^{0.625}<2$. Each stage uses two real products and an addition per complex product coordinate, division by a positive integer and addition of one in the real coordinate. With $u=2^{-53}$, even $2\gamma_{200}$ plus the analytic tail is below this allowance, where $\gamma_j=ju/(1-ju)$. For the remaining factor $e^d$ use an upper bound $\|d\|\le t<0.5$. The cubic series then needs error at most $t^4/12$ since $e^{0.5}<2$.

### Binary64 padding

Write $\eta=2^{-42}=2048u$. For nonnegative bounds `pad` adds a relative $\eta$ and an absolute $10^{-250}$ before rounding. This leaves more than $2000u$ relative slack above normal inputs. The following estimates specify how that allowance is used.

- In a sum or scalar product, each retained coefficient has a single rounding error bounded by $u/(1-u)$ times its computed modulus, up to gradual underflow. The added allowance is $\eta$ times the computed coefficient norm.
- A retained monomial of degree at most three has at most eight decompositions between the two factors. The convolution roundoff is bounded in coefficient norm by $\gamma_{9}pq$ plus underflow. The code allocates $\eta pq$. The sums forming $p_i,q_i,p,q$ use at most 35 coefficients each. Computing the dropped terms involves at most six degree pairs. A bound of $\gamma_{160}$ covers the evaluation of these nonnegative error formulas before final padding.
- Matrix products by an approximate inverse accumulate at most 265 scalar multiples in each row. This bound includes the [longer direct and inverted charts](../chua-classical/INTERVAL.md) through $N=22$. Let $S$ be the sum of absolute factors times their respective polynomial norms. If the accumulator starts at $a=0$ or $1$, the coefficient norm of the rounding error is at most $\gamma_{266}(|a|+S)$ plus underflow. By the triangle inequality this is at most $\gamma_{266}(\|\widehat P\|+2S)/(1-\gamma_{266})$ plus underflow, where $\widehat P$ is the computed polynomial. The code adds $\eta S$ and $\eta\|\widehat P\|$. Accumulation of the nonnegative error terms, including the input radii, has fewer than 400 rounding steps along any dependence path. The final row ratios have fewer than 600. The same padding dominates both.
- `pad` arguments, factors in scalar products and coefficient norms used in products are capped at $10^{15}$. A tiny term lost to gradual underflow before a local padding operation may be rescaled by a factor at most $10^{15}$ in these sums and products, or by dividing a row bound by a weight at least $10^{-13}$. Even a bound of $10^4\cdot10^{-307}\cdot10^{30}$ is below the absolute padding. The exponential series at its scaled center has its own absolute allowance. The input cell centers and radii on the normalized cube have error at most $2u$ in total, and the physical centers and scales have magnitude below ten. Each is enlarged by $\eta$ before use.

These estimates concern rounding in this interval calculation. They do not address model error in a physical circuit.

## Intermediate files and replay

[`boxes.py`](../../research/chua_symmetric/boxes.py) tries successively finer rectangular meshes, retaining only an entire successful computation. The accepted replay for 120 charts has 1,120 four-dimensional cells and 1,088 three-dimensional boundary cells. On each axis a mesh of size $n$ uses normalized centers $(2i+1-n)/n$ and radii $1/n$, with $0\le i<n$. All cell boundaries are included.

The intermediate `.bin` files contain little-endian binary64 values. The ten header entries are the four mesh sizes, $k$, and $(c_0,c_1,c_2,c_3,H)$. Cells follow in lexicographic order, first the full grid, then the faces $\tau=-1,+1$ with the last index suppressed. Each cell starts with the maximum accepted contraction ratio for the orbit and face tests and has $m$ rows of 37 numbers. The extra linear solves for the width proof separately require ratios below $0.99$. Each row gives the 35 predictor coefficients ordered by degree and lexicographic nondecreasing tuples of variable indices, then the inner and outer radii. All exported predictor and chart coefficients represent their exact binary values.

Run the [complete replay](README.md) to regenerate these files before the independent first-exit and gluing checks. For a single grid, after generating the seeds and compiling the checker, the following verifies the entire `S08_CRLLLLLLL` chart in one four-dimensional box and its two end faces.

~~~sh
/tmp/bxr /tmp/symseeds/S08_CRLLLLLLL.seed /tmp/S08_CRLLLLLLL.bin 1 1 1 1
~~~

A successful grid check establishes the algebraic statements in this note. Use the subsequent [physical and comparison checks](../../research/chua_join/repetitions.py) to infer separation of layers.
