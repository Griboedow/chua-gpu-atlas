# Outward crossings and the separating plane

Let $\nu=(1,143/200,53/100)$ be the row separating the two [reference loops](../chua-infinite-components/README.md#2-reference-loops). Use the same lossless circuit, four-dimensional closed box and strict sink assumption as in the [period theorem](README.md). Normalize any exterior visit by odd symmetry so that $x\ge1$ throughout the visit. Write $u=\ell_o X$ and let $\rho$ be the value of $u$ at the positive exterior equilibrium.

**Computer-assisted bounds.** At the outward switch $x=1$ the speed and deficit satisfy

$$
0<v=\dot x<31/8,\qquad 0\le d=\rho-u<13/20.
$$

At any point of the closed exterior flight,

$$
\boxed{\quad \dot x\ge0\ \text{or}\ \rho-u\ge 1/10
\quad\Longrightarrow\quad \nu X>0.\quad}
$$

In particular both the outward switch and every outward crossing of the equilibrium level lie on the positive side of the separating plane in these normalized coordinates. In the original coordinates the negative exterior gives the opposite inequality by central inversion. This controls the positions of those passages relative to the plane. Identifying their cyclic order with a linking word also requires a topological argument.

## Proof

Use the [section coordinates](README.md#coordinates-of-one-pair) with the exterior normalized to be positive. The [first two exclusions](README.md#three-exclusions) give $0\le c<1/16$ and $w+9c/2<39/16$ at the preceding normalized inward switch. The [supplementary verifier](../../research/chua_rotation/link_bounds.cpp) covers both possible exit signs and all middle durations, including the unbounded final slab. It applies the same middle endpoint tests and the two input bounds. On each remaining enclosure it checks the stated upper bounds on $v,d$. Strict positivity of $v$ follows from the [exclusion of cubic switches](README.md#2-small-inputs-cross-the-equilibrium-level).

At exterior time $\tau$ let $p(\tau)=\rho-u=d e^{-R\tau}$. Put

$$
g=\frac{53}{100\ell_{oz}},\qquad
b_*=\frac{143/200-g\ell_{oy}}{\alpha},\qquad
a_*=1-g\ell_{ox}+b_*h_1,\qquad
L=a_*+g\rho-b_*(h_1-h_0).
$$

Eliminate $z$ using $u$ and then $y$ using $\alpha y=\dot x+h_1x-(h_1-h_0)$. The program checks $a_*,b_*>0$ and $L-g/10>0$, so

$$
\nu X=L+a_*(x-1)+b_*\dot x-gp(\tau)\ge L+b_*\dot x-gp(\tau).
$$

Thus $\nu X>0$ whenever $p(\tau)\le1/10$ and $\dot x\ge0$. For $\tau\ge1/2$, the bound $p(\tau)<(13/20)e^{-3.9/2}<1/10$ suffices. For $0\le\tau\le1/2$ the verifier proves the right-hand side positive on sixteen closed cells of length $1/32$, using the exterior derivative

$$
\dot x=Rd e^{-R\tau}-(A^2+\Omega^2)(d-H)S+(C+AS)(v-Rd).
$$

The affine extension may continue past the true return time. The inequality for $\nu X$ is used only while $x\ge1$. Together the two time ranges prove the implication.

## Reproduction

First replay the [period proof](README.md#reproduction), including its alternation check. Then run from the repository root

~~~sh
g++ -std=c++17 -O3 -ffp-contract=off research/chua_rotation/link_bounds.cpp -o /tmp/link_bounds
/tmp/link_bounds > /tmp/link_bounds.csv && cmp /tmp/link_bounds.csv results/chua-rotation/link_bounds.csv
~~~

The [log](link_bounds.csv) records 1,358 parameter nodes and 109,810 section nodes including internal subdivisions. The maximum parameter depth after the initial eight slabs is ten. The code reuses the [interval arithmetic and middle-flight bounds](README.md#coverage-and-arithmetic) directly. Unresolved cells at depth sixteen give a nonzero exit.
