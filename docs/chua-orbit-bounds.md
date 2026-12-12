# Bounding the Chua search from the number of voltage peaks

For a search use the [sharper period bound](../results/chua-knot-range/README.md#predictive-bounds) $P<10K$ in the same box. It also covers tangential contacts. The direct calculation below gives the state bounds and explains the conservative $23K$ time budget used in the [original search](chua-layer-forecast.md#coverage-theorem-and-its-limits).

## Statement

Let $K$ count the strict local maxima of the voltage $x$ over a **full least period** $P$. Write $X=(x,y,z)^T$ and $h_j=\alpha(1+m_j)$. Use the parameter box

$$
\gamma=0,\qquad 9\le\alpha\le9.015,\qquad 14\le\beta\le14.7,\qquad
-1.30\le h_0\le-1.27,\qquad 2.57\le h_1\le2.58 .
$$

Consider the continuous three-segment Chua field with

$$
A_h=\begin{pmatrix}-h&\alpha&0\\1&-1&1\\0&-\beta&0\end{pmatrix},
\qquad \dot X=A_{h_1}X+(h_1-h_0)e_1\operatorname{clip}(x,-1,1),
\qquad e_1=(1,0,0)^T .
$$

It has linear part $A_{h_0}$ in the middle and $A_{h_1}$ outside. Every nonconstant periodic orbit with only transverse contacts at $x=\pm1$ satisfies

$$
\boxed{N\le4K,\qquad 2/15<P<23K,\qquad \sup_t\|X(t)\|_\infty<103.}
$$

Here $N$ counts all affine flights on the full cycle, even if a computation uses half of it. Stability is unnecessary. The deliberately loose constants apply to the base slice and the tested slices of the inverse problem within the stated range of $\beta$.

## Flight count

There is no nonconstant periodic solution confined to one region, as follows from the spectrum below. Transversality isolates every contact, hence compactness of the period circle makes their number finite. Flights alternate between the middle and the exterior. Each exterior visit starts and ends on the same boundary and passes strictly beyond it. Its analytic voltage therefore has a strict extremum inside the visit. The voltage is nonconstant on each flight, with isolated stationary points, and the switches are never extrema. Maxima and minima alternate, giving $2K$ strict extrema in all. Hence $N/2\le2K$.

## Spectrum

The characteristic polynomial is

$$
p_h(z)=(z+h)(z^2+z+\beta)-\alpha z.
$$

A real root lies in $(2.16,2.27)$ in the middle and $(-4,-3.9)$ outside. The signs at opposite endpoints are negative and positive, respectively. It suffices to check these signs at the corners of each parameter box since the endpoint expressions are separately affine in the parameters.

Orient the middle flight forwards in time and the exterior flight backwards. Denote the resulting positive real eigenvalue by $r$. By the trace and determinant the remaining quadratic factor has roots $-a\pm i\omega$, where

$$
2a=\begin{cases}
r+1+h_0 & \text{in the middle},\\
r-1-h_1 & \text{outside},
\end{cases}
\qquad \omega^2=|h|\beta/r-a^2.
$$

The brackets above give $2<r<4$, $0<a<1$, and $\omega^2>6.25$ in both regions. In particular these two roots are genuinely nonreal and no affine piece has an imaginary-axis eigenvalue.

## Flight time and total period

Consider one oriented flight with $k$ strict extrema and duration $t$. The voltage relative to its affine equilibrium is

$$
f(u)=x(u)-x_{\rm eq}=Ue^{ru}+Re^{-au}\cos(\omega u+\phi),\qquad 0\le u\le t,
$$

where $R\ge0$. In the middle $x_{\rm eq}=0$ and the endpoints are on $x=\pm1$. In the exterior with sign $\sigma$ one has $x_{\rm eq}=\sigma(h_1-h_0)/h_1$ and both endpoints are on $x=\sigma$. Hence $|f(0)|=|f(t)|>0$, so $R>0$ and

$$
|U|(e^{rt}-1)\le R(1+e^{-at})\le2R.
$$

Set $L=(k+2)\pi/\omega$ and $H=\sqrt{a^2+\omega^2}$. The oscillatory part of the derivative is $RH e^{-au}\cos(\omega u+\psi)$. Suppose

$$
t>(1+a/r)L+r^{-1}\log(1+2r/H).
$$

Then $t>L$ and $e^{rt}-1>(2r/H)e^{(r+a)L}$. It follows that $r|U|e^{ru}<RH e^{-au}$ throughout $[0,L]$. At exactly $k+2$ consecutive points of $(0,L]$ the cosine in the **derivative** takes the values $+1$ and $-1$ alternately, in either starting order. Thus the derivative changes sign at least $k+1$ times inside the flight, a contradiction. Consequently

$$
t\le(1+a/r)L+r^{-1}\log(1+2r/H)<2(k+2)+0.75 .
$$

The last estimate uses $1.5\pi/2.5<2$ and $\log(1+8/2.5)<1.5$. Summing over flights yields $P<4K+4.75N\le23K$.

For a lower bound, the absolute row sums of both matrices are at most $\max(2.58+9.015,3,14.7)<15$. Continuity across the switching planes gives a global Lipschitz constant below 15 in the infinity norm. Write $V=\max_t\|\dot X(t)\|_\infty>0$. A velocity component attaining magnitude $V$ vanishes somewhere within circular time $P/2$ of that maximum because its integral is zero. Applying the Lipschitz bound between the two states gives $V<15VP/2$. This lower bound excludes the spurious zero-period solutions of the closed matching equations.

## Coordinate bound

Use the single exterior matrix $A_{h_1}$ in forward time and the bounded forcing in the statement. The scalar factor of $e_1$ has modulus less than 4. For a simple eigenvalue $\lambda$ of $A_{h_1}$ the spectral projection of $e_1$ is the residue of the resolvent applied to $e_1$,

$$
P_\lambda e_1=\frac{(\lambda^2+\lambda+\beta,\ \lambda,\ -\beta)^T}{p'_{h_1}(\lambda)}.
$$

Its infinity norm is less than 2. For the real mode the denominator has modulus greater than $3.9^2+2.5^2$ and the numerator has norm below $16+4+14.7$. For a complex mode $|\lambda|^2=h_1\beta/r<10$, the denominator has modulus greater than $5\cdot3.9$, and the numerator has norm below $10+4+14.7$.

For a bounded complete solution, integrate each stable mode from the infinite past and each unstable mode from the infinite future. The exterior matrix in forward time has one decay rate greater than $3.9$ and two growth rates greater than $0.16$. Therefore

$$
\|X(t)\|_\infty<4(2/3.9+4/0.16)<103.
$$

## Consequence for inverse search

Given $K$, enumerate the finitely many routes of length at most $4K$ and allocations of $2K$ strict extrema among their flights. Each allocation now has explicit bounds on the times and coordinates. With two free coordinates on each switching plane and one duration per flight, the cyclic matching equations involve at most $12K+1$ unknowns including $\beta$. A specified route can reduce this search.

The bounds remove the need for an empirical period cutoff. They alone imply neither finiteness of the roots nor termination of a numerical search. Individual durations may approach zero and the closure may contain grazings, repetitions and degenerate solutions. The word count can grow exponentially.

Run [time_box.py](../research/chua_layer_atlas/time_box.py) from the repository root to check the spectral, upper-time and coordinate estimates with rational arithmetic and to print the bounds for a chosen $K$. For example, for $K=85$ run

~~~sh
python research/chua_layer_atlas/time_box.py 85
~~~

The lower period bound follows directly from the three row sums above.
