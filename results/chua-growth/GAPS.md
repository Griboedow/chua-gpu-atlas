# Separation of the encoded stability windows

[Exponential count](EXPONENTIAL.md) · [Block equation](FOLD.md) · [Binary construction](CODES.md)

In the exponential construction fix a sufficiently large physical block length $n$, $G=300$ and a common sufficiently large $d$. For distinct bit strings with this $d$, the **closed** intervals from the fold calculation have distance in $\beta$ at least

$$
s_n\, 2.8^{-H},\qquad s_n=|d\beta/da|.
$$

Here $H$ is the long initial negative run in the [code](CODES.md#the-code). The gaps are exponentially larger than the individual widths. This statement concerns the selected windows. Other cycles could coexist at the same settings.

## Why the long runs are present

Use the notation of [the uniform inverse](FOLD.md#1-a-uniform-inverse). Write $R_i(t,a)$ for the reduced equation of word $i$ where $i=1,2$. We first compare the two solutions of the incomplete system at the **same** $t,a$. Put $u_r=|\Delta X_r|$, $v_r=|\Delta Y_r|$ for the differences between words.

In the last $T$ negative positions both $X_r$ lie below $-0.18$ and $u_d=0$. On those positions the mean value theorem gives
$$
0.35 u_r\le u_{r+1}+1.01 v_r,\qquad
v_{r+1}\le\epsilon(u_r+v_r).
$$
If $u_{r+1}\le 6v_{r+1}$ these imply $u_r\le6v_r$. Thus by backward induction and then forward multiplication $v_0=v_d\le(7\epsilon)^T$, since all $|Y_r|\le\epsilon$. Also $v_1\le\epsilon v_0$. The codes have $T>d/5$, so these errors are smaller than $2^{-20d}$.

The first $G$ positions have $|X_r|$ near or above $\sqrt2$, and the next positive coordinate is close to 1 because it precedes the long negative run. In that run all but its last 16 positions have $|X_r+1|<0.01$. For the reference recurrence write $\xi=2\cos\theta$. The negative inverse acts by $\theta\mapsto\pi-\theta/2$, contracting to the angle of $-1$ by a factor $1/2$. Add the $2^{-26}$ perturbation from the inverse proof.

Write $l=G+H+1-16$ for the last retained index. For $1\le r\le l$,
$$
u_r\le u_{r+1}/1.97+v_r,\qquad v_{r+1}\le\epsilon(u_r+v_r).
$$
Take maxima $U,V$ of $1.9^{l+1-r}u_r,1.9^{l+1-r}v_r$ respectively on $1\le r\le l+1$. Then
$$
U\le 5+(1.9/1.97)U+V,\qquad
V\le1+\epsilon(U+V).
$$
These bound both maxima by absolute constants. It follows that
$$
|R_1-R_2|=O(1.9^{-H}),\qquad
|R_{1,t}-R_{2,t}|=O(1.9^{-4H/5}).
$$
For the derivative, use a one-sided five-point formula exact on polynomials of degree four with step $1.9^{-H/5}$ toward the longer side of the domain. The functions have uniformly bounded fifth derivatives for fixed $n$. Indeed the genuine branch is analytic on a neighborhood of the compact scaled box, and the same implicit differentiation with $\|M^{-1}\|<17$ applies at every fixed order. The Taylor error is $O(\text{step}^4)$.

## Comparing the windows

Suppose points $(t_i,a_i)$ on the two closed windows satisfy $|a_1-a_2|\le2.8^{-H}$. The determinant relation in [the window calculation](FOLD.md#3-converting-a-fold-to-a-whole-window) gives $|R_{i,t}(t_i,a_i)|=O(1.99^{-d})$. Compare the two derivatives at the same arguments, apply the mixed derivative bound, then use $R_{2,tt}<-1.9$. We get
$$
|t_1-t_2|=O(1.9^{-4H/5}).
$$
Taylor expansion of $R_2$ at its own solution and the uniform bound on $R_{2,a}$ now give
$$
|R_2(t_1,a_1)|=O(1.9^{-8H/5}+2.8^{-H}).
$$

At $(t_1,a_1)$ the first word has zero residual. The second solves every row except possibly the first abscissa step. Thus the difference at position 1 is bounded in norm by the last display plus $O(2^{-20d})$, using the common terminal run. Propagate forward to the first different letter in $W$. In the norm $\max(|\Delta X|,32|\Delta Y|)$ the Lipschitz bound is 5 along the segments between any two states used here, since $|X|\le2+2^{-26}$. During the retained part of the long negative run it is below $2.1$ by $|X+1|<0.01$. The total amplification is at most
$$
C_G 2.1^H 5^M
$$
where $C_G$ absorbs the fixed prefix and the 16 discarded steps. Since $H\ge8M$ and
$$
2.1\cdot5^{1/8}<\min(1.9^{8/5},2.8),
$$
the separation at that position tends uniformly to zero. Opposite symbols instead force a separation above $0.36$. This contradiction proves the assertion. All the compared states came from the same real chart, even when the last equation of the second orbit was temporarily left unsolved.
