# One attracting branch, two itineraries, three settings for the same q

**A switching word can change inside a single connected component of primitive attracting cycles.** Even on one side of the change, fixing the word and the normalized trace can leave two choices of β. The following interval proof exhibits both effects on one short arc in the [atlas box](../../docs/chua-finite-census.md).

Include isolated diode contacts in the orbit space and identify phases of a cycle. For the full-period monodromy $M$ put $\tau=\operatorname{tr}M-1$, $D=\det M$ and $q=\tau/(1+D)$. Follow an asymmetric cycle with **36 voltage maxima and 9 upward crossings of $x=0$**. With $h_j=\alpha(1+m_j)$, fix $\gamma=0$, $\alpha=9$, $h_1=18/7$ and the exact $h_0$ defined below. The cycle touches $x=1$ at $\beta_*$, with $h_0\approx-1.290303367423923305$ and $\beta_*\approx14.513221997338825526$. Rounded absolute settings cannot resolve the following offsets.

| $\beta-\beta_*$, rounded | Crossings of $x=\pm1$ | Event in order of increasing β |
|---:|---:|---|
| $-8.51111\cdot10^{-58}$ | 48 | Start of the certified arc |
| $-2.15730\cdot10^{-58}$ | 48 | $q=-1/2-10^{-30}$ |
| $-7.13087\cdot10^{-59}$ | 48 | Smooth nondegenerate minimum of $q$ |
| $-4.84509\cdot10^{-60}$ | 48 | $q=-1/2-10^{-30}$ |
| $0$ | 46 and one touch | Nonsmooth local maximum of $q$ |
| $+3.23300\cdot10^{-59}$ | 46 | $q=-1/2-10^{-30}$ |
| $+2\cdot10^{-58}$ | 46 | End of the certified arc |

The three solutions are exhaustive **on this arc**. All its cycles attract strictly and keep the same knot by [continuation through contact](../chua-contact/README.md). A [width calculation](../chua-global-width/README.md) using $q$ as coordinate must add contributions from all three monotone pieces. Their total width is approximately $1.05111\cdot10^{-57}$. Both endpoints are interior test points of the stability window.

## Locating the contact

[The verifier](../../research/chua_grazing_example/grazing.py) takes the [36-peak record](../chua-peak-search/peaks.jsonl) as a numerical starting guess only. It solves the 46 affine flight matching equations (three coordinates each) with direct closure, plus

$$
\tau=-1/2-2D,\qquad x(h)=1,\qquad \dot x(h)=0 .
$$

Unknowns are the section coordinates $(y_i,z_i)$ and durations $T_i$, together with $\beta,h_0,h$. Here $h$ is time from the start of flight 28, counting from zero. The [certificate](certificate.json) records the index of the positive exterior flight, the word and the parameter enclosures. The unique solution in the verified cube defines the exact settings. The full-period tangent multiplier is 1, including at the contact by the [flow derivative](../chua-contact/README.md). The transverse multipliers are $-1/2,-2D$ with $D\approx3.34604\cdot10^{-83}$.

On the right use the original matching equations at fixed $h_0$. With $h$ fixed they give $\partial_\beta x(h)>250$ and $|\partial_\beta\dot x(h)|<350$ throughout the arc on this side. Within $1/1024$ of $h$ the curvature $\ddot x>1$. For $\epsilon=\beta-\beta_*>0$ completing the square gives $x-1\ge250\epsilon-(350\epsilon)^2/2>0$. At zero only the minimum touches. Throughout this side $dq/d\beta<-2\cdot10^{28}$.

## Continuing through the touch

[Insert a central visit](../../research/chua_grazing_example/insert.py) of duration $0\le u\le6\cdot10^{-28}$ between exterior lengths $m-u/2,T_{28}-m-u/2$. Solve for the original flight variables, $\beta,m$. In homogeneous coordinates $(x,y,z,1)$ let $B,C$ generate central and positive exterior motion. At the new entry $X$ impose

$$
X_1=1,\qquad \left[\frac{\exp(uB)-I}{u}X\right]_1=0 .
$$

The quotient is analytic at zero with value $B$. The upper-right block of the exponential of $\left(\begin{smallmatrix}uB&B\\0&0\end{smallmatrix}\right)$ evaluates it without division. The two continuations contain the contact solution at their common endpoint.

For $u>0$ the two endpoint voltages equal 1 and the central voltage is positive and strictly convex. It therefore falls below 1 between transverse crossings. Strict convexity on both adjoining exterior intervals of length $1/1024$ keeps them above 1. [Interval subdivision](../../research/chua_word_prediction/enclose.py) checks the remaining paths, all extrema and all zero crossings. Disjoint outward hits and their inversions prove primitivity and asymmetry. Both continuations satisfy $0<D<1$ and $|q|<1$.

## Counting the reversals

At $u=0$ all shooting unknowns have zero first derivative in $u$. Indeed $(B-C)X=0$, $\dot x=0$, so both added residuals have zero partial derivative, and the replacement in the matching equations acts on the contact state as

$$
e^{-uC/2}e^{uB}e^{-uC/2}X
=\left(I+u(B-C)+u^2(B-C)^2/2\right)X+O(u^3)=X+O(u^3).
$$

For the divided residual this uses $[B(B-C)X]_1/2=0$. Thus at second order the original matching equations vary only along their β solution. Differentiating the entry condition twice gives $\beta''(0)=-\ddot x(h)/(4\partial_\beta x(h))$. In the variational product the change of generator is $(h_1-h_0)e_1e_1^T$. Rebasing $M$ at contact gives

$$
q'(0)=(h_1-h_0)\frac{(1+D)M_{11}-\tau D}{(1+D)^2}\approx-0.02540022 .
$$

Hence on the left $q-q_*=-c\sqrt{\beta_*-\beta}+O(\beta_*-\beta)$ with $c=-q'(0)\sqrt{-2/\beta''(0)}\approx0.522391$.

[Second derivatives](../../research/chua_grazing_example/curvature.py) throughout the inserted arc satisfy $-0.00473<\beta''(u)<-0.00472$ and $1.4625\cdot10^{26}<q''(u)<1.4626\cdot10^{26}$. Thus β decreases strictly for $u>0$ and $q$ has one minimum. Samples at $u=0,1.5\cdot10^{-28},6\cdot10^{-28}$ lie above, below and above the target. Taylor's theorem bounds the two roots using the interval quadratic coefficients. The right branch crosses the target once by its derivative bound. By the same argument every level strictly between the minimum and $q_*$ has exactly three solutions on this arc.

## Replay

Run from the root with assertions enabled and [solver dependencies](../../research/chua_word_prediction/requirements.txt). The saved output used Python 3.12 and python-flint 0.9.0.

```sh
python research/chua_grazing_example/grazing.py >/tmp/contact36.json
cmp /tmp/contact36.json results/chua-grazing-example/certificate.json
```

For each system $F$ the check is $\|CF(p)\|_\infty/r+\rho<1$ with $\rho=\|I-CF'(p+[-r,r]^n)\|_\infty$ and a fixed approximate inverse $C$. On the inserted arc the residual bound uses its value at zero plus the uniform partial derivative bound times the duration. This proves contraction in each cube. Refined samples use the residual divided by $1-\rho$ after preconditioning. For second derivatives, expand the solution as $W+sv+s^2w$ at duration $u+s$. Solve the same interval Jacobian twice to cancel the linear and quadratic residuals. Block triangular matrix exponentials give the three Taylor coefficients. These checks use outward-rounded balls and analytic deductions.
