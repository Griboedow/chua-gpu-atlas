# A continuous attracting branch up to the multiplier fold

The [four partial predictions](APPROACH.md) and their starting marker belong to one continuous branch. Along it β increases from about 14.540745675 to 14.554606941 and the displacement fraction $a$ increases from zero to $a_* \simeq 0.43725085136402135$. The orbit remains primitive and attracting, with 14 voltage maxima. At the maximum the multiplier constraint turns back. Consequently this marker cannot be followed as a continuous function of increasing $a$ all the way to 1 from this starting point. Other markers or other routes through parameter space may exist.

This calculation uses a product of two-dimensional return derivatives. The [other verification](BRANCH.md) propagates a single variation in separate eigenmodes and checks 458 intervals. They share the flight and fold checks.

## The equations

Keep the original [multiple shooting equations](../../docs/chua-layer-forecast.md#the-rule) for a directly closing orbit. Let $y$ collect the 20 flight triples and $a$. Use $\beta$ as the independent parameter. On a flight with matrix $A$, equilibrium $c$, duration $T$ and next state $V$, write $E=\exp(AT)$ and $f=A(V-c)$. Delete the first coordinate by the projection $\pi(x,y,z)=(y,z)$. The transverse linear map at a solution is

$$
P = \pi\left(I-f e_1^T/f_1\right) E \pi^T .
$$

Away from a solution this expression uses the next shooting state $V$. At closure the matrices are exactly the first-exit differentials. Append the equation $\operatorname{tr}(P_{20}\cdots P_1)-\lambda-D/\lambda=0$ with $\lambda=-1/2$ and $D=\exp(\sum T_i\operatorname{tr} A_i)$. The determinant of the full transverse product is $D$ because the flow multiplier is one. Checking $0<D<1/2$ proves that the other multiplier also lies inside the unit circle.

## Uniform enclosures

Write the system as $G(y,\beta)=0$. Use a numerical center $(y_0,\beta_0)$, direction $v$ and frozen approximate inverse $C$. For $|t|\le h$ set

$$
\beta=\beta_0+t,\qquad y=y_0+tv+hw,\qquad |w_i|\le R_i .
$$

Let $W$ denote the box for $w$. Enclose $E_0=I-CG_y$ on this tube and $d=CG'(v,1)$ along its center line. By integration the residual of the center line, divided by $h$ and preconditioned, lies in $CG(y_0,\beta_0)/h+[-1,1]d$. For every coordinate check

$$
|(CG(y_0,\beta_0))_i|/h + \sup |(E_0 W+d)_i| < 0.91 R_i.
$$

Here the symmetric box $E_0W$ permits either sign for $d$. This proves contraction in the weighted maximum norm, uniformly over the segment. For the slope, enclose $d$ again over the full tube, obtaining $d_1$. The difference $u=y'-v$ solves $u=E_0u-d_1$. A separate box inclusion for this equation bounds the last component and proves $a'(\beta)>10^{-8}$ on all 230 segments. The [flight checks](flight_bounds.py) cover each tube.

To reduce cancellation, enclose the changes in the first 60 Jacobian rows via directional derivatives along $(v,1)$ and $(W,0)$ and apply $C$ before multiplying by the common parameter increment. For the center line only the first direction is needed. The last row uses the interval derivative of the transverse product directly. The block exponential with blocks indexed by $1, da, d\beta, da^2, da\,d\beta, d\beta^2$ supplies all required second partials of the flight matrices. Multiplication in this basis is polynomial multiplication through total degree two.

## Joining the segments

At each internal boundary, a separate point contraction at the common dyadic β gives a small box strictly inside both adjacent tubes. This identifies the roots by uniqueness. The checks at the starting marker and the four partial fractions use the full independent enclosures from the multiplier solver and require strict containment in the corresponding tube. At the last endpoint the [local inverse chart](APPROACH.md#a-local-inverse-with-explicit-bounds) also gives a solution. On the convex hull of its enclosure and the endpoint box, the norm of the preconditioned Jacobian defect is less than one. The two solutions therefore coincide. The local inverse proof covers the remaining distance and the change of sign at the fold.

## Reproduction

After preparing the [stress-test seeds](APPROACH.md#reproduction), run

```sh
python continuation.py /tmp/challenge.json --jobs 4
```

The [program](continuation.py) recomputes all tube checks and the fold enclosure. The [recorded result](../../results/chua-layer-forecast/continuation.json) lists the attached markers and stores the first and last dyadic β values as hexadecimal floats.
