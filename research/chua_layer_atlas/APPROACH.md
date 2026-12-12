# How far can a multiplier marker move?

An attracting branch can admit two nearby settings of β with the chosen return multiplier, then one, then none. Near a [fold](FOLD.md) a very small change in the diode slopes can have a large effect on β. Two different calculations below address this difficulty.

## Predicting on the approach to a fold

Use the example `word14_23` with signed multiplier $-1/2$ and let $a$ be a fraction of the displacement,

$$
(\alpha,m_0,m_1)=(9,-8/7,-5/7)+a(0.006,-0.00035,0.00027),\qquad \gamma=0.
$$

A floating-point Taylor calculation halves the step on failure and tries doubling it on success. A trial requires residual below $10^{-10}$ and last term below $10^{-11}$. When the trial reaches the requested fraction, we discard the endpoint. We advance through 15/16 of that step, refine there and make a final order-16 prediction at 120 decimal digits of working precision. Only the subsequent interval checks solve at the target. Step selection and a small final term alone give no accuracy guarantee.

| Fraction $a$ | Predicted β, first digits | Absolute error bound for the full decimal prediction |
|---|---|---|
| 0.4 | 14.55243451044756298… | $1.10\times10^{-39}$ |
| 0.435 | 14.55421616110470356… | $1.96\times10^{-39}$ |
| 0.437 | 14.55448686730540615… | $4.86\times10^{-39}$ |
| 0.43725 | 14.55460023133610989… | $5.74\times10^{-42}$ |

The [full predictions and independent checks](../../results/chua-layer-forecast/approach.json) give attracting cycles with 14 peaks and four upward returns at all four printed settings. Subtract the full decimal prediction from the stored marker interval to check each bound. Each is an endpoint check at a partial displacement. A separate [continuation proof](BRANCH.md) places the four exact markers on the branch that starts at $a=0$ and reaches its first maximum near $a=0.43725085$. This branch cannot be followed with increasing $a$ to $a=1$. The argument leaves other branches at the target unrestricted.

## A local inverse with explicit bounds

The [inverse calculation](../../results/chua-layer-forecast/fold-inverse.json) gives a different prediction close to the stationary point $a_* \simeq 0.43725085136402134733$, $\beta_*\simeq14.55460694100895273881$. On the certified local graph, for $0<|t|=|\beta-\beta_*|\le10^{-12}$,

$$
18700\,t^2 < a_* - a(\beta) <19300\,t^2,\qquad
\frac{a'(\beta)}{t}<0 .
$$

Consequently **every** $0<d=a_*-a\le1.87\times10^{-20}$ gives exactly two solutions in this chart, one on each side, with

$$
\sqrt{d/19300}<|\beta-\beta_*|<\sqrt{d/18700}.
$$

For example, reducing the distance $d$ by a factor of 100 shrinks both predicted distance bounds by a factor of ten. Both branches attract throughout. There is one marked solution in the chart at $a_*$ and none above. Other charts may contain additional roots. The four tests in the table are farther from the fold and do not use this local bound.

### Interval argument

Write $G(y,\beta)=0$ for the [flight and multiplier equations](../../docs/chua-layer-forecast.md#the-rule) with $y$ containing the switching coordinates, flight times and $a$. Use the reported fold location as an approximate seed. The same uniform contraction test as in the [fold proof](FOLD.md) encloses a graph on a small β interval. Separate endpoint contractions strictly inside its box enclose opposite signs of the derivative of $a$. Take a stationary point therein and write $v=y'(\beta_*)$, so $v_a=0$. All calculations below enclose the uncertainty of the stationary point and of $v$.

Seek $y(\beta_*+t)=y_*+t v+t^2 z$ with $\|z\|_\infty\le21000$. Enclose the entire tube in a rectangular box. Write $J=G_y$, take a fixed approximate inverse $C$, and bound $q=\|I-CJ\|_\infty$ on this box. Let $Q(u)=D^2G[u,u]/2$ and $U=(v,1)$. The [block exponentials](FOLD.md#verification) enclose these quadratic terms. Constant and linear residuals vanish at the true stationary point. Taylor's integral remainder and the mean value bound in $z$ give the contraction test

$$
\|C Q(U)\|_\infty/21000+q < 0.939 .
$$

For $t\ne0$ this checks the map $z\mapsto z-CG(y_*+tv+t^2z,\beta_*+t)/t^2$ without dividing intervals by zero. The enclosure $Z=-C Q(U)+(I-CJ)[-21000,21000]^n$ gives $-19300<z_a<-18700$. The same derivative bound implies uniqueness of the solution at each β throughout the enclosing box. Flight checks prove first exits, primitivity and 14 peaks. The determinant bound places the companion multiplier strictly inside the unit circle.

For monotonicity put $L=(tz,0)$ and $w=(y'(\beta_*+t)-v)/t$. Subtract the differentiated equations at the two points and integrate along their chord. The result is $Jw$ equal to the negative average of

$$
D^2G[U,U+L]=2Q(U)+Q(U+L/2)-Q(U-L/2).
$$

If $D$ encloses this negative average multiplied by $C$, then $\|w\|_\infty\le\|D\|_\infty/(1-q)$. Substitution into $w\in D+(I-CJ)w$ gives $w_a<0$ throughout, proving the slope sign and the inverse count.

## Reproduction

From this directory follow the [setup instructions](../../results/chua-layer-forecast/README.md#start-with-integer-input-only), then run

```sh
python challenge.py seeds --jobs 3 >/tmp/challenge.json
python approach.py /tmp/challenge.json
python fold_inverse.py /tmp/challenge.json
```

The [adaptive predictor](approach.py) also accepts `--id`, `--direction` and `--fractions` for other base markers and shifts. The [inverse proof](fold_inverse.py) uses a seed and bounds specific to this fold.
