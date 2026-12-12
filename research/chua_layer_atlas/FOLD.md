# A certified fold of the multiplier marker

For `word14_23` let the circuit parameters follow
$p(a)=(9,-8/7,-5/7)+a(0.006,-0.00035,0.00027)$.
The signed multiplier $-1/2$ occurs on a local curve with a strict
nondegenerate maximum of $a$ at

$$
\begin{aligned}
a_* &= 0.437250851364021347326010503854791506937 \pm 1.74\cdot10^{-40},\\
\beta_* &= 14.554606941008952738810197079678318420266740324274562540
\pm 2.96\cdot10^{-55}.
\end{aligned}
$$

There are locally two marked solutions for $a$ sufficiently close below
$a_*$ and none just above it. The periodic orbit at the turning point is
attracting. The fold concerns the projection of the multiplier constraint
onto $a$. It gives no global exclusion of other roots on the target slice.

The [path certificate](BRANCH.md) connects this stationary point to the original starting orbit. The [inverse estimate](APPROACH.md) bounds both nearby solutions.

To reproduce, run `python challenge.py seeds > /tmp/challenge.json` after
building the seed generator. From the same directory run

```sh
python - <<'PY'
import json
from challenge import turn
with open('/tmp/challenge.json') as f:
    row = next(r for r in json.load(f) if r['id'] == 'word14_23')
print(json.dumps(turn(row)['fold'], indent=2))
PY
```

## Verification

Write $G(y,\beta)=0$ for the multiple shooting and multiplier equations,
where $y$ contains all entry coordinates, flight times and $a$.
For a small $\beta$ interval $B$, `fold.certify_fold` constructs a
single preconditioner $C$ and a box $Y$ around $y_0$ of radius $r$.
With $J=G_y$ it checks

$$
\|C G(y_0,B)\|_\infty/r + \|I-CJ(Y,B)\|_\infty < 2.27\cdot10^{-10}.
$$

The uniform contraction and invertibility give a unique smooth graph
$y(\beta)$ inside the box. Interval flight checks enforce first hits,
transversality, primitive closure and 14 maxima. The companion multiplier
has modulus less than one throughout the graph.

For $v=y'=-J^{-1}G_\beta$, compute
$y''=-2J^{-1}[h^2]G(y+hv,\beta+h)$.
If $A(h)t(h)=B_0+hB_1+h^2B_2+O(h^3)$, exponentiate the upper triangular
block matrix with first row $(B_0,B_1,B_2)$, second row $(0,B_0,B_1)$
and third row $(0,0,B_0)$. Its first block row gives the exact
coefficients through degree two, enclosed with Arb. This follows by
multiplication of matrix polynomials modulo $h^3$.

The $a$ component of $y''$ lies in
$-38021.723730998074112\pm1.64\cdot10^{-16}$ throughout $B$.
Two tighter Krawczyk boxes strictly inside $Y$ certify $a'>0$ on
the left and $a'<0$ on the right. Thus the same graph contains exactly
one stationary point and the projection has a quadratic fold.
