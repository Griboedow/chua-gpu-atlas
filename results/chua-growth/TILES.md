# More knots per period by reading every letter

[Overview](EXPONENTIAL.md) · [Two-symbol construction](MARKER.md) · [Accumulation in parameter space](LIMITS.md)

Keep the same marker and read its response **at every data position**. This gives a larger family of distinguishable knots, while the length of a positive run in the data still never exceeds two. For example, 15 data letters now give 75 distinguishable choices. The two-symbol construction gives 28.

For any fixed admissible prefix, the family below gives at least
$$
2^{(\log_2 \lambda)d/4-O(1)}
$$
knot types for every sufficiently large block period $d$, where $\lambda=1.45325150\ldots$ is specified below. The coefficient of $d$ is about $0.13482$. This is a lower bound. The [physical realization](FOLD.md) still requires a sufficiently long fixed passage, and the [parameter separation](LIMITS.md) requires sufficiently many common initial letters.

[Counting all distinct outputs](CAPACITY.md) improves this bound further and gives a program for selecting a reading by rank.

## Tiles and their readings

Use the [marker construction](MARKER.md) with
$$
P=A\,(RL)(RL)(RLL)(RL)\,\text{data}\,(RL),\qquad
p=|P|,\quad u=2p+1 .
$$
Here $A=CRL^G R^H$, or its allowed extension by a fixed initial segment. The full code is $P R^{p+1}LL R^{u+1+\delta}$, with $0\le\delta\le3$ and $d=4p+5+\delta$. The data length $l=p-|A|-11$ is known from $d$.

Count positions from zero at $C$. For each data position $i$, take $i_0$ of the same parity among $|A|+2$ and $|A|+7$. Read
$$
f_i=|\ell_{u-i}-\ell_{u-i_0}|.
$$
The following tiles can be concatenated freely, and the readings concatenate in the same order.

| Tile | Length $a$ | Readings |
|---|---:|---|
| $RL$ | $2$ | $00$ |
| $RLL$ | $3$ | $101$ |
| $RLL\,(RRL)^j\,(RRLL)^k\,RRL$ | $6+3j+4k$ | $1^{a-2}01$ |

Here $j\ge0$ and $k\in\{0,1,2\}$. In the third row, $a$ determines $k$ modulo three, hence determines both indices. To decode, read up to the first zero and include one more digit. This recovers the first tile by its length. Repeat. For instance, $00\,111101\,101$ recovers lengths $2,6,3$. Thus two different lists of lengths at the same $d$ have different readings. By the [linking formula](LIFTS.md) they have different knot types.

## Why the readings work

Let $D_i=D(u-i)$ count reversals of the [signed shift order](CODES.md#the-code). We show $D_i-D_{i_0}=2f_i$ with the table above. The only new feature relative to [the marker proof](MARKER.md#counting-reversals) is that the marker can meet any letter, including the inside of a double run.

In the comparisons of $P$ with $P+(u-i)$, take as a baseline the comparisons with an indefinitely long negative run. For each nonfinal position in $P$ its order relative to that run is decided by the first following $L$ (or immediately by $C$). For the final $L$ use its actual contribution, with more than $p+1$ following negatives on the partner side. In particular this baseline is independent of $i$.

All other contributions depend at most on the parity of $i$, as in the marker proof. Indeed $P-(u-i)$ lies in the final negative gap. Its last position still has $p+1-i$ following negatives before $C$, fewer than $p+1$. Every comparison up to the final $L$ is settled by this $L$ at latest. For the marker against its forward translate, the two runs after the second $L$ have lengths $T$ and $T-(u-i)$ with $T=u+1+\delta$. The shorter length again has fixed parity when $i$ does. The number of remaining negative-negative pairs is fixed.

### The local change

Let $r$ be the number of consecutive $R$ immediately **before** $i$. Let $q$ be $+1$ or $-1$ according as the number of consecutive $R$ starting **at** $i+2$ is even or odd, counting a run of length zero as even. The trailer $RL$ ensures we see a positive letter by the end of $P$. The sign of comparison at $i+2$ is $q$ in both calculations. A positive sign means the shift in $P$ is larger.

Write $x,z$ for comparison signs at $i,i+1$. Work backwards from $q$ to obtain $z$, then $x$.

- Against the baseline $R$, an $L$ gives $+1$ and an $R$ negates the next sign.
- Against the marker $L$, an $R$ gives $-1$ and an $L$ preserves the next sign.

The preceding $L$ at $i-r-1$ has positive comparison sign in both calculations, and each of the $r$ intervening negative pairs reverses. Earlier signs therefore agree. Later signs agree from $i+2$ through the final $L$. The part of the reversal count that can change is
$$
F(x,z)=\mathbf1_{\{(-1)^r x<0\}}+\mathbf1_{\{xz<0\}}+\mathbf1_{\{zq<0\}} .
$$

Substitution gives the difference in $F$ from baseline to marker. There are no triples of $R$ in the data.

| Letters at $i,i+1$ | Condition for change $-2$ | All other cases |
|---|---|---:|
| $RR$ | Never, since $r=0$, $q=+1$ | $0$ |
| $RL$ | $q=-1$ | $0$ |
| $LR$ | $r$ odd | $0$ |
| $LL$ | $r$ odd and $q=-1$ | $0$ |

Both reference positions give $-2$ since their $RL$ is followed by a single $R$ and then $L$. Thus the condition in the middle column means $f_i=0$. Otherwise $f_i=1$.

For clarity, group each short negative run with the following positive run. Applying the last table at each of its letters gives

| Group | Next group starts with $RL$ | Next group starts with $RR$ |
|---|---|---|
| $RL$ | $00$ | $10$ |
| $RLL$ | $101$ | $111$ |
| $RRL$ | $101$ | $111$ |
| $RRLL$ | $1111$ | $1111$ |

Each tile and the trailer start with $RL$. In the long tile every group except the last is followed by $RR$, so those groups give only ones. The last $RRL$ gives $101$. This proves the claimed readings.

## Counting the choices

The lengths in the third row split into the three progressions starting at $6,10,14$ with step three. Hence the generating function of a single tile is
$$
B(x)=x^2+\frac{x^3+x^{10}+x^{14}}{1-x^3}.
$$
The generating function for lists of tiles, including the empty list, is $1/(1-B(x))$. Let $\lambda>1$ be defined by $B(1/\lambda)=1$. This root exists and is unique by strict increase of $B$ on $(0,1)$. The rational function for lists has a simple pole at $1/\lambda$ and no other pole of equal or smaller modulus. Indeed $|B(z)|\le B(|z|)$, and equality with $B(z)=1$ on that circle forces both $z^2$ and $z^3$ to be positive real. By partial fractions the number of lists of total length $l$ is asymptotic to
$$
\frac{\lambda}{B'(1/\lambda)}\,\lambda^l .
$$
Using $l=d/4-O(1)$ gives the stated bound. With the outward budget $Q$ and fixed passage length $n$, taking $d=\lfloor Q/(4n)\rfloor$ gives coefficient $(\log_2\lambda)/(16n)$ in front of $Q$. The same substitution works in the [local accumulation argument](LIMITS.md#passing-to-infinitely-many-choices) since the additional initial segment there is fixed before $d$ grows.

## Check the calculation

~~~sh
python research/chua_growth/test_tiles.py
~~~

The [test](../../research/chua_growth/test_tiles.py) counts reversals directly for every list of total length through 15, with all four paddings. It also checks all triples of the four short groups, long tiles and longer initial segments. These are checks of the code, independent of the physical rescaling threshold.
