# Reading bits from the relative motion of the strands

In the [growth construction](EXPONENTIAL.md) many cycles have the same number of turns, the same voltage word, and even the same winding number around the same type of companion. To distinguish them, compare two strands separated by $k$ iterations of the block map. The number of reversals in their scalar order can be made to measure **the sum of the bits in a moving window**. Moving this window one block at a time recovers the bits, starting at the end of the string.

This is the discrete part of the proof. [Realizing the codes](FOLD.md) and [reading the numbers from the knot](LIFTS.md) are separate steps. In particular no floating point simulation is required to check the identity here.

## The code

Use $C$ for zero, $R$ for a negative value, $L$ for a positive value. These describe the quadratic model of the **whole block return**, distinct from the $L,R$ of the outward voltage crossings. Compare two positions by their cyclic shifts. Use $R<C<L$ at the first mismatch, reversing that comparison after an odd number of shared $R$ letters. For $x\mapsto x^2+a$ this follows by monotonicity on each side of zero. No two different positions can tie because $C$ occurs only once.

Choose $h\ge1$, put $G=6h$, and write an arbitrary string $e_0,\ldots,e_{m-1}$ of $m\ge1$ bits. Extend the bits by zeros for indices $\ge m$. The two six-letter blocks are

$$
U_0=\mathtt{RLRLRL},\qquad U_1=\mathtt{RLLRLL}.
$$

Place one zero block at the front and $h+1$ at the back. The resulting word and the lengths of its neighboring runs are

$$
W=U_0\,U_{e_0}\cdots U_{e_{m-1}}\,U_0^{h+1},\qquad
M=6(m+h+2),
$$
$$
T=3M+G+1,\qquad H=8M+G+\delta,\qquad 0\le\delta\le71.
$$

Use the cyclic code of length $d$

$$
\boxed{S=C\,R\,L^G\,R^H\,W\,R^T},
\qquad d=12M+3G+3+\delta .
$$

For fixed $h$ this covers every integer $d\ge72(h+3)+3G+3$. Take $m=\lfloor(d-3G-3)/72\rfloor-h-2$ and let $\delta$ be the remainder in that division. Both negative runs are long. In particular $5T-d=3M+2G+2-\delta>0$. Outside the initial $L^G$ all positive runs have length at most two. The shift starting at position 1 is the smallest, since $R$ reverses order and the run $L^G$ is uniquely longest.

## The identity

Write $i\prec j$ when the shift at $i$ is smaller. All positions are read modulo $d$, beginning at $C$ at position zero. For $0<k<d$ let $D(k)$ count the indices $i$ for which the order of $i,i+k$ reverses on passing to $i+1,i+k+1$. The order returns to its starting value, so $D(k)$ is even. Also $D(k)=D(d-k)$. Put $w_k=D(k)/2$.

For $b=0,\ldots,m$ define the reading positions and lags

$$
z=6(b+1),\qquad k_b=H+G+z .
$$

The interval of length $G$ starting at offset $z$ in $W$ consists of $h$ whole blocks. Its bit sum is $s_b=\sum_{i=b}^{b+h-1}e_i$. Then

$$
\boxed{D(k_b)=d-2G+\mathbf1_{\{H\text{ even}\}}
-4\sum_{i=0}^{m-1}e_i+2s_b.}
$$

In particular, $s_m=0$. Even if the measured numbers are $v_k=\epsilon w_k+t$ with an unknown common sign $\epsilon=\pm1$ and an unknown common shift $t$, one recovers

$$
s_b=|v_{k_b}-v_{k_m}|,\qquad
e_b=s_b-s_{b+1}+e_{b+h}\quad (b=m-1,\ldots,0).
$$

Thus neither a uniform change of framing nor a reflection loses any bit. Reversing the direction of indexing replaces $k$ by $d-k$ and leaves the counts unchanged.

## Proof by counting the paired positions

Let $A=CRL^G$ and $P=L^G$ within $A$. Call the two displayed runs $R^H,R^T$ the gaps. Use zero-based indices throughout. The start of $W$ is $u=H+G+2$. For a given $b$, write $k=k_b=u-2+z$, so $6\le z\le M-G-6$.

- $A+k$ lands in $W$ at offsets $z-2$ through $z+G-1$. The part $P+k$ starts at $z$.
- $A-k$ and $W+k$ both lie in the interior of the $H$ gap. Their start positions are respectively $M+T+2-z$ and $u-2+z-M-T$, and their final positions are obtained by adding $G+1$ and $M-1$.
- $W-k$ runs from $2-z$ to $M+1-z$, crossing the origin. Its part outside $A$ lies in the tail of the $T$ gap and the beginning of the $H$ gap.

All three assertions follow by substitution of $H,M,T$. Thus only $A+k$ pairs two positions outside the gaps. In total $d-(G+2)-2M$ pairs have both positions in gaps. Each reverses because both letters are $R$.

For an offset $y$ in $W$, put $B_y=0$ if two consecutive $L$ letters start there, and $B_y=1$ otherwise. We count the remaining pairs as follows.

### Pairs between W and a gap

The contribution is exactly $B_y$. An $R$ in $W$ always reverses against another $R$. For an $L$ against an $R$, reversal means the suffix **after** the $L$ is smaller than the suffix after the $R$. At $LL$ in $W$ this fails since the gap suffix begins with $R$ or $C$. At $LRL$ in $W$ it holds, since $RL$ is smaller than $RR$ and also smaller than $C$. Here no partner is the last $R$ of the $H$ gap, by the ranges above.

Only the very last $L$ of $W$ needs an extra comparison. Its suffix begins with $R^T C$. Its partners are in the $H$ gap at positions $M+1-z$ and $u-3+z-T$. After the first partner the run of $R$ letters, including the first letter of $W$, exceeds $T$. Since $T$ is odd, the $C$ after the common run makes the suffix of our $L$ smaller. After the second partner the run, again including the first letter of $W$, has even length $T+3-z<T$. Our suffix still has $R$ when that run reaches $L$, so again the order reverses.

Each $W$ offset has two incident pairs, except that the offsets hit by $A+k$ each have just one gap partner. The contribution from all $W$ and gap pairs is

$$
2\sum_{y=0}^{M-1} B_y - \sum_{y=z-2}^{z+G-1} B_y .
$$

### Pairs between A and W

The $C$ is paired with the penultimate letter of a block. This is either $R$ or the first $L$ of $LL$. Its contribution is $B_{z-2}$ since the successor of $C$ is the least position. The $R$ immediately after $C$ is paired with a final $L$ of a block and reverses, contributing $1=B_{z-1}$.

The run $P$ gives no reversals. Comparing two $L$ letters always preserves order. When $P$ meets an $R$ in $W$, that $R$ has a successor beginning with at most two $L$ letters. If at least three $L$ letters remain after the current letter of $P$, its successor is larger. With two remaining, the partner is the third-to-last letter of the block, either $L$ or an $R$ followed by $LLR$. In the latter case the successor on the $P$ side begins with $LLR^H$, and the other begins with $LLRL$, giving the larger successor on the $P$ side by the order reversal at the shared $R$. With one remaining, a negative partner must be followed by $LRL$, while the $P$ successor begins with $LRR$ and is larger. With none remaining the partner is the final $L$ of a block.

### Pairs between A and a gap

The initial $C,R$ each reverse against a position in the $H$ gap. For $P$ only its last $L$ can reverse. Its partner sits at $M+T+G+3-z$. The partner's suffix has a run of $H-M-T-1+z$ letters $R$, including the first letter of $W$. This length is less than $H$ and has the parity of $H$. At the mismatch the suffix of the last $L$ still has $R$ against the other suffix's $L$, so it is smaller precisely when $H$ is even.

### Summation

Adding the last two contributions leaves

$$
D(k)=d-(G+2)-2M+2\sum_{y=0}^{M-1} B_y
-\sum_{y=z}^{z+G-1}B_y+2+\mathbf1_{\{H\text{ even}\}}.
$$

A zero block has no $LL$ pairs and a one block has two. No such pair crosses a block boundary. Thus the full $B$ sum is $M-2\sum e_i$, and the window sum is $G-2s_b$. Substitution proves the identity.

## Example and checks

Take $h=2$, $\delta=1$ and the five bits `10110`. This gives $d=688$.

| Lag $k_b$ | $D(k_b)$ | $w_{k_b}$ | Difference from the final $w$ |
|---:|---:|---:|---:|
| 463 | 654 | 327 | 1 |
| 469 | 654 | 327 | 1 |
| 475 | 656 | 328 | 2 |
| 481 | 654 | 327 | 1 |
| 487 | 652 | 326 | 0 |
| 493 | 652 | 326 | 0 |

Subtract consecutive differences from right to left, adding back the bit two places to the right. This gives `10110` again.

From the repository root with Python 3.12 run

~~~sh
python research/chua_growth/codes.py 10110 --h 2 --padding 1
python research/chua_growth/codes_test.py
~~~

The [reader](../../research/chua_growth/codes.py) computes $D(k)$ by one backward sweep for each lag, independently of the formula. Position zero starts with $C$ and its partner with another letter, so the comparison at the end of the sweep is known before it starts. At a shared letter the previous comparison follows by preserving or reversing order. At a mismatch the two letters determine it directly.

The [tests](../../research/chua_growth/codes_test.py) also sort whole cyclic shifts independently, exercise all 72 padding values, and check all five-bit strings for three window lengths and four paddings under a shared shift and sign reversal. These small examples illustrate the discrete identity. They give no finite threshold on the length of the saddle passage needed for a physical realization.
