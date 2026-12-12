# Reading each symbol with two linking numbers

[Overview](EXPONENTIAL.md) · [Why the integers are knot invariants](LIFTS.md) · [Where the windows accumulate](LIMITS.md)

The [moving sum construction](CODES.md) has a particularly simple decoder that reads all its lags in advance. Here is a higher rate code. It reads lags adaptively and allows a freely specified initial segment. This will give local predictions on the parameter line.

[A larger set of symbols](TILES.md) raises the information rate to more than 0.134 bits per block return. The two-symbol case here suffices for the dimension and growth results.

## The construction

Fix $G\ge300$, $H\ge100$. Start with $A=CRL^G R^H$. Write

$$
P=A\,W,\qquad
W=(RL)(RL)(RLL)(RL)\,U_1\cdots U_m\,(RL),
\qquad U_i\in\{RL,RLL\}.
$$

The symbols $RL$ and $RLL$ carry 0 and 1, respectively. Parentheses are for readability. The four leading symbols and one final symbol are fixed. Set

$$
p=|P|,\quad S=p+1,\quad u=p+S,\quad
T=u+1+\delta,\quad 0\le\delta\le3.
$$
$$
\boxed{P\,R^S\,LL\,R^T},\qquad d=4p+5+\delta .
$$

Position zero is $C$. Position $u$ is the first of the isolated pair $LL$ in the long negative runs. For any symbol starting at position $i$ in the data, read the lag $k=u-i$. Use a reference symbol starting at position $j$ of the **same parity** as $i$. Use offset 2 or 7 from the start of $W$. Both are known zeros. With the linking numbers in the cyclic cover,
$$
\boxed{|\ell_{u-i}-\ell_{u-j}|=\begin{cases}
0&\text{for }RL,\\
1&\text{for }RLL.
\end{cases}}
$$

Start at offset 9 and advance by two or three according to each recovered bit. Stop at offset $|W|-2$. The period $d$ determines $p$ and thus $|W|$ for the known prefix. The same test applies if $A$ has an extra fixed finite string inserted before its final $R^H$, provided it obeys the run bounds in use and the initial $L^G$ stays uniquely longest.

## Counting reversals

Use the [signed shift order](CODES.md#the-code). Let $D(k)$ count the reversals. In pairs $(r,r+k)$ involving $P$ there are only two encounters with the marker, at $r=i,i+1$. Indeed the translate $P+k$ starts strictly after $P$ and straddles the marker, while $P-k$ starts at $2+T+i$ and lies entirely in the final negative gap. The translate of the marker by $+k$ also lies in that gap. All remaining pairs are two negative letters, which always reverse. The number of these pairs is independent of $i$.

First count the pairs of a letter of $P$ with a negative letter. Away from the marker the following rule gives the contribution.

- $R$ contributes one. $C$ contributes one since the next position is the least shift.
- A nonfinal $L$ in a run of positives contributes zero if the partner's successor is negative. The last $L$ before a run of $q$ negatives contributes according to parity alone when the partner has more than $q$ following negatives. Compare the two suffixes starting with $R^q$ and reverse the comparison $q$ times. This covers the initial segment before $W$ since the partner in the forward translate reaches the marker only at $i$, and in the backward translate reaches $C$ still later.
- Within $W$, except at the last letter, the last $L$ of a run has successor starting with $RL$. It contributes one against a partner followed by at least two negatives. At $i-1$ the partner is immediately followed by $LL$, which also gives one. At $i-2$ the symbol is either $R$ or the first $L$ of $LL$, so even with only one following negative the count is unchanged.
- At $p-1$ the suffix has $S$ negatives before the marker. In the forward translate its partner has $T-p+2+i$ negatives before $C$, more than $S$. In the backward translate it has $S-i$ before $C$, fewer than $S$. These counts therefore depend at most on the parity of $i$.

The marker against its own forward translate contributes a quantity depending at most on parity. Its first $L$ has a positive successor against a negative one. The second has $T$ following negatives against $T-k$ before $C$.

Finally take as a baseline the ordinary negative-partner contributions in $P+k$ even at $i,i+1$. For $RL$ their sum would be two. Against $LL$ it becomes zero. In fact the first $L$ of the marker is followed by $LR^T$, which is greater in the shift order than the suffix beginning $LRL$ after the $R$ of the data. Two positives always preserve order. For $RLL$ the baseline sum would be one and the actual sum is one. The suffix beginning $LL$ after the data's $R$ is greater than the marker's $LR^T$, so the pair reverses. Thus $D(k)$ increases by exactly two between a reference and a one of the same parity. The [lift formula](LIFTS.md) proves the stated test.

## How many strings fit?

At fixed $p$ the available data length in letters is $l=p-|A|-11$. The number of compositions into twos and threes satisfies

$$
f_0=1,\quad f_j=0\ (j<0),\qquad f_l=f_{l-2}+f_{l-3}\ (l>0).
$$

For the real root $\theta>1$ of $\theta^3=\theta+1$, this is $\Theta(\theta^l)$. Indeed $f_l/\theta^l$ is a convex combination of the two prior ratios at offsets 2 and 3. Start with the positive ratios at $2,3,4$. Thus at fixed prefix every sufficiently large $d$ carries at least
$$
2^{(\log_2\theta)d/4-O(1)}
$$
different knots. For physical realization apply [the fold proof](FOLD.md) and for separation choose a sufficiently long fixed guard $H$ as in [the parameter estimates](LIMITS.md). The bound on a positive run in $W$ is two.

## Example

For $G=300,H=100,\delta=1$ the string `10110` has $d=1710$. The reference lags 449 and 444 both give $D/2=550$. The data lags 442, 439, 437, 434 and 431 give 551, 550, 551, 551 and 550. This tests the discrete identity without a choice of physical $n$ or a minimum $H$ for the quantitative separation estimate.

```sh
python research/chua_growth/marker.py 10110 --padding 1 --G 300 --H 100
python research/chua_growth/test_marker.py
```
