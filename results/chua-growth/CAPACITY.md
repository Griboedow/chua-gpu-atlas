# How many messages can the linking numbers distinguish?

[Growth theorem](EXPONENTIAL.md) · [Reading two symbols](MARKER.md) · [Local comparison rule](TILES.md) · [Program](../../research/chua_growth/capacity.py)

With 15 freely chosen letters there are **1,388 distinct readings**. Each reading gives a different knot in the construction. Many different inputs can give the same reading. Counting them once gives a lower bound on the number of knot types, with no assumption that the invariant is complete.

The resulting physical construction gives at least $2^{0.19d-O(1)}$ knot types at **every sufficiently large block period** $d$ for each sufficiently large fixed return length $n$. The exponential coefficient here is per block, so the coefficient per outward mark is $0.19/(4n)$.

## The instrument

Use the [same two-letter marker](MARKER.md) and take
$$
P=A\,(RL)(RL)(RLL)(RL)\,(RL)\,Z\,(RL)
$$
where $Z$ is a string of $l$ letters $L,R$. The extra $RL$ before $Z$ fixes the calibration at offset 7 even if $Z$ starts with a long negative run. Keep both reference offsets 2 and 7. As in the [variable-length code](TILES.md), read the absolute linking difference with the appropriate reference for every position $i$ inside $Z$. Use **only these $l$ bits** as the message.

For positions $i,i+1$ write $x,y$ for their letters. Let $r$ be the parity of the number of consecutive $R$ immediately before $i$, and $q$ the parity of the number of consecutive $R$ starting at $i+2$. Both are bits. The two guards $RL$ ensure that these parities can be read locally within the guarded word, including its ends.

| Pair | Measured bit |
|---|---:|
| $RR$ | $(1-r)(1-q)$ |
| $RL$ | $1-q$ |
| $LR$ | $1-r$ |
| $LL$ | $1-rq$ |

Indeed apply the [three changed comparisons](TILES.md#the-local-change) with the sign $(-1)^q$ in place of the sign variable there. The change in reversal count is zero or $-2$, and the reference has change $-2$. In particular for $RR$ the baseline has two reversals inside the pair, and the marker gives two negative comparison signs. Substituting these into $F$ gives change zero exactly when both parities vanish. This extends that calculation to arbitrary runs. The discrete calculation uses $C$ only against gaps and does not require the initial positive run to be longer than the data. In the physical realization below we will bound the runs and choose that prefix longer.

## Count the readings, including all collisions

Represent a position by $(r,x,p)$ with $p$ the parity of the run of negatives starting at $i+1$. The next state $(r',y,q)$ is allowed when
$$
r'=\begin{cases}1-r&x=R\\0&x=L,\end{cases}
\qquad p=\begin{cases}1-q&y=R\\0&y=L.\end{cases}
$$
Label this transition by the table entry for $r,x,y,q$. Start with all states with $r=0$. End after $l$ transitions at a state with $x=R,p=0$, the first letter of the trailer. The left boundary fixes all past parities by forward induction, and the right boundary fixes all future parities by backward induction. Hence these paths give exactly the possible readings. To limit positive runs inside $Z$ to two, also carry the current positive run length and drop steps that would make it three. The $L$ ending the preceding guard can extend an initial run by one in the physical construction.

Keep a **set of possible states** after each output bit. For each bit take the union of matching successors. Discard empty sets. A reading is accepted if its final set contains a terminal state. Now each message follows exactly one path, regardless of how many inputs give it.


Let $M_{ij}$ count the bits taking reachable set $i$ to set $j$, let $f$ indicate acceptance and number the initial set zero. Then the exact number of readings is
$$
a_l=(M^l f)_0 .
$$
The same recurrence lets us pick the message of any given rank. Count the possible completions beginning with zero. If the rank is below this count, take zero. Otherwise subtract the count and take one. Retaining one path to each state reconstructs an input.

| Positive run bound | States after taking sets | $a_{15}$ | $a_{100}$ | Exponential base |
|---|---:|---:|---:|---:|
| Two | 26 | 951 | 3035344927535786256792 | $(1.65079339,1.65079340)$ |
| Unrestricted | 12 | 1,388 | 57939996908753775979247 | $(1.70152215,1.70152216)$ |

The [integer checks](../../research/chua_growth/test_capacity.py) verify $M^{10}f>0$ and the strict inequalities $b_-v<Mv<b_+v$ for each displayed interval and $v=M^{100}\mathbf1$. These bound the spectral radius. To see directly that $a_l^{1/l}$ converges to that radius, use the following argument without any irreducibility condition. The maximum row sum of $M^l$ is between $\rho(M)^l$ and $C(l+1)^s\rho(M)^l$ by Jordan form. A row achieving the maximum is reachable by a prefix of at most $s-1$ bits. Every path from it can be extended to acceptance by any prescribed length at least 10 since $M^{10}f>0$ and there are no dead ends. Thus $a_{l+s+10}$ dominates that row sum, while $a_l$ is at most the maximum row sum.


## Realizing a rate above 0.19

Use $Z$ of length 1,000 with no restriction inside. Integer multiplication gives $a_{1000}>2^{765}$. Pick one witness for each reading. Concatenate $b$ such strings with $RL$ between them. The same guard works on both sides, so each reading is still independent of its neighbors. The positive runs in the result have length at most 1,001. For an arbitrary large available length $l$, take $b=\lfloor l/1002\rfloor$, ending each string with a guard and filling unused letters with $R$.

Apply the [bounded-run window theorem](LIMITS.md#variable-positive-runs) with $r=1001,\eta=0.01$. Choose $G$ sufficiently large, then $n$ sufficiently large and finally a fixed negative guard $H$ sufficiently long for [separation](LIMITS.md#comparing-different-lengths). All these choices are independent of $l$. The selected windows are disjoint, and the number of types at fixed $d$ is at least
$$
2^{765\lfloor l/1002\rfloor}
=2^{765d/4008-O(1)},\qquad l=\lfloor(d-5)/4\rfloor-|A|-13.
$$
Since $765/4008>0.19$, this proves the stated rate. Taking longer fixed strings in place of 1,000 approaches $(\log_2\rho(M))/4$ for the unrestricted reading rule. The required $n$ can depend on that choice. This optimization concerns the information extracted by the indicated lags. Other knot invariants might separate more inputs.

## Replay

~~~sh
python research/chua_growth/capacity.py 15 --rank 500
python research/chua_growth/capacity.py 15 --cap 0 --rank 1000
python research/chua_growth/test_capacity.py
~~~

For the first command the data `LLRLRLRLRLRRLRL` give reading `110000001010100`, number 500 counting from zero. The test compares every distinct reading at length nine with direct reversal counts.
