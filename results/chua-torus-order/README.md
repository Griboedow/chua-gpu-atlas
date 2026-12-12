# Why the order test works at arbitrarily large periods

The signed section points of a long Chua orbit can approach each other so closely that their order is hard to compute. In this family the actual order can even differ from the predicted one. We prove that every disagreement satisfies the [braid cancellation criterion](../chua-torus-diagrams/README.md#cancelling-order-changes) for every length of the local passage. One interval calculation covers the entire tail of the family.

[Interval checks](../../research/chua_torus_order/verify_order.py) · [Enclosures](order.json) · [Saddle and excursion](../chua-torus-saddle/README.md) · [Width theorem](../chua-torus-width/README.md) · [Section geometry](../chua-torus-geometry/README.md)

## Setting and result

Use the [second homoclinic connection](../chua-torus-saddle/README.md). Write $P=H^2$ for the physical upward return. Consider a closed orbit making one certified 22-step excursion and $k\ge1$ local $P$ steps, with $N=22+k$ upward returns. Require that it stay in the local square during the local passage, with $|s|<1.1\times10^{-11}$ at entry and $|u|<5.147\times10^{-8}$ at exit. These are precisely the bounds we use from the long-period construction. Existence for each $N\ge47$ is the separate [window calculation](../chua-torus-width/README.md).

Let $M=2N$. Number the $H$ hits from 0 to $M-1$ starting at excursion position 19, the C mark. In the notation of the signed section proof the model word is
$$
\mathtt{CRLRRR}(\mathtt{LR})^{N-3}.
$$
The following choice of signed section coordinates agrees with the [finite calculation](../chua-torus-diagrams/README.md).
$$
\binom{a}{b}=R\binom{y}{z},
\qquad R=\begin{pmatrix}-.664&-.2\\1.68&-1\end{pmatrix}.
$$
Here $a$ is a projection coordinate, distinct from the unstable variable of the saddle calculation.

Sort the even and odd hits separately by $a$. If necessary use an arbitrarily small shear $a+\epsilon b$ to resolve ties. Let $E,O$ be the even and odd unordered pairs respectively whose order differs from the model. Let $V$ be the pairs of even marks whose model order reverses at the next hit. Superscript $-$ subtracts one from both indices modulo $M$. We will prove

$$
E\cap V=\varnothing,\qquad O^-\subseteq E\cup V,\qquad E^-\subseteq O.
$$

By the [two-block geometry](../chua-torus-geometry/README.md), the [cancellation proof](../chua-torus-diagrams/README.md#cancelling-order-changes) and the [model identity](../../docs/chua-word-prediction.md#alternating-lr-after-crlrrr), the physical knot for the chosen member of the inversion pair is therefore

$$
\boxed{T\bigl(\lfloor N/2\rfloor,-(2\lceil N/2\rceil-1)\bigr).}
$$

## Model orders

Write $t_i$ for the increasing coordinate in the [scalar order](../../research/chua_word_prediction/model.py). This uses negative values for R and positive values for L, so the order is reversed at each R and preserved at each L. Equivalently compare two cyclic shifts at the first differing symbol in the order $\mathtt R<\mathtt C<\mathtt L$, reversing the comparison for each shared R.

First, $t_4<t_0<t_j<t_2$ for every even $j\ge6$. Indeed 4 is R, 0 is C and all other even indices are L. Among the L hits, index 2 is largest since its second successor is R and all other second successors are C or L. The shared prefix LR reverses order. For odd $j\ge5$, $t_1<t_j<t_3$ follows from the reversed order of the successors and the even bounds. Thus $V$ consists only of pairs involving 4. Every odd pair reverses order.

For same-parity hits $5\le i<j<M$,
$$
\operatorname{sign}(t_j-t_i)=(-1)^{q+1},\qquad q=N-\lfloor j/2\rfloor .
$$
For $j=M-1$ the next symbol is C following R, while the earlier odd hit leads to L, giving a positive sign. Moving both indices back by one preserves the sign at an even source and reverses it at an odd source. This yields the formula. The same rule holds at each step until the later label wraps around.

## Separation away from the saddle

Use deviations of $(a,b)$ from $R p(\beta)$ on even hits and $R H_\beta(p(\beta))$ on odd hits, where $p$ is the saddle. On the local passage the centered map has $|G_u|\le.00047$, $|G_s|\le.00027$ and square radius $7\times10^{-8}$. Thus $|s|<7\times10^{-11}$ throughout, including the initial value by hypothesis. By $F_u<-1.7247$ and $|F_s|\le .00025$ we have

$$
|u_i|\le \frac{|u_{i+1}|+.00025\,|s_i|}{1.7247}.
$$

Backwards from the exit this gives $|u_i|<3\times10^{-8}$ at every initial point of a local step. Transform by $R$ times the saddle basis. Apply the enclosed first derivative of the signed return for the following odd hit. The result is

| Local point | Absolute $a$ deviation | Absolute $b$ deviation |
|---|---:|---:|
| Even | $<1.6\times10^{-8}$ | $<3\times10^{-10}$ |
| Odd | $<1.1\times10^{-8}$ | $<3\times10^{-10}$ |

Labels 0 through 5 are the even and intermediate odd hits of excursion positions 19 through 21. Local initial and intermediate hits have labels $6,\dots,M-39$. The rest, labels $M-38,\dots,M-1$, are the even and intermediate odd hits of excursion positions $r=0,\dots,18$.

The [interval comparison](order.json) gives the following strict conclusions.

1. All the above points satisfy $-.072661<a<-.066924$ and $.840810<b<.840859$. The parameter lies in $(14.307912,14.307922)$.
2. The even hits 4, 0 and 2 have the model order relative to one another and to every remaining even hit. The odd hits 1 and 3 similarly lie at the required extremes.
3. For each parity the $a$ deviations of excursion positions $r=0,\dots,18$ have sign $(-1)^r$ and strictly increasing absolute values. The first absolute value already exceeds the entire local deviation for that parity. Thus for $6\le i<j$ of like parity with $j\ge M-38$, the order agrees with the model, since $q=19-r$.
4. The $a$ deviation of hit 5 is between $-7\times10^{-8}$ and $-6\times10^{-8}$, and its $b$ deviation has magnitude below $4.5\times10^{-7}$. In particular $t_5<t_j$ for odd $j>5$ implies $a_5<a_j$. For local $j$ this follows from the local bound. For the other $j$ the predicted positive difference means that $r$ is even and $a_j$ has positive deviation. So a disagreement at $(5,j)$ requires $t_5>t_j$. In this case $(4,j-1)$ belongs to $V$ because $t_4<t_{j-1}$.

This proves $E\cap V=\varnothing$ and treats the possible disagreement starting at hit 5. We still have to control crossings whose two endpoints in a comparison both lie close to the saddle.

## A sign recurrence for pairs of close points

In $(a,b)$ coordinates take rectangles centered at the two reference points with radii $(1.6\times10^{-8},3\times10^{-10})$ on the even section and $(7\times10^{-8},4.5\times10^{-7})$ on the odd section. These also cover hit 5 on the odd section. For a chord between any two points in one rectangle, the difference vector after one $H$ step equals $D$ times the original vector, where $D$ is the Jacobian averaged along that chord.

The sign of $\det D$ requires care because averaging need not preserve invertibility. At any point of the chord let $J$ be the actual Jacobian on the signed section. Its determinant follows from the divergence integral and the section speed ratio. If $y'$ is the positive normalized ordinate at the next hit and $T_c,T_e$ are the total central and exterior flight times for this step, then

$$
\det J=-\frac{y}{y'}\exp((2T_c-25T_e)/7).
$$

The minus sign comes from the opposite crossing direction. Central inversion on the two section coordinates has determinant one. In dimension two, writing angle brackets for the average gives

$$
\det D=\langle\det J\rangle-\langle\det(J-D)\rangle .
$$

Indeed the linear term in $J-D$ integrates to zero. On each rectangle the interval checker encloses $\det J$ in $(-.000059,-.000050)$. Both $J$ and $D$ belong entrywise to the same matrix interval $\mathcal J$, hence the second term is bounded in absolute value by the interval determinant of $\mathcal J-\mathcal J$, below $4\times10^{-6}$. In particular $\det D<0$ and $D_{12}<0$ on either rectangle.

Follow a pair $i<j$ of the same parity with $5\le i<j<M-38$, shifting both indices by $l$ until the later reaches $M-38$. Write $\Delta_l$ for the difference of the two $a$ coordinates, later minus earlier, and let $d_l$ be this difference multiplied by the sign of the corresponding model difference. An agreement means $d_l>0$.

Let $D$ and $D'$ be the averaged derivatives on consecutive chords at steps $l$ and $l+1$. Eliminating the difference of the $b$ coordinates from the two matrix equations gives

$$
\Delta_{l+2}=\left(D'_{11}+\frac{D'_{12}}{D_{12}}D_{22}\right)\Delta_{l+1}
-\frac{D'_{12}}{D_{12}}\det D\,\Delta_l .
$$

Over two steps the model sign changes exactly once. Consequently

$$
d_{l+2}=A_l d_{l+1}-B_l d_l,\qquad
A_l=\theta\left(D'_{11}+\frac{D'_{12}}{D_{12}}D_{22}\right),\quad
B_l=-\frac{D'_{12}}{D_{12}}\det D ,
$$

where $\theta=1$ for $i+l+1$ even and $-1$ for $i+l+1$ odd. The [verified bounds](order.json) for both parities give $A_l>0.6$ and $0<B_l<0.0002$.

Suppose an agreement were followed by a disagreement. Then $d_l>0$ and $d_{l+1}<0$. The next value is negative with magnitude greater than $0.6|d_{l+1}|$. Once two successive values are negative and the latter has at least half the former's magnitude, the next is negative with magnitude at least $(0.6-2\cdot0.0002)$ times that of the latter. Induction would force a disagreement when the later label reaches $M-38$. At that label the order agrees by the verified excursion comparison. This contradiction shows that along each such pair of sequences all disagreements, if any, form an initial segment.

A projection tie causes no difficulty. For each fixed closed orbit the points of each parity are distinct by primitivity. Infinitely many arbitrarily small shears $a\mapsto a+\epsilon b$ avoid the finitely many forbidden directions. The geometric twist and all the strict comparisons used above persist by continuity. In the recurrence the averaged matrices are conjugated by the shear, so the determinant is unchanged and the strict bounds on the coefficients persist. Choose the shear after fixing the orbit.

## Conclusion

Every even disagreement has both indices at least 6. The predecessor odd pair disagrees by the sign recurrence, hence $E^-\subseteq O$. For every odd disagreement whose earlier index is at least 7 the predecessor even pair likewise disagrees. For earlier index 5 its predecessor lies in $V$. This gives $O^-\subseteq E\cup V$. These implications use only the two local rectangles and the 22-step excursion. There is no lower bound required on the gaps between arbitrarily many nearby strands.

## Replay

From the repository root with assertions enabled, run

~~~sh
python -m pip install -r research/requirements/certificate.txt
python research/chua_torus_order/verify_order.py | cmp - results/chua-torus-order/order.json
python -m unittest discover -s research/chua_torus_order
~~~

The verifier reconstructs the saddle enclosures, checks the section rectangles and all excursion inequalities and bounds the two coefficients for each parity. The recurrence and its extension to every length are analytical arguments.
