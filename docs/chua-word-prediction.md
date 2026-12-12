# Predicting the knot of a periodic orbit from a word

Two words of the same length can predict the same peak count, symmetry and number of returns, yet very different knots. The simplest test here uses one integer. Choose $m=8$ and the short return near S08. Both predictions give **55 voltage peaks, 11 upward returns and an asymmetric cycle**. One predicts an unknot and the other predicts the mirror of $T(5,11)$.

| Predicted knot | β, displayed to 12 decimal places | Full period | Two orbit diagrams |
|---|---:|---:|---|
| Unknot | 14.306359368191 | 118.852691 | Both unknot |
| $T(5,-11)$ | 14.307905795070 | 119.121449 | Both $T(5,-11)$ |

The prediction of the knot uses only the word. The program **solves numerically** for β and the period, then checks the result with β held fixed. The table shows two distinct parameter settings. The [full-precision values](../results/chua-word-prediction/pair-55.csv) give the points used for the diagrams. These two examples were tested after the main batch, with the discrete predictions stated before solving.

Run from the repository root with Python 3.12. Keep assertions enabled.

```bash
python -m pip install -r requirements.txt
python research/chua_word_prediction/predict.py --m 8
```

[All 387 comparisons](../results/chua-word-prediction/predictions.csv) · [Reproduction and numerical checks](../results/chua-word-prediction/README.md) · [Search by peak count alone](../results/chua-peak-search/README.md) · [Earlier knot atlas](chua-knot-atlas.md)

**Which word?** Here the letters describe a scalar quadratic model used to select a candidate. The [outward word](../results/chua-infinite-components/WORD.md) instead records crossings of the two outer equilibrium levels by the actual voltage. The [growth theorem](../results/chua-growth/EXPONENTIAL.md) gives many different knots with a single outward word.

## The rule

Work on the classical section $\alpha=9$, $m_0=-8/7$, $m_1=-5/7$, $\gamma=0$. One step goes from $x=0$ to the next opposite crossing and applies central inversion. There are two exterior visits in the step. We use three local return maps, named after the short cycles S08, S11 and E05. The number $b$ of voltage extrema in one such step is 5, 5 and 7 respectively. The counting formula assumes that this pattern persists. The interval calculation checks the counts on the resulting orbit.

Choose a word of length $n$ starting with C. It describes the critical orbit of the scalar model $x\mapsto x^2+c$. C stands for zero, R for a negative value and L for a positive value. These names follow the ordinary left and right branches after changing the coordinate to $-x$. The word indexes the **starting model** of a numerical deformation. It need not be the threshold code of the final section points.

Let $q=n/\gcd(n,2)$. The predictions are

- $q$ upward crossings of $x=0$, $4q$ exterior visits and $K=bq$ local maxima of the first voltage per full period.
- Half-period inversion symmetry for odd $n$. An asymmetric cycle with an inverted partner for even $n$.
- A closed braid on $q$ strands, given below. Its mirror describes the other member of an asymmetric pair.

The count follows because each step exchanges the two lobes. After an odd number of steps the physical state has the opposite sign, so two passes are needed. A primitive even word needs one pass. There are $2q$ steps on the full cycle, and half of the $2bq$ extrema are maxima. This argument assumes a primitive realization of the indicated return pattern.

### Two series with the same counts

For $m\ge1$, use the two words

$$
u_m=\mathtt{CRL}\,\mathtt R^{2m+3},
\qquad
v_m=\mathtt{CRLRRR}\,(\mathtt{LR})^m.
$$

Both have length $2(m+3)$. Hence $q=m+3$ and $K=b(m+3)$. The **braid model** has the exact closures

$$
\mathcal K(u_m)=\text{unknot},\qquad
\mathcal K(v_m)=T\bigl(p,-(2p+(-1)^m)\bigr),
\qquad p=\lfloor (m+3)/2\rfloor.
$$

The sign uses the ordered coordinates $(x,y,z)$ and the choice of starting on the right at C. Index 0 is an upward $x=0$ crossing, before the first outward hit at $x=1$. At this section the positive transverse frame is $(y,z)$. A counterclockwise exchange through a half turn in the positive frame gives a positive generator. Inverting the whole state mirrors the knot. The two predicted types for $m=2$ reproduce the A01 and A04 distinction up to inversion. The A04 representative in the earlier gallery is the other partner. For $m=3$ the second word gives the knot of A05. At $m=0$ the two words coincide.

![Eight torus knots predicted by the model](../results/chua-word-prediction/torus.svg)

The drawings are standard embeddings. For physical S08 orbits in the **$v_m$ series**, see the [section braid proof](../results/chua-torus-diagrams/README.md) for all $1\le m\le58$, including the points where the physical and scalar orders first differ. The [stability intervals](../results/chua-torus-windows/README.md) are computed separately. The [long-passage argument](../results/chua-torus-order/README.md) verifies the same knot rule using a uniform recurrence for $m+3\ge47$. It uses the [existence and width proof](../results/chua-torus-width/README.md). The braid formula alone cannot guarantee an attracting orbit.

### An arbitrary admissible word

1. Sort cyclic shifts by increasing scalar coordinate. Use $R<C<L$ at the first mismatch. Reverse the comparison after an odd number of R symbols in the common prefix. This follows by iterating the decreasing and increasing branches of the quadratic map.
2. For odd $n$, put the full sorted list on each side. For even $n$, keep the even indices in one list and the odd indices in the other, with indices starting at zero.
3. Match each index $i$ to $i+1$ modulo $n$ in the next list. For the right lobe take the positive permutation braid, so each inverted pair crosses once. For the left lobe take the negative permutation braid. Concatenate and close.

For a general word the simple crossing prescription is a **geometric hypothesis**. A permutation alone cannot specify every possible spatial braid. The [disk and twist proof](../results/chua-torus-geometry/README.md) establishes the signed permutation blocks in a particular Chua return domain. The [order-change lemma](../results/chua-torus-diagrams/README.md#cancelling-order-changes) then gives sufficient conditions for the physical and model braids to be conjugate. [model.py](../research/chua_word_prediction/model.py) constructs both braid blocks with adjacent swaps using only integer indices. No parameters or trajectories enter this step.

## What was checked

The main batch contains all 115 words accepted by the quadratic admissibility test at lengths 3 to 10, nine further words $\mathtt{CRL}\,\mathtt R^{n-3}$ of lengths 11 to 19, and five $v_m$ at $m=3,\ldots,7$. These 129 words were used on each of the three local returns. This includes earlier examples. The batch is a reproducibility and generalization test, with no claim of 387 previously unknown windows or of statistical independence.

| Test on the 387 word and return combinations | Result |
|---|---:|
| Distinct β values with interval-verified attracting primitive cycles | 387 |
| Predicted peak count, return count and symmetry confirmed | 387 |
| Both polygon diagrams match the predicted knot, including handedness | 387 |
| Order of the normalized section coordinate agrees with the scalar model | 256 |
| Threshold code at the original C position agrees with the input | 384 |

The 131 order differences matter. Sorting the observed section values would give a different rule. The experiment retains the original model order even when the spatial coordinate changes its order. The three threshold differences are also retained in the data. A successful numerical deformation does not establish a conjugacy, branch uniqueness or a continuously verified path through the deformation.

For each β the interval test proves existence and local attraction, checks first hits and all extrema, and excludes shorter periods. The full-period transverse spectral radius is close to 0.25 for symmetric cycles and 0.5 for asymmetric cycles because we *choose* a marker on the return map. It is not a prediction of which layer is more stable. A point on a layer does not determine its width, global boundaries, basin or connections.

The original experiment checked exact integer crossings on rounded polygons. Subsequent [interval isotopies](../research/chua_layer_atlas/ISOTOPY.md) and [diagram identification](../results/chua-extended-knots/README.md#all-423-card-and-critical-word-knots) certify the physical knot names of all 389 word records, including the separately tested pair. They use their own verified meshes. Equality of knot types alone does not establish equality of the braids on any prescribed number of strands.

## Why the two model formulas hold

Write $x_j=f_c^j(0)$ and let $\Delta_s$ be the positive half twist on $s$ strands, embedded on the first strands unless noted. It reverses all strands with one positive crossing per pair. A bar switches the signs of generators without reversing their order. We concatenate from left to right.

### A final run of R

For $\mathtt{CRL}\,\mathtt R^{n-3}$ only $x_2$ is positive. All other points reverse order on the next step. For $j\ge4$ with $j<n$, the codes of $x_j$ and $x_3$ agree on $n-j$ copies of R, followed by C and R respectively. Thus $x_j<x_3$ exactly when $n-j$ is odd. Also $x_1$ is smallest.

For $n=2s$, $x_3$ is largest among the odd indices. The positive block thus reverses only the first $s-1$ strands, while the negative block reverses all $s$. The product $\Delta_{s-1}\Delta_s^{-1}$ contains each generator once after cancellation, by $\Delta_s=(\sigma_1\cdots\sigma_{s-1})\Delta_{s-1}$. Its closure destabilizes to the unknot.

For $n=2s+1$, $x_3$ has rank $s+1$ (also for $n=3$ modulo the period). Moving the last input strand from that rank to the front adds exactly the missing crossings of the reversal. The positive block $P$ satisfies $P(\sigma_s\cdots\sigma_1)=\Delta_n$. Conjugation by $\Delta_n$ sends $\sigma_i$ to $\sigma_{n-i}$, giving

$$
P\bar P=(\sigma_{n-1}^{-1}\cdots\sigma_{n-s}^{-1})(\sigma_1\cdots\sigma_s).
$$

Again each generator occurs once. Cyclically move the last generator to the end and destabilize, then repeat. This proves the model identity also for the odd words of the original peak-adding sequence.

### Alternating LR after CRLRRR

Put $s=m+3$ and $n=2s$. The odd points all lie on the decreasing branch. Of the even points only $x_4$ is negative. Its strand moves to the rank of $x_5$ among the odd points. The other even strands retain their order. We have $x_1<x_5<x_3$. For $1\le j\le m$, the codes of $x_{5+2j}$ and $x_5$ agree on $(RL)^{m-j}R$, then give C and L. The former is smaller exactly when $m-j$ is odd. Consequently the model braid is

$$
B\Delta_s^{-1},\quad B=\sigma_1\cdots\sigma_h,\quad h=1+\lfloor m/2\rfloor=\lfloor(s-1)/2\rfloor.
$$

Take the **inverse** braid $\Delta_s B^{-1}$ and cyclically permute the two factors to get $B^{-1}\Delta_s$. Its closure is the mirror with traversal reversed. To see this, reflect the standard braid solid torus by reversing its longitudinal coordinate and preserving the disk coordinates. This reflection extends to an ambient reflection. Reading forward again reverses strand traversal. Switching only generator signs, as in $\bar B$, would leave their order unchanged.

For $s=2p$, $B^{-1}$ is a negative rotation on the first $p$ strands. For $s=2p+1$, expand $\Delta_s=(\sigma_1\cdots\sigma_{s-1})\Delta_{s-1}$. Cancellation leaves $(\sigma_{p+1}\cdots\sigma_{s-1})\Delta_{s-1}$. Cyclic conjugation and one positive destabilization give $\Delta_{2p}(\sigma_{p+1}\cdots\sigma_{2p-1})$, a positive rotation on the second block.

Now $\Delta_{2p}$ exchanges two blocks of $p$ strands, with an internal $\Delta_p$ in each block. This follows from the permutation and the single positive crossing of every pair. The two-block core is the closure of $\sigma_1$, an unknot with blackboard framing $+1$. Straightening that framed core contributes one full twist $\Delta_p^2$ to its parallel strands. The two internal half twists contribute another $\Delta_p^2$. The extra rotation is positive for odd $s$ and negative for even $s$. Ascending and descending rotations are conjugate by a half twist. With $\delta_p=\sigma_1\cdots\sigma_{p-1}$ and $\delta_p^p=\Delta_p^2$, the inverse braid therefore closes as $T(p,2p+1)$ for odd $s$ and $T(p,2p-1)$ for even $s$. Simultaneous complex conjugation of the two coordinates on $S^3\subset\mathbb C^2$ preserves ambient orientation and reverses the traversal of a standard torus knot. Thus undoing the reversal and reflection gives the claimed signed torus knot.

## Context

The [earlier numerical knot atlas](chua-knot-atlas.md) explains the reference convention and sampling problem. See also the [nested-return study](chua-nested-returns.md). Work on the [double-scroll template by Letellier and Gilmore](https://doi.org/10.1088/1751-8113/46/6/065102) and on [unimodal order by de Carvalho and Hall](https://www.liverpool.ac.uk/~tobyhall/decinv.pdf) provides context. A universal template under other operating conditions does not by itself predict the knots of these attracting representatives.
