# Exponentially many knots with the same voltage word

Two Chua orbits can have the same number of peaks, the same number of diode switches and the same sequence of outward crossings, yet be different knots. **How much information is missing?** At least a number of bits proportional to the length of the sequence. Try hiding a message in a knot and reading it back from the linking of its strands.

[What is counted?](#what-is-counted) · [The result](#how-many) · [Finding the windows](#what-precision-buys) · [Proof guide](#why-it-works) · [Check the code](#replay)

**Best bound here.** [Counting the distinct readings](CAPACITY.md) gives more than **0.19 bits per block return**. With 15 free letters the [two-symbol code](MARKER.md) gives 28 choices, the [longer tiles](TILES.md) give 75, and all readings together give 1,388. These are counts of the discrete codes. Realization requires sufficiently long physical blocks.

## What is counted?

Use the continuous piecewise linear [Chua model and four-parameter box](../chua-global/CLASSIFICATION.md#1-the-objects) with $\gamma=0$. Count a **layer** as a connected component of circuit settings together with a primitive strictly attracting periodic orbit up to phase. Identify centrally inverted partners. A layer can pass through several settings. Several layers can occur at one setting.

Mark each outward passage through the voltage of either outer equilibrium by its side $L$ or $R$. Write $J$ for the number of marks per period. The [cyclic word](../chua-infinite-components/WORD.md) and the spatial knot survive continuation in a layer. We count knot types even up to reflection. The word records selected events, so agreement of words does not imply equality of full voltage signals.

Let $L(Q)$ count layers with $J\le Q$, and $K(Q)$ their different knot types. The subscript $\delta$ requires at least one representative with
$$
m=\min(1-D,1-\tau+D,1+\tau+D)\ge\delta ,
$$
where $\tau,D$ are the trace and determinant of the transverse return over the least period. This measures slack in the three Schur stability inequalities. It gives no minimum window width in $\beta$.

## How many?

For each fixed $0<\delta<1$,
$$
\boxed{\log K_\delta(Q)=\Theta(Q),\qquad \log L_\delta(Q)=\Theta(Q).}
$$

In words, both counts grow exponentially. The bounds also hold for $e^{-CQ}\le\delta(Q)\le\delta_0<1$ with fixed $C,\delta_0$. Here are the bounds **without** a prescribed margin, with $c>0$.

| Count | Lower bound | Upper bound |
|---|---:|---:|
| Different knot types $K(Q)$ | $2^{cQ}$ | [$2^{O(Q\log Q)}$](../chua-knot-range/README.md) |
| Global layers $L(Q)$ | $2^{cQ}$ | [$2^{18Q^2+O(Q\log Q)}$](UPPER.md) |

These are large-$Q$ statements. The exact unrestricted orders and a limiting exponential rate are unknown. Counting all layers differs from counting cycles at one parameter, for which there is a [separate bound](UPPER.md).

### A lower bound using only one adjustable parameter

Set $\alpha=9,\ m_0=-8/7,\ m_1=-5/7$. Take any neighborhood of the [contact](../chua-torus-saddle/README.md) near $\beta=14.30791557170643124848$. Choose a sufficiently large number $n$ of upward returns per block **once**. For every sufficiently large block period $d$, put $N=nd$. Let $\theta=1.324717957\ldots$ solve $\theta^3=\theta+1$. There are at least
$$
2^{(\log_2\theta)d/4-O_n(1)}
$$
different attracting knot types with the following common data.

| Measurement | Value |
|---|---|
| Upward crossings of $x=0$ | $N$ |
| Voltage maxima and diode switches | $5N$ and $8N$ |
| Outward word | $(LLRR)^N$, so $J=4N$ |
| Companion knot | $T(\lfloor n/2\rfloor,-(2\lceil n/2\rceil-1))$ |
| Strands around this knot | $d$ |

Each selected orbit has its own closed stability window in that neighborhood, with strict attraction in the interior. The selected windows are pairwise disjoint.
At a point inside each window both transverse multipliers have modulus at most $(8\cdot 2^{-128})^{d/2}$. These inequalities are for the rescaled construction at sufficiently large $n$. We have no numerical threshold on $n$ here. They are separate from the [verified small launch settings](../chua-torus-windows/README.md).

Taking $d=\lfloor Q/(4n)\rfloor$ gives $\log_2 K_\delta(Q)\ge (\log_2\theta)Q/(16n)-O_n(1)$ for fixed $\delta<1$. Distinct knots give distinct layers. For the other direction the [finite covering argument](../chua-effective/README.md#counting-layers-at-a-prescribed-margin) gives $L_\delta(Q)\le2^{10^6Q}\delta^{-22}$ in the whole box. This proves the claimed order. The same upper bound applies to the number of global layers meeting the classical line at that margin.

## What precision buys

At fixed $n$, each selected window has width bounded above by $C_n(1.99)^{-2d}$. A subinterval with all three margins at least $1/2$ has length at least $c_n(2.01)^{-2d}$. So for
$$
b\ge 2d\log_{10}(2.01)+O_n(1)
$$
decimal places in $\beta$, each subinterval contains a grid point. This gives a second way to state the prediction. Within the chosen neighborhood one can select at least
$$
2^{\,b\log_2\theta/(8\log_{10}(2.01))-O_n(1)}
$$
distinct settings on the decimal grid with different attracting knots. Indeed choose the largest integer $d$ allowed by the sufficient precision bound. The coefficient exceeds 0.16 bits per decimal place. Using [1,000-letter strings](CAPACITY.md) and possibly larger fixed $n$, replace the coefficient by $0.19/(2\log_{10}(2.01))>0.31$. This uses the same width bases via [the bounded-run estimate](LIMITS.md#variable-positive-runs) with $\eta=0.01$. The unknown additive constant precludes extrapolating to short decimals. [The width formula](FOLD.md#3-converting-a-fold-to-a-whole-window) uses the derivatives at the individual saddle-node.

**Where do the windows accumulate?** In every neighborhood of this contact, the set of points around which every smaller interval shows exponential growth has [Hausdorff dimension one](LIMITS.md). The settings can vary from knot to knot. For infinitely many attracting knots at one fixed setting, use the [coexistence result](../chua-torus-coexistence/README.md) and its [computable construction](../chua-computable/README.md).

## Why it works

1. **Keep the physical block fixed.** Near a homoclinic tangency one excursion and a long stay near a saddle give a map close to $(X,Y)\mapsto(X^2+a+Y,0)$. The [simultaneous equations](FOLD.md) realize arbitrarily long symbol strings, uniformly in their length. One remaining scalar equation gives a fold. The trace crosses zero between the two stability boundaries.
2. **Look inside the knot.** Each period-$d$ orbit [goes around a torus knot](README.md#the-physical-knot-and-the-voltage-word) $d$ times. Unwrap this tube $d$ times. The closed orbit splits into $d$ closed strands. Each lag $k$ gives a linking number between two strands. [Uniqueness of the companion torus](README.md#uniqueness-of-the-companion-torus) makes differences of these numbers meaningful for the knot itself.
3. **Read the message.** In [the quadratic limit](LIFTS.md) linking reduces to counting order reversals. The [interactive example](CODES.md) reads moving sums of bits, with [separated windows](GAPS.md). For the stronger count above, [two linking numbers](MARKER.md) recover one bit at a time. Compositions into twos and threes give the root $\theta$. [Comparing two codes](LIMITS.md#comparing-different-lengths) separates the windows by their first different letter.
4. **Compare with the whole atlas.** A positive margin gives a controlled neighborhood of continuation, even through grazing. [Packing these neighborhoods](../chua-effective/README.md) bounds the count. Without such a margin [count connected components by analytic flight equations](UPPER.md).

## Replay

From the repository root, use Python 3 to compare the discrete predictions with direct reversal counts.

```sh
python research/chua_growth/codes.py 10110 --h 2 --padding 1
python research/chua_growth/marker.py 10110 --padding 1
python research/chua_growth/codes_test.py
python -m unittest discover -s research/chua_growth
```

These checks exercise the integer identities, decoder, earlier [factorization bound](README.md) and selected rational inequalities. The proof uses the [interval verification of the physical tangency](../chua-torus-saddle/README.md) and analytic estimates. No exhaustive enumeration of long physical cycles or formal proof assistant is used.
