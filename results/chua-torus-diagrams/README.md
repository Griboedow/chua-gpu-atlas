# Why the same torus knot survives a change in strand order

At 100 peaks the actual section order in the coordinates below disagrees with the [quadratic model](../../docs/chua-word-prediction.md). The predicted knot $T(10,-19)$ is still correct. Moving two strands changes two successive parts of the braid. Their extra crossings cancel. The cancellation criterion below works at arbitrary period.

The [uniform order argument](../chua-torus-order/README.md) applies the same criterion to arbitrarily long passages. The [existence theorem](../chua-torus-width/README.md) supplies a window for each $N\ge47$. The finite proof below is independent of the long-passage construction. The [overlap test](../chua-torus-windows/README.md#joining-the-infinite-family) shows that the two constructions find the same windows.

## The finite calculation

Take the alternating S08 markers on the [classical parameter line](../chua-torus-windows/README.md), with C on the right. Let $N$ be the number of upward returns to $x=0$ in one least period. The [58 verified orders](braids.json) cover every integer $4\le N\le61$. The corresponding physical knots have the form

$$
\boxed{K=5N\ \text{voltage peaks},\qquad
\mathcal K=T\bigl(\lfloor N/2\rfloor,-(2\lceil N/2\rceil-1)\bigr).}
$$

Central inversion changes the sign of the second torus index. Continuing a primitive strict orbit within its window gives an isotopy, so the knot persists throughout the [verified interval](../chua-torus-windows/windows.json).

| Upward returns $N$ | Peaks | Chosen knot | Reordered pairs on the right | Reordered pairs on the left |
|---:|---:|---|---:|---:|
| 13 | 65 | $T(6,-13)$ | 0 | 0 |
| 15 | 75 | $T(7,-15)$ | 0 | 0 |
| 20 | 100 | $T(10,-19)$ | 0 | 1 |
| 35 | 175 | $T(17,-35)$ | 0 | 8 |
| 41 | 205 | $T(20,-41)$ | 1 | 11 |
| 61 | 305 | $T(30,-61)$ | 11 | 23 |

For $4\le N\le11$ we use the [previously certified polygon names](../chua-extended-knots/diagrams.json). The marker inclusion check in the window proof ties the two calculations together. For $12\le N\le61$ we use the [signed return geometry](../chua-torus-geometry/README.md) and the proof below. Three independent polygon calculations also check the geometry at 65, 75 and 100 peaks.

## Getting the two orders from the circuit

The [verifier](../../research/chua_torus_diagrams/section_braids.py) uses the [same interval root](../../research/chua_torus_windows/verify_torus.py) at the exact decimal $\beta$ as the window calculation. It checks the first exits, primitive period, asymmetry, maxima and zero counts. Number the signed returns $0,\ldots,2N-1$. The first return starts at a positive crossing of $x=0$ immediately before the recorded outward hit at $x=1$. At step $j$ multiply all state coordinates by $(-1)^j$, so every starting point is written at $x=0$ with $y>0$.

Each middle flight numbered $4j-1$ modulo $8N$ runs between opposite switching planes. Each must cross zero at least once. The $2N$ such flights already account for all $2N$ zero crossings. A Newton approximation proposes the crossing time, and two strict opposite signs bracket the true root inside the corresponding flight. Interval evaluation gives the section coordinates

$$
a=-0.664y-0.2z,\qquad b=1.68y-z .
$$

Sort the even indices and the odd indices separately by increasing $a$. Every adjacent gap is verified positive. The field `gap_above` gives a strict lower bound on both lists' gaps. For $N\ge12$ in the finite calculation, all these crossings satisfy

$$
-0.072661<a<-0.066924,\qquad 0.840810<b<0.840859,\qquad
14.307912<\beta<14.307922.
$$

On this disk the geometric result gives a positive permutation braid $R$ from the even list to the odd list, then a negative permutation braid $L$ to the next even list. Follow the strand from label $i$ to $i+1$ modulo $2N$ each time. A permutation braid crosses each pair at most once. Thus the lists determine both blocks. Use `transfer` from [model.py](../../research/chua_word_prediction/model.py) with the archived `even_order` and `odd_order` to reconstruct the entire braid.

## Cancelling order changes

Here is a sufficient criterion for a general two-block braid. Concatenate from left to right. Call the model blocks $R_0,L_0$. Assume $R_0$ is a positive permutation braid and $L_0=\Delta_N^{-1}$ is the negative half twist. The actual blocks $R,L$ are positive and negative permutation braids on the same labels with the same successor rule. The lists specifying these braids may differ between the model and the actual trajectory.

Define three sets of unordered pairs of distinct labels.

- $V$ consists of pairs of even indices whose model order reverses in $R_0$.
- $E$ consists of pairs of even indices ordered differently in the physical and model even lists.
- $O$ is the corresponding disagreement set for the odd lists.

Write $P^-$ for the set obtained by subtracting one from each index of each pair in $P$, modulo $2N$. If

$$
E\cap V=\varnothing,\qquad O^-\subseteq E\cup V,\qquad E^-\subseteq O,
$$

then $RL$ is conjugate to $R_0L_0$. This is a sufficient test at any $N$. It allows very small physical gaps and many disagreements.

The simplest case is swapping two adjacent entries at a single intermediate list. The local pair of crossings can be inserted or deleted as a cancelling pair exactly when the predecessor order agrees with the successor order. If these orders differ, the swap instead changes the sign of the single crossing. The set conditions handle many changes without choosing a sequence of adjacent moves.

**Proof.** Let $q_E$ and $q_O$ be the positive permutation braids taking physical to model order on the corresponding lists. We claim

$$
R q_O=q_E R_0,\qquad L q_E=q_O L_0 .
$$

We use the elementary property that a positive permutation braid is determined by its end permutation. Indeed, reduced decompositions into adjacent transpositions are related by commuting disjoint swaps and the three-strand braid relation. Reflecting gives the negative version. The positive half twist $\Delta_N$ crosses every pair once. Every positive permutation braid is a right divisor of $\Delta_N$, since one may prepend the complementary permutation braid to reverse the whole order without crossing any pair twice.

For the first identity, $q_E R_0$ crosses no pair twice by $E\cap V=\varnothing$. In $R$ the set of crossings in even labels is the symmetric difference $E\mathbin{\triangle}V\mathbin{\triangle}O^-$. It is disjoint from $O^-$ by the first two conditions. Thus $R q_O$ also crosses no pair twice. Both positive braids give the same final order.

For the second identity, use odd labels, pulling output labels back by one step. Let $A$ be the positive permutation braid from the actual odd order to the reverse of the actual next even order. The reversed model even order is exactly the model odd order. Reflecting strand positions left to right while retaining positive generators gives the index substitution $\rho(\sigma_i)=\sigma_{N-i}$, implemented by conjugation by $\Delta_N$. Thus $\rho(q_E)$ goes from the reversed physical even list to the model odd list. Its inversion set in odd labels is $E^-$. The condition $E^-\subseteq O$ implies that $A$ crosses exactly the pairs $O\setminus E^-$. Consequently $q_O=A\rho(q_E)$. Now

$$
q_O\Delta_N^{-1}=A\Delta_N^{-1}q_E.
$$

The braid $A\Delta_N^{-1}$ is negative simple, since $\Delta_N=D A$ for a positive permutation braid $D$. It has the end permutation of $L$, so it equals $L$. This proves both identities. Multiplication gives $RLq_E=q_E R_0L_0$, as claimed.

For the word $\mathtt{CRLRRR}(\mathtt{LR})^{N-3}$, $V$ consists only of the pairs that the strand labelled 4 crosses on its way from first place to its new rank. The other block reverses every strand. The [closed braid calculation](../../docs/chua-word-prediction.md#alternating-lr-after-crlrrr) identifies its closure as the displayed torus knot. The finite verifier checks the three set conditions, then independently compares the two group identities using the [Artin action on a free group](../../research/chua_word_prediction/torus.py).

## Checking the first unexpected order by an independent projection

At $N=20$ the model has 9 positive and 190 negative crossings. The physical permutation blocks have 8 and 189. The one change in the odd list removes one crossing of each sign. To check the conclusion directly, [construct the polygon](../../research/chua_torus_diagrams/project_orbit.py) by an [interval isotopy](../../research/chua_layer_atlas/ISOTOPY.md). Project the integer vertices by exact predicates, simplify by Reidemeister moves and extract a braid. Its reclosure must have the same Regina diagram signature with reflection and reversal disabled.

For $T(p,-q)$ with $q>0$ the extracted braid must have $p$ strands. Compare its $p$th power to that of $(\sigma_{p-1}^{-1}\cdots\sigma_1^{-1})^q$ in the faithful Artin action. [Uniqueness of braid roots up to conjugacy](https://arxiv.org/abs/math/0306070) then identifies the closure. This calculation uses no ordering hypothesis.

| $N$ | Vertices | Crossings in the projection | Knot |
|---:|---:|---:|---|
| [13](polygon-13.json) | 53,248 | 1,938 | $T(6,-13)$ |
| [15](polygon-15.json) | 61,440 | 2,732 | $T(7,-15)$ |
| [20](polygon-20.json) | 81,920 | 4,669 | $T(10,-19)$ |

At $N=35$ a further polygon trial did not simplify to the target braid by this procedure. The [section proof](#cancelling-order-changes) establishes this case directly. We include only the three successful polygon comparisons above.

## Replay

From the repository root with Python 3.12 and assertions enabled, generate the [orbit seeds](../chua-torus-windows/README.md) once. The geometry and window certificates have separate replay commands. The first comparison below checks the orders and braid identities at the fixed-decimal markers.

~~~sh
python -m pip install -r research/chua_word_prediction/requirements.txt
export OPENBLAS_NUM_THREADS=1
python research/chua_torus_windows/seeds.py --orbits /tmp/torus-orbits --jobs 3
D=research/chua_torus_diagrams
R=results/chua-torus-diagrams
python "$D/section_braids.py" --orbits /tmp/torus-orbits --jobs 3 | cmp - "$R/braids.json"
python "$D/test_section_braids.py"
python "$D/project_orbit.py" --orbits /tmp/torus-orbits --returns 13 | cmp - "$R/polygon-13.json"
python "$D/project_orbit.py" --orbits /tmp/torus-orbits --returns 15 --view 1 | cmp - "$R/polygon-15.json"
python "$D/project_orbit.py" --orbits /tmp/torus-orbits --returns 20 | cmp - "$R/polygon-20.json"
~~~

The polygon digests record the integer triples at scale $10^{26}$ in compact JSON, without a repeated terminal vertex. A failure to simplify a diagram or isolate a crossing leaves that check unresolved.
