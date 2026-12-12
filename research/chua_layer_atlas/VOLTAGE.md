# Predicting the knot from voltage ranks

A discrete input from a single scalar waveform suffices under a checkable
condition. It works for arbitrary itineraries, including repeated visits
to one lobe, and requires neither a knot label nor a fit to other layers.

## The input

Let $x$ be the voltage and $v=dx/dt$. Work with the entire primitive
period, appending the inverted copy when the shooting system uses a half
period. Number the extrema of $x$ in cyclic time order starting at zero.
Arc $i$ goes from extremum $i$ to the next extremum. Store two lists.

* `extrema[i]` gives the rank of the voltage at extremum $i$, starting
  with rank zero for the lowest voltage. With $2K$ entries there are
  exactly $K$ maxima.
* For each section, in increasing voltage order, store
  `[number of extrema below it, rising arc IDs, falling arc IDs]`.
  Order each group by increasing absolute speed. In particular, at zero
  voltage the length of the rising list is the number of upward returns.

Here is a complete example for E12. Run in this directory.

```python
from voltage import predict_pd

word = {
    "extrema": [17, 3, 6, 1, 9, 4, 5, 2, 7, 0, 14, 11, 16, 8, 13, 12, 15, 10],
    "cuts": [
        [6, [1, 7, 3, 9], [2, 0, 8, 4]],
        [9, [13, 3, 9], [4, 12, 0]],
        [12, [11, 9, 17, 13], [10, 16, 12, 0]],
    ],
}
pd = predict_pd(word)
assert len(pd) == 18
```

This input predicts a connected sum of the two opposite $T(2,5)$
knots. Dropping all sections and assuming each pair exchanges at most
once globally would instead give a sum of opposite trefoils. That
simpler assumption fails on E12. The complete input uses the sections
at $-1,0,1$. Their numerical values are unnecessary for `predict_pd`.

## Why it works

Assume a primitive periodic solution with regular switching, nondegenerate
turning points, distinct extremum voltages and strict ranks at the cuts.
Include both switching levels as cuts. A strip is the open interval
between consecutive cuts, including the two unbounded end intervals.
The **simple-strip condition** is that each pair of monotone arcs of
the same direction has at most one intersection in the $(x,v)$
projection per strip.

**Claim.** Under these assumptions the rank word determines the
ambient knot type, including handedness, for every period length.

Write the equations as

$$
v=\alpha(y-g(x)),\qquad \dot y=x-y+z,\qquad \alpha>0.
$$

Replacing $y$ by $v$ preserves the knot. Linear interpolation from
$y$ to $v$ gives a continuous family of homeomorphisms since the
coefficient of $y$ stays positive. Use $z$ for the depth of the
projection. Only arcs having the same direction can cross. At such a
crossing consider both speeds as functions of $x$, and set

$$
H=(v_i^2-v_j^2)/2,\qquad
H'=\dot v_i-\dot v_j=\alpha(z_i-z_j)\quad\text{when }H=0.
$$

The last identity follows by differentiation inside the strip. The
voltage, speed and hence $y$ are the same at the crossing. The depths
differ by uniqueness of the solution and primitivity. Every zero is
therefore transverse. The strand moving **up** in absolute speed rank
as voltage increases is always over the other one.

Sweep from low to high voltage, keeping one ordered list of arc IDs for
each direction, from slowest to fastest. Each minimum inserts two arcs
at the front, one in each list. At a maximum pull each terminating arc
to the front by adjacent exchanges, then remove the pair. At a cut use
adjacent exchanges to sort the lists into their specified orders. Every
exchange has the over-strand just derived. Finally number the edges in
time order, reversing the sequence of events on falling arcs. The result
uses zero-based planar diagram conventions, with `[]` denoting a single
circle. The number of exchanges need not be the minimal crossing number.

To justify this sorting rule, consider first an interval with no births
or deaths. Under the simple-strip condition all exchanges form a reduced
word for the permutation of the endpoints in each list. All generators
on one side of the zero-speed axis have the same braid sign. Reduced
words for a permutation are connected by commutations and the braid
relation, both realized by isotopy here. A simultaneous multiple crossing
can first be separated locally by a small generic perturbation, keeping
its distinct depths. Exchanges arriving at a birth can be postponed
through it, since the newly inserted strands occupy the gap at zero
speed. For a death, choose the reduced word that first brings the
departing strand to the front, then permutes the survivors. This word is
reduced since the departing strand exchanges exactly with the preceding
ones. Postpone the survivor exchanges past the death and repeat. This
gives exactly the stated sweep, including strips with many extrema.

## Reproducing the certificate

The rank predictor in `voltage.py` needs only Python. To extract ranks
from a shooting solution, verify them and check the simple-strip
condition, use the same dependencies as the other interval checks.
Optional knot recognition uses the sibling `chua_word_prediction/knots.py`.

```bash
python voltage_proof.py /tmp/roots.json E12 --marked --names
python voltage_proof.py /tmp/roots.json E12 --cut 1.5 --names
python voltage_proof.py /tmp/roots.json --marked --names --jobs 4 > /tmp/voltage.jsonl
python -m unittest test_voltage
```

Supply one root or a JSON array with the usual `regions`, `states`,
`t`, `inv` and `beta` fields. IDs only select rows and label output.
Optional `offsets` are additive changes to $\alpha,m_0,m_1$.
The default validates a box about the printed beta with `validate.patch`.
The `--marked` mode uses `validate.normalized` to enclose the marker
equation and beta together. Each result includes the rank word. The
integer function `predict_pd(record["word"])` reconstructs the diagram
without further access to the orbit or any atlas.

The checker isolates all extrema and level crossings by interval
subdivision, monotonicity and interval Newton. It requires strict
ordering of the resulting voltages and speeds. For every pair of pieces
of one direction in one strip it covers the product of their time
intervals. A box can be discarded if voltage or speed cannot coincide,
or if the depth difference forces the derivative of $H$ to have sign
opposite to the initial $H$ on their common voltage range. The latter
sign follows from the slower strand at the left cut, or from the later
birth with zero speed. All possible zeros then have the same derivative
sign. Two successive simple zeros would require opposite signs.

For close trajectories the checker also compares two affine solutions at
equal elapsed time $s$ since the start of their respective pieces.
Their difference is exactly $D=e^{As}(U_i-U_j)$ because the affine
field is common within the strip. If a coincidence occurs at elapsed
times $s,t$, both $D_x$ and $(AD)_x$ must equal $t-s$ times
the corresponding average velocity and acceleration on the second
trajectory between those times. Interval bounds on these averages
exclude incompatible ratios or tighten the depth test. The affine
solution may be extended for this auxiliary comparison.

The diagram certificate and its optional short name are separate.
An unresolved name still leaves a complete diagram. An interval failure
means no certificate. For repeated pair crossings one can add regular
levels with `--cut` between them. For a generic primitive orbit with
finitely many extrema and regular switching, finitely many levels suffice.
Transverse crossings are isolated and cannot accumulate at an extremum
or cut under the strict rank assumptions. The three default levels
are an empirical economy, with a separate check on each orbit.
No claim is made that every abstract input word is realizable, or that
the number of peaks, a lobe sequence or the family ID alone determines
the knot.


## Regression checks

The 34 representatives and four extra addresses all passed with the
three default levels at their exact markers. The checks covered 34,494
pairs of pieces. They agree with the corresponding fixed-beta rank words
and include both chiral torus knots and connected sums. The E12 test
also checks the effect of deleting the cut data. K8 and K14 use
independent peak-search words, including a mixed connected sum.
