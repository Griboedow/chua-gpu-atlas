# The 75-peak Chua cycle K75 is knotted

The two [75-peak markers](../../results/chua-contrast/README.md) differ topologically. The [P75 polygon certificate](../../results/chua-layer-forecast/isotopy_normalized.json) gives an unknot. For K75 the [certificate and colouring](../../results/chua-contrast/fox75.json) give a **nonconstant Fox 5-colouring** and **knot determinant 475**. These distinguish the knots even if either orbit is inverted. Neither invariant identifies a unique knot name.

Both calculations use $(\alpha,m_0,m_1,\gamma)=(9,-8/7,-5/7,0)$. For K75 the full return multiplier is fixed to $-1/2$ and $\beta$ is solved simultaneously with periodic closure. The printed beta ball is much wider than the stability interval. It encloses the solved marker. For a setting inside this exceptionally narrow window use the [high-precision calculation](../../results/chua-contrast/contrast.json).

## From the orbit to an integer polygon

[fox75.py](fox75.py) reconstructs the $K=75$ record in the [peak search](../../results/chua-peak-search/peaks.jsonl), validates all 130 flights, and runs the [isotopy test](ISOTOPY.md) with 512 cells per flight. All 66,560 vertices use integer coordinates at scale $10^{26}$.

The optional `physical_cones` test sharpens the exclusion of intersections between cells of unequal duration. In the notation of the isotopy proof, let $W_i$ bound the derivative of the straight homotopy with respect to the unit cell coordinate, and let $h_i>0$ denote the actual time in that cell. If cell $i$ meets cell $j$ at coordinates $s,t$ and the same homotopy parameter, then
$$
H_i(1)-H_j(0) = (1-s)h_i v_i+t h_j v_j,
\qquad v_k\in W_k/h_k .
$$
Indeed, integrate each velocity between the contact and its respective endpoint. The box for each scaled velocity is convex. The difference must therefore belong to
$$
[0,h_i+h_j]\,\operatorname{hull}(W_i/h_i,W_j/h_j).
$$
A single scalar must work for all three coordinates. Interval division and intersection exclude the candidate when no such scalar exists. Either ordering suffices. For K75 this resolves 223 cell pairs left by the original endpoint test. Other tests cover the remaining pairs, including adjacent cells and coincident time ranges.

## From 1,333 crossings to a checkable witness

The integer projection in [polygon.py](../chua_word_prediction/polygon.py), view 3, gives 1,333 crossings before simplification. This count depends on the projection. Number the edge labels as in the resulting planar diagram. The digit in position $i$, starting at zero in `colors`, assigns label $i$ an element of $\mathbb F_5$. Every crossing $(a,b,c,d)$ satisfies
$$
C_b=C_d,\qquad C_a+C_c=2C_b\pmod 5.
$$
The second and fourth labels are on the overpass. The code checks every equation directly and checks that the digits vary.

Passing under colour $y$ takes $x$ to $x*y=2y-x$. The identities $x*x=x$, $(x*y)*y=x$ and $(x*y)*z=(x*z)*(y*z)$ extend colourings uniquely in both directions across the three Reidemeister moves. Constant colourings stay constant. A crossing-free circle has only constant colourings. Thus the K75 diagram cannot be an unknot.

The independent integer calculation identifies overpass labels and writes one row $C_a+C_c-2C_b$ per crossing, **before** reducing modulo five. The absolute determinant of a cofactor of this Fox matrix is the knot determinant. The program deletes the last row and column, removes unit pivots by integer row operations, then evaluates the remaining determinant exactly. The result $475=5^2\cdot19$ agrees with the nonconstant colouring. This conclusion concerns the verified orbit at its marker and does not establish a mechanism for the difference in stability widths.

## Identify the same cycles in the window calculation

The two solvers use the same compact seeds. [contrast.py](contrast.py) encloses a connected family and [fox75.py](fox75.py) solves for the marker directly. The comparison uses the entire vector of entry coordinates, flight times and $\beta$, with absolute errors in the maximum norm.

- **P75.** The two seed conversions agree to better than $10^{-50}$. The normalized root is within $10^{-31}$ of the seed used by the direct solver. This places it inside the $10^{-20}$ seed neighbourhood of the verified marker chart. The reconstructed polygon matches the archived P75 digest exactly.
- **K75.** The two seed conversions agree to better than $10^{-100}$. The normalized solver reports a bound on the centre displacement plus $10^{-42}$ that is below $1.01\times10^{-42}$. Thus the centre displacement is below $10^{-44}$. The window calculation encloses its marker within $10^{-43}$ of its seed, strictly inside the direct solver's uniqueness ball of radius $10^{-42}$.

Consequently the verified continuations contain the respective knots. Since the window proof preserves primitivity and continuous dependence, knot type stays constant along each of these arcs. Both programs are needed for that conclusion.

## Replay

From the repository root with the [pinned packages](../chua_word_prediction/requirements.txt) installed, keep Python assertions enabled.

~~~sh
cd research/chua_layer_atlas
python -m unittest test_fox75 test_isotopy
python contrast.py >/tmp/windows.json
python fox75.py >/tmp/fox75.json
diff ../../results/chua-contrast/fox75.json /tmp/fox75.json
~~~

For another validated orbit, pass its own flight witnesses to `certify_polygon`, project with `integer_diagram`, and check the number of components. A failed mesh test leaves the isotopy unresolved. A diagram admitting only constant colourings modulo five can still be knotted.
