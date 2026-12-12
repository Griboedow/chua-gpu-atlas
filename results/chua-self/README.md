# Distinguishing symmetric cycles by lifting their diagrams

Compare `S08_CRLLLLLLL` with `S08_CRLLLLRRL`. Each cycle has 45 voltage peaks, central symmetry, outward word $(LLRR)^9$ and Jones polynomial 1. Yet their **lifted diagrams give different residues**, 396659 and 520103. No path of strictly attracting cycles in the [four-parameter box](../chua-global/README.md) connects them.

[All residues](ratios.json) · [Code](../../research/chua_self/crossings.py) · [Asymmetric partners](../chua-partner/README.md) · [Compare a pair](https://griboedow.github.io/research/chua-gpu-atlas/results/chua-global/README.html?a=S08_CRLLLLLLL&b=S08_CRLLLLRRL#global)

## Why lift an orbit?

The [partner test](../chua-partner/README.md) uses two disjoint orbits. A centrally symmetric orbit coincides with its opposite. Instead we produce disjoint copies by recording the turns of the original orbit on different sheets. For the two examples above, a single copy closes after 36 marks. Start additional copies four marks apart. The algebra below measures how these nine copies pass each other.

### Sheets

Rescale $(x,y)$ by $1/e$ with $e=1-h_0/h_1$. Remove the vertical lines through $(\pm1,0)$. Slit the twice-punctured plane along $R=\{x=1,y>0\}$ and $L=\{x=-1,y<0\}$ in the rescaled coordinates. Orient the cuts so that a crossing outwards counts $+1$. Make a cyclic cover of $J$ sheets by adding one to the sheet number at every positive cut crossing, subtracting one at a negative crossing, and taking the product with the height line.

By [transversality](../chua-rotation/README.md), all $J$ marks are positive, the orbit avoids the deleted lines and the word $w$ persists. The lifted orbit closes. Its $J$ translates are disjoint since the primitive orbit is embedded. Take the least cyclic period $d$ of $w$. Use the offsets $0,d,2d,\ldots,J-d$ if $d<J$ and all $J$ offsets if $d=J$. A change of phase or initial sheet translates the entire list by the same deck transformation. Keep the order of the list and attach $t_i=2+9i$ to its $i$-th copy starting at zero. Work over the field of order 1000003. More generally any fixed list of nonzero weights can be used.

At an ordinary projected crossing count the marks passed by the over and under arcs, say $k$ and $l$. A copy at offset $a$ goes over a copy at offset $b$ here exactly when

$$
a+k=b+l\pmod J .
$$

This rule also works for a single copy passing over itself. The [certified polygons](../chua-extended-knots/README.md) are isotopic to the actual orbits off both deleted lines. That isotopy lifts. Intermediate diagrams may have negative marks. Only their algebraic count is needed.

### Color equations

Use an oriented generic diagram in the covering surface, with one field element on each arc between underpasses or cuts. At a positive cut multiply the incoming color by $u_R$ or $u_L$. Use the inverse on a negative crossing. Overpassing colors are unchanged. Where the copy of weight $t$ and color $b$ passes over a strand colored $a$, set its outgoing **under** color to

$$
f_{b,t^\epsilon}(a)=t^\epsilon a+(1-t^\epsilon)b,\qquad
\epsilon=\operatorname{sign}\det(v_{\rm over},v_{\rm under})
$$

using the projected oriented tangents. Use one equation per output, written as output minus its prescribed value. For the resulting square matrix let $D(u_R,u_L)$ be its determinant. Save

$$
[D(2,3):D(5,10)]
$$

as a ratio in the field, with separate symbols for infinity and the zero vector.

### Proof of invariance

A path of primitive strict sinks gives an isotopy of oriented closed curves in the complement. This follows locally from continuation and uniqueness of the flow, then by concatenation. The same holds for the ordered lifts. In a generic diagram of an isotopy on the surface, the local changes away from the cuts are the three Reidemeister moves. A small disk lifts homeomorphically on each sheet. At a cut one can also create two opposite cut crossings or move a diagram crossing through the cut. The endpoints of the cuts are excluded. Generic perturbations may be used on each compact isotopy since the curves stay embedded and off the punctures.

To compare determinants, subdivide strands at the boundary of each move with identity equations. This adds unit pivots, up to permutations. Eliminate the internal variables. It suffices to get the same boundary equations with pivot products agreeing up to a nonzero factor independent of $(u_R,u_L)$.

* A curl whose overpass is first applies $f_{a,t^\epsilon}$ to $a$ and leaves it unchanged. With the underpass first, its output $b$ satisfies $b=f_{b,t^\epsilon}(a)$, so elimination contributes the unit $t^\epsilon$ and again gives $b=a$.
* A cancelling pair uses mutually inverse affine maps, with the same over color. At a triple passage the map $g$ induced by crossing the highest strand satisfies $g f_{b,v} g^{-1}=f_{g(b),v}$. To see this for either orientation, transport the colors on the two sides of the highest strand into one chart by $g$ or $g^{-1}$. The remaining crossing is then the same on both sides of the move. These eliminations run from the highest strand down, with unit output pivots.
* Opposite cut factors cancel. A crossing slides through a cut because multiplication of both colors by the same scalar commutes with the crossing rule. Equivalently, rescale all colors on one side of the cut into the other chart when comparing the boundary maps. Internal cut equations eliminate with output pivot one in the original coordinates.

Thus the two determinants change by a common nonzero factor. The ratio survives. Inversion of a centrally symmetric orbit is a phase change. This explains why one ratio per such orbit suffices. Agreement leaves a connectivity question open.

## Reproduce

First generate the polygon cache using the [interval replay](../chua-extended-knots/README.md). Run from the repository root with the same cache directory.

~~~sh
python research/chua_self/crossings.py /tmp/marker_xyz > /tmp/ratios.json
diff results/chua-self/ratios.json /tmp/ratios.json
python -m unittest discover -s research/chua_self
~~~

Of 201 symmetric entries, 156 share their word with another symmetric entry. On these 156 the ratio splits 21 groups into 49. The remaining 45 have unique words within the symmetric sample. The calculation checks polygon hashes, cut directions and cyclic words and rejects degenerate diagrams. It uses integer predicates, exact rational ordering of events and sparse elimination modulo the prime. The tests include comparison with dense FLINT determinants.
