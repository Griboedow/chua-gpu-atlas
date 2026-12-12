# From the physical satellite to an integer vector

[Exponential growth](EXPONENTIAL.md) · [Block equation](FOLD.md) · [Recovering the bits](CODES.md)

Consider one of the attracting cycles in the [fold calculation](FOLD.md). Let $x_i$ be the abscissae of the **scalar periodic orbit** at the end of the continuation there. The cyclic order of these real numbers is calculated from the code. Put

$$
D(k)=\#\{i\bmod d:\ (x_i-x_{i+k})(x_{i+1}-x_{i+k+1})<0\}.
$$

With $\ell_k$ the linking numbers in the [cyclic cover of the companion solid torus](README.md#linking-in-the-cyclic-cover), there is an integer $c$ and a common sign such that

$$
\boxed{\ell_k=c\ \pm\ D(k)/2\quad(1\le k<d).}
$$

The formula is independent of the smallest strand spacing. Two physical section abscissae can change their order during continuation.

## A rotation measurement on the section

Use the [embedded tube](../chua-torus-coexistence/SATELLITES.md#constructing-the-solid-torus) over a block of $n$ upward returns. It cuts the cycle in $d$ section points $z_i$ of the scaled map $B_a$. Every block is a passage through a disk bundle and the first return to its reference disk $U$. In the proof of that construction the cylinder starts on a smaller disk of radius 7. We use its subdisk of radius 3 here. All marked points are inside radius 3 by [the inverse estimates](FOLD.md#1-a-uniform-inverse).

Trivialize the oriented disk bundle with the original scaled coordinates at the cut, allowing an overall reversal of the orientation convention. There is a continuous path of embeddings of the smaller disk into the coordinate plane, starting at inclusion and ending at $B_a$. In the short box leading to the cylinder, points of the small disk remain in each intermediate disk. On the cylinder follow the flow with the normalized passage time as base coordinate. After that the points of the image stay in the expanding disks up to the cut. In particular this is a single path defined for **every** ordered pair of distinct initial points in the small disk.

For offset $k$ follow the vector from the point starting at $z_i$ to the one starting at $z_{i+k}$. Sum its continuous argument changes over $0\le i<d$ and divide by $2\pi$. This gives the relative winding of two sections of the $d$-fold covering torus. Depending on the labeling, a deck shift reads $k$ or $-k$, which give equal windings by reindexing and negating the vector.

In the product framing and a zero-framed standard embedding of the covering torus this winding is the linking number up to the orientation sign. Indeed one can first shrink both positions toward the disk center by a common small positive factor. Then subtract the first position from both, keeping the points in the disk and distinct. The first section is now the core and the meridional winding of the other measures linking. The [companion uniqueness and framing argument](README.md#uniqueness-of-the-companion-torus) shows that the differences survive even an isotopy of the spatial knot that does not keep this particular tube fixed.

Replacing the path of embeddings by any path with the same endpoints can change the argument increment of a pair only by a multiple of $2\pi$. This integer is continuous on the connected space of ordered distinct pairs of the disk, hence constant. Summing adds the same integer multiple of $d$ at all lags. This is the reason we can discard the framing and the details of individual physical flights.

## A path adapted to the nearly quadratic map

Use the deformation from [Section 4 of the fold proof](FOLD.md#4-continuation-for-the-braid-calculation), putting $b_s=s b$, $F_s=sF$ and $E_s=sE$ for $0<s\le1$. Along this path we can take the following three operations on disk coordinates.

1. Deform by straight interpolation from the identity to
   $$
   (U,V)=(X+F_s,\ Y+E_s+X^2-(X+F_s)^2).
   $$
   The derivative of the correction has norm less than $1/2$ for the chosen small errors, so the interpolation is injective on the convex disk.
2. Rotate clockwise through a right angle, giving $(V,-U)$.
3. Deform to $(V+U^2+a,b_s U)$ by multiplying the second coordinate by a positive factor interpolating from 1 to $-b_s$ while adding the same fraction of the shear $U^2+a$ to the first coordinate. These are embeddings, since the nonzero factor determines $U$ from the output height.

The composite ends at the exact map for this $s$. All marked positions depend continuously on $s$. Their period stays $d$ and no two positions coincide. The sum of argument increments is therefore a continuous integer in turns. At $s=0$ the last operation collapses only at its endpoint. The images of the marked positions there are distinct because they are the next points of the same primitive scalar orbit. The pair paths on our finite list thus extend continuously to $s=0$. The same observation applies as $t$ moves to zero on the scalar branch.

Now every pair begins horizontally. For a positive initial difference of abscissae its vector passes through the lower half-plane, ending horizontally. It turns by $-\pi$ if the sign changes and by zero otherwise. For a negative initial difference it passes through the upper half-plane and the same rule holds. Thus all $d$ steps give $-D(k)/2$ full turns. In particular $D(k)$ is even.

The limiting orbit has one zero, at $C$. Its negative entries $R$ are on a decreasing branch and its positive entries $L$ on an increasing one. Any two distinct shifts encounter a different letter before passing through the common critical point, since there is just one $C$. This proves exactly the [comparison convention in the discrete calculation](CODES.md#the-code). Taking absolute differences of linking numbers eliminates the common sign and additive constant.
