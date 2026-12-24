# The two-spinor evaluation kernel at determinant eleven

Let $K_S$ be the [kernel of formal Clifford evaluation](../clifford.md) and $d_S$ its gauge and vector differential. Use positive jets and the relative spinor momentum after integration. At Clifford degree $2m$ and relative order $l$ work modulo $m-l\ge7$, with $m-l$ odd. At $h$ vector arguments take $55+h$ spatial derivatives. For a degree-twenty-seven cochain $R$ in this kernel, counting the two spinors in the degree, one has
$$
  (d_S R)_{h\le8}=0
     \quad\Longrightarrow\quad
  R_{h\le7}=(d_S Y)_{h\le7},\qquad Y\in K_S^{26}.
$$
This is a correction of a lifted equation. If an actual two-spinor coefficient has been lifted to $Z$ and $R=d_S Z+\beta P$ satisfies the stated kernel and closure conditions, then $Z-Y$ gives the formal equation through seven vectors. The input coefficient and its closure are separate hypotheses.

## Resolution families

Use the [homogeneous lift and generator filtration](../spin-ten/comparison.md). For generator diagram $\lambda$ in kernel resolution degree $i$ the filtration is $l+|\lambda|/2-i$. The [orthogonal modification rule](../spin-kernel.md#resolving-the-covariants) gives the following offsets. Add the excess path lengths and closed current degrees to get the effective gauge degree after positive gauge splitting. The middle degree is $25-h$.

| Generator | Offset | Constant insertion on this family |
|---|---:|---|
| First | $17-m$ | contraction, preserving $m-l$ |
| Second | $17+m$ | exterior multiplication, preserving $m+l$ |
| Third | $33-m$ | contraction, preserving $m-l$ |
| Free grades $m>8$ | $m$ | exterior multiplication |

All later families start at degree at least 33. At fixed generator filtration the only remaining resolution arrows are linear in the Gram entries and the only fresh insertion is the first-jet one. Taking the filtration by $i+l$ on the gauge part leaves splitting first and then the sum of linear joining and constant insertion. Upper bounds on this page suffice.

The first family is a subcomplex. The linear crossing at $m=0$ goes from the second to the first, and the possible constant crossing from the first is excluded by the third row. At $m=8,9$ the equal offsets of the first and free terms force the crossing insertion to be strictly lower in the filtration. At $m=8$ the second and third offsets agree. A linear deletion from the second cannot yield the third since its third transposed row is at most eighteen. A constant insertion from the second to the third could have equal filtration only for $m=7$ to eight. It would have to increase the third transposed row from sixteen to nineteen. Hence the first two families together are a subcomplex here. The [third-family calculation](third.md) proves injection at its only possible middle position, $h=0,m=8$. In the free grades take the filtration by $m$ first.

The remaining tests are the [first family and free grades](first.md) and the [second family](second.md), including its [last scalar equation](creation.md). All comparisons can be made on fixed spatial types of the open coefficient. We detail how to use these tests with vector arguments.

## Strict vector arguments

Call a field strict if its Taylor order is at least two. Work with invariants of the linear traceless algebra. The strict excess is the sum of order minus one over strict fields. Restriction to strict fields commutes with the differential. Any relative cochain on strict fields extends by zero on linear arguments, since the one-linear equation is equivariance and the strict algebra is an ideal. In particular this restriction splits on invariant cochains.

On the relative part first take the quotient through strict excess four. The gauge differential preserves excess, strict bracket terms preserve it and strict actions raise it. The quotient depends only on equations through four vector arguments. Use the generator filtration, then filter by the number of cycles before taking gauge and vector cohomology. At fixed cycle count the open part and cyclic factors have separate gauge differentials. The cap joining two ends of one path creates a cycle and hence is absent at this stage. The first-jet insertion adds an open path. Thus after taking gauge cohomology the actual open gauge coefficient is tensored with the closed-form currents, which still have their Lie derivatives. The bounds after splitting and joining above are bounds on the ordinary spatial types of that open gauge coefficient.

Filter this gauge cohomology by the derivative degree of the open coefficient only. Its strict action now drops out and the current action remains. The [current calculations](first.md#the-remaining-currents) remove every remaining type at degrees zero through three, including the two-form terms of the second family tested on their constant values at zero vectors. At four vectors there is no passive middle term on the quadratic row. The passive strict cohomology tests apply through excess four since the bracket preserves that excess. All needed outgoing current actions from the surviving positions have target excess at most four. This gives zero degree-twenty-seven cohomology in the relative quotient. Lift a primitive with the same linear invariance, extend it by zero on linear slots, and subtract its full differential.

## Returning to all vector fields

What remains splits into the relative part of strict excess above four and the invariant complement supported on at least one linear argument. Use the true gauge page on these subcomplexes. The generator and cycle calculations now serve only as bounds on ordinary linear types. At fixed complete coefficient derivative degree the nonlinear action vanishes on the associated terms. Equivalently filter by strict excess. The remaining vector differential consists of the strict bracket and the linear action with the linear bracket.

In the relative part the passive strict tests have no support above four for $h\le7$. For the complement take linear cohomology first. In each finite weight complete reducibility gives the tensor of linear invariants with the exterior linear cohomology. The positive degrees up to seven are $3,5,7$ for $\mathfrak{sl}_5$. The linear differential from degree zero on invariant relative terms vanishes, so passing to this complement preserves those positive degrees. The strict bracket preserves the linear exterior factor. The passive tests include the smaller strict degrees obtained by removing that factor. They have no support for $4\le h\le7$, and at $h=3$ they exclude the scalar strict type. These exclusions hold for arbitrary linear subquotients of the gauge coefficients. In particular they require no splitting that respects nonlinear transport.

Finally at the lowest remaining vector count $h\le7$ the cochain is gauge closed and its gauge class is transport closed by the equation at $h+1$. In the indicated subcomplex take a transport primitive of that class, lift by a gauge cocycle and subtract its total differential. Remove the resulting gauge boundary at $h$ as well. Iteration uses the equation at eight and never needs a primitive for an eight-vector class.

## Verification

Use Python 3.11 or newer, NumPy, python-flint and a C++20 compiler. The two drivers rebuild the [first](first.log) and [second](second.log) records in temporary directories. The short checks read the arithmetic only.

~~~sh
python3 -IB replay.py --check
python3 -IB second.py --check
python3 -IB replay.py
python3 -IB second.py
~~~
