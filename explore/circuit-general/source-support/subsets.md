# Local charge obstructions and their order of vanishing

See also the [coefficient bounds and independent transfer test](../../../notes/reviews/2026-12-13-subsets.md).

A cycle on one side of a separation limits the number of independent
charge directions that can be routed on the other side. This gives a
lower bound on the **order of vanishing of every integrated word**.
At a separation of order one the bound is attained by a bare integral
in an infinite family. The same cut data sharpen the degree bounds
for partially prescribed charges.

Use the [original convention](../../../code/htk/CONVENTIONS.md)
in holomorphic dimension $H$, with $n$ loops and $N=nH+1$ edges.
Take a connected graph satisfying the strict subgraph inequalities.
Let $C$ be its cycle matrix and $B$ its grounded edge-by-vertex
incidence with $v$ columns. Prescribe $k$ independent charge
columns $A$ of height $v$, restoring balance at ground. The other
$H-k$ directions are arbitrary.

## Two local bounds

Partition the edges into nonempty sets $S,T$. Write
$$
 d=k+\operatorname{rank}B_S-
         \operatorname{rank}[A\mid B_S^{\mathsf T}],
 \quad \rho=\operatorname{rank}C_T,\quad
 h=|T|-\operatorname{rank}B_T,\quad \lambda=\rho-h .
$$
Here $B_S$ restricts rows and $C_T$ restricts columns.
Thus $d$ counts independent prescribed charge combinations
routable on $S$. Equivalently these combinations sum to zero
on every connected component of $S$ including isolated vertices.
The number $h$ counts cycles supported on $T$. Also
$\lambda=\operatorname{rank}B_T+\operatorname{rank}B_S-v$
by cycle restriction. Write $R$ for the rank of the symmetric
matrices $C_eC_e^{\mathsf T}$ on $T$ and put $r=\min(d,\lambda)$.

At every positive resistance the rank deficiency of the volume
matrix $\Psi$, whose columns have blocks $C_eY_e^i$ for currents
$Y$, is at least
$$
 \boxed{\max\left(0,\ h(d-\lambda),\
     |T|-(H-d)\rho-\min\{R,\rho r-\tbinom r2\}\right).}        \tag{1}
$$
In particular if $T$ contains a cycle then $d\le\lambda$ is
necessary for any integral to survive, even with arbitrary
unprescribed charges. For $\lambda\ge d$, (1) also implies
$$
              |S|\ge H n_S+1+\binom d2
$$
as a necessary condition, where $n_S$ counts cycles in $S$.
Use $\rho=n-n_S$ to see this. Thus a tight proper subgraph
$|S|=Hn_S+1$ cannot carry two independent charge directions.

To prove (1), take the $d$ combinations first and route them on
$S$. Their electrical currents on $T$ belong to the image of
$C_T^{\mathsf T}$ by conservation. Kirchhoff's voltage law
also makes them orthogonal to the $h$ cycles supported in $T$,
for the positive inner product with diagonal entries $t_e$.
Those cycles lie in this image, so the $d$ restricted columns
have rank at most $r$. In particular at least $d-r$ independent
combinations have zero current on $T$. Pair each such combination
with every cycle supported on $T$. These $h(d-r)$ independent
tensor products annihilate all volume columns, proving the
first bound.

Choose coordinates in the $\rho$-dimensional span of the cycle
columns on $T$ and write them as $c_e$. The $d$ current entries
on edge $e$ now have row $c_e^{\mathsf T}X$ for one common matrix
$X$ of rank at most $r$. Thus the corresponding volume blocks
are read from $c_e c_e^{\mathsf T}X$. Their span has dimension at
most $R$, and also at most $\rho r-\binom r2$ by counting symmetric
forms killing the column space of $X$. The other directions add
at most $(H-d)\rho$. Any dependence on $T$ is independent of
the positive radial relation on all edges. This proves (1).

If the right side is $l$, perturb the prescribed charges on any
affine line through these data. Every maximal minor vanishes
through degree $l-1$ in the perturbation parameter. Indeed fewer
than $l$ column replacements cannot restore full rank. Multiplying
by current entries cannot lower the order. The same holds after
integration since the [positive-tree expansion](../twistor-wheel-periods/README.md#a-finite-sum-of-individually-convergent-integrals)
gives finite polynomials with separately convergent coefficients.

## A path giving the exact order on a bare kernel

Start from an $m$-loop parent at $H\ge2$ with a unit dipole
$p\to q$ as its first source direction. The two terminals need
not be adjacent. Keep the parent edge order. Multiply directions
$2,\ldots,d$ of the parent sources by $s$, $2\le d\le H$.
Append an $H$-edge path directed from $p$ to $q$ and add the
divergences of the following routing on its edges in order,
where $e_i$ is the $i$th coordinate vector.
$$
                         0,e_2,\ldots,e_H .
$$
Insert the new vertices in traversal order just before the
grounded vertex. The result has $m+1$ loops. The strict
inequalities persist. For a subset missing a path edge the
new pieces add no cycles. For one containing the whole path
the added cycle count is at most one and the path adds $H$
edges, with the path alone acyclic.

Write $K$ for the unscaled parent integral. For the corresponding
bare child integral one has the **full identity**
$$
 K_{\rm child}(s)
   =\frac{(-1)^{m\binom H2}s^{m(d-1)}}
           {(H-1)!(m+H)} K .                                 \tag{2}
$$
More generally let a parent word of $b$ first-component currents
on arbitrary original edges survive as the same word on the child.
Insert $a$ more first-component currents on arbitrary new edges.
Use the parent word in $K$ and replace the reciprocal denominator
in (2) by
$$
                 \frac{a!\,(m+H+b-1)!}
                   {(H-1)!\,(m+H+a+b)!}.
$$
The [polygon interpolation](../../ht-families/README.md#raising-the-loop-order-at-fixed-holomorphic-dimension)
addresses insertion on a pre-existing edge. Here no parent
edge joining the terminals is required.

For proof let $R$ be the effective resistance between $p,q$
in the parent and $u$ the new path total. The current on the
first path edge is some vector $w$. All remaining path currents
are $w+e_i$ in order. Each old source direction therefore has
its scaled parent current minus the first parent current times
the corresponding entry of $w$. Equality of the two voltage
drops in the first component gives
$$
        x=w_1=\frac{R}{R+u},\qquad (1-x)R=xu .
$$
Append a cycle going forward on the new path. The cycle determinant
multiplies by $R+u$, since the Schur complement minimizes the
energy of a unit return flow in the parent. This minimum is $R$
by orthogonality to the old cycles and the unit voltage drop
formula.

Omit an old edge in the signed minor. After moving the new rows
last the matrix is block triangular. The old block determinant
multiplies by $(1-x)^m s^{m(d-1)}$ by the component change just
described. The new path block has determinant $x$, by subtracting
its first column from all others. The new rows move past
$m\binom H2$ old rows counted with multiplicity. The grounded
tree sign changes by $(-1)^{H-1}$ from the new incidence block
and $(-1)^{m(H-1)}$ from moving the first $H-1$ new edges before
the old chords. Its $H$th power is one. This gives the sign in (2).

Fix the scale at an old edge. The simplex of path fractions
has volume $1/(H-1)!$ and the Jacobian is $u^{H-1}$. The last
integral after inserting the currents is therefore
$$
 \int_0^\infty
 \frac{x^{a+1}(1-x)^{m+b}u^{H-1}}{(R+u)^H}\,du
 =\int_0^1 x^a(1-x)^{m+b+H-1}\,dx ,
$$
giving both formulas.

For $S$ the path and $T$ the old graph, $\rho=m+1$ and
$h=m$. At $s=0$ precisely $d$ charge directions are routable on
$S$ if the parent has independent sources. The first $d$ are
independent by the midpoint charges and the old dipole. No
other combination can be supported just on the terminals
within the old graph by independence there. Thus $\lambda=1$
and the lower bound $m(d-1)$ in (1) is attained by the bare
integral whenever $K\ne0$. At a nonzero parent chart the
volume rank deficiency is exactly the same, by the old active
component rows and the invertible new path block.

For concrete nonadjacent terminals in every $m\ge2$ and $H\ge3$
use the [spatial ladders](README.md#dimension-three-with-four-marked-edges)
and their cotree lifts. Replace the first three source columns
in order by the difference of the second and third, the third,
and the first. This change has determinant one. The new first
source is the dipole between the two distinct last vertices
before $Q$ on the two long paths, with no edge between them.
The signed parent density has constant nonzero sign. These
examples include every $n=m+1\ge6$ and do not rely on prior
exact evaluations of particular ladder periods.

## Forest support of the mixed numerator

Use the [mixed voltage determinant](universal.md) at positive
conductances $c$, with the last $H-k$ potential columns held
fixed. Put $L=B^{\mathsf T}\operatorname{diag}(c)B$ and
$\tau=\det L$. For the first $k$ potential columns take $L^{-1}A$.
Multiply the signed volume cofactor in **voltage differences**
by $\tau^n$ to obtain the polynomial $P$. In every monomial of
$P$ the exponent vector is a sum of **$n$ indicators of forests**.
Each forest has $k+1$ components, and the sums of the prescribed
charges on those components span dimension $k$.

Indeed use the block determinant with $n$ diagonal copies of
$L$ and the fixed rows $-A^{\mathsf T}$ in each corresponding
column block. Each conductance there enters by a rank-one
matrix. A nonzero term chooses $v-k$ different edges in each
block, and the corresponding incidence rows together with
$A^{\mathsf T}$ must form a basis. Independence of the incidence
rows means the selected edges form a forest. On potentials
constant on each component and zero on the grounded component,
the remaining rows test exactly the component charge sums.
This proves the claim. It also computes the coefficients without
interpolating in conductances. Use separate conductance variables
for each copy of $L$ and substitute each forest indicator in
its own block. By multiaffinity and fixed degree in that block
only its selected monomial survives. Sum the values for identical
total exponents.

For every nonempty proper $S$ the joint degree obeys both bounds
$$
 \deg_S P\le\min\left\{
 n(\operatorname{rank} B_S-d),\
 n\operatorname{rank} B_S-
 \max(0,|S|-(H-k)\operatorname{rank} C_S)\right\}.             \tag{3}
$$
The first is the rank of the allowed rows modulo the charge
space times $n$. For the second multiply the conductances in
$S$ by $z$ and take $z$ to positive infinity. The tree determinant
has degree $\operatorname{rank}B_S$. The prescribed currents
stay bounded by the tree average, so the corresponding voltage
differences on $S$ decay at least as $1/z$. Since all voltage
rows sum to zero across edges we may omit an edge outside $S$.
At most $(H-k)\operatorname{rank}C_S$ of the selected columns on
$S$ can use only the free rows. This proves the second estimate
on every positive ray and hence polynomially. For all charges
prescribed this second estimate recovers the
[earlier reciprocal bound](../series-fibres/RECIPROCAL.md#2-graphic-rank-support-after-inversion).

## Checks

The [replay](subsets.py) starts from the
[historical five-loop data](../fiveloop/source_rank/README.md).
All 25 known zeros follow from (1). Nineteen use a pair of
edges with a missing bivalent charge and four use three edges
of cycle-column rank one. For the two collinear parallel-path
cases 43 and 66 it gives $(d,\rho,h,\lambda)=(2,2,1,1)$.
Direct grounded solutions reproduce the other 600 nonzero
certificates. These are checks on known data.

The 270 new transfer settings use $2\le m\le10$, $2\le H\le5$,
every $2\le d\le H$ and $s=0,-2,1$. Each checks the effective
resistance, all first currents, both signed densities and the
exact rank loss. At $H=2$ the parent is the squared path.
The forest expansion computes four complete polynomials with
33, 6, 2 and 1 nonzero coefficients. On all 504 nonempty proper
edge subsets over these examples the first bound in (3) is
strictly smaller 227 times and the second strictly smaller 88
times. The [receipt](subsets.json) contains the exact digests,
sample values and subsets.

~~~sh
python3 -B subsets.py | cmp - subsets.json
~~~
