# Cubic shears

Continue the [quadratic test](straighten.md) with $D=m-1$ and horizontal shape $\sigma$. If $D=2r$ and $\sigma$ has at least four columns of height $r$, then the scalar functional is zero in the indicated component. In particular for $n=7,q=19$ this excludes all colour shapes
$$
 (14,4,1),(13,5,1),(12,6,1),(11,7,1),(10,8,1),(9,9,1).
$$
Indeed remove a box beyond the fourth column. Then $a=(3,2,2,2)$, $D=8$ and $\sigma=(5,5,5,4)$. At $n=7,q=18$ the two-row shapes from $(14,4)$ through $(9,9)$ have $D=8$ and $\sigma=(5,5,5,5)$.

## Normalized equations

For every monomial $h$ in the four horizontal coordinates the same vertical shear gives
$$
 \sum_{i=1}^m v_i\,\partial_{u_i}^{\alpha}P=0,\qquad |\alpha|\ge1 .
$$
Here $\alpha$ is the monomial's multi-index. Eliminate the linear equation by using the $D$ independent horizontal momenta $u_i-(v_i/v_m)u_m$ for $i<m$. In the degree $k$ operator with $k\ge2$, the last slot contributes
$$
 (-1)^k v_m^{1-k}\left(\sum_{i<m}v_i\,\partial_{u_i}\right)^\alpha .
$$
Let $v_m$ tend to infinity, keeping the other $v_i$ generic. A nonzero solution over generic weights implies a nonzero solution of the limiting equations, since this is a finite homogeneous linear system in fixed shape and degree. Equivalently take the leading nonzero coefficient of a rational solution. Rescale each remaining momentum by $v_i^{-1/2}$ and put $b_i=v_i^{-1/2}$. Thus the following operators on $D$ momentum slots must have a common kernel in shape $\sigma$ over generic $b$.
$$
 \sum_{i=1}^{D} b_i^{k-2}\partial_{u_i}^{\alpha},\qquad |\alpha|=k,\qquad k\ge2 .
$$
The quadratic metric is now the identity. Let $b_1$ tend to infinity, dividing the cubic equations by $b_1$. In this limit all third derivatives in the first slot vanish. Hence its momentum degree is at most two.

## Complementary columns

Realize the slot shape by column antisymmetrization. All pairwise traces of the tensor vanish by the quadratic test. For any two columns of heights summing to $D$, the tensor is unchanged up to sign by applying the Hodge star in both columns and exchanging them. Indeed the contraction and wedge operators pairing these two exterior powers act in degree $D$ on their direct-sum exterior algebra. A vector killed there by contraction is in the trivial $\mathfrak{sl}_2$ summand, hence is killed by wedge as well. Exponentiating $\pi/2$ times wedge minus contraction exchanges the empty and doubly occupied states of each orthonormal basis direction up to sign, and fixes the singly occupied states. The operation sends the column index sets $(I,J)$ to $(J^c,I^c)$, up to sign, as stated.

In a nonzero coefficient one can therefore replace two columns of height $r$ both missing direction one by two columns both containing it. Iterate until at most one such column misses that direction. Four columns of height $r$ would give degree at least three in the first slot. This contradicts the limiting cubic equation.

## Removing one slot

There is a recursive improvement. Denote by $L$ a directional derivative in the first momentum, set $\epsilon=b_1^{-1}$, and write $R_k$ for the degree $k$ operator on the other slots only. Each formula below is multilinear in the horizontal directions. The notation $L^k$ means the product of $k$ derivatives with those directions. For $k\ge3$ the operators
$$
 A_k=L^k+\epsilon^{k-2}R_k
$$
kill a common solution. Take its nonzero leading coefficient at $\epsilon=0$. The limit of $A_3$ bounds the first-slot degree by two. The difference
$$
 (L A_k-A_{k+1})/\epsilon^{k-2}=L R_k-\epsilon R_{k+1}
$$
shows that every $L R_k$ kills the leading coefficient. The directions of $L$ and $R_k$ are independent. Multiplying these identities successively by two, one and zero further first-slot derivatives yields $L^3 R_3=\epsilon^3 R_6$ on solutions. Since $A_3 R_3$ also vanishes, all products of two residual cubics kill the leading coefficient.

Let $j$ be its highest first-slot degree. The degree $j$ part is harmonic in the other $D-1$ slots, since contraction in the first slot lowers the degree by two. Its remaining shapes $\tau$ come from deleting a horizontal strip of $j$ boxes from $\sigma$, by the single-line branching rule. This can be applied in slot indices, with the horizontal tensors left free. Taking fixed-shape components in the remaining slots is legitimate here. The system for all horizontal directions is invariant under horizontal basis change. In the polynomial algebra on the remaining matrix of momenta each slot shape is paired with that same horizontal shape. Project on these horizontal types after extracting the first-slot monomials.

* If $j=1,2$, the equations $L R_k=0$ give all the normalized shear equations on those remaining shapes.
* If $j=0$, the same shape must be harmonic in dimension $D-1$ and killed by every product of two cubics. The [rank calculation](doubled.py) below is needed only in dimension six for shapes $(6,6,6)$ and $(6,6,5)$.

## A two-plane test

For $D=5$ and $\sigma=(6,6,1)$ let $b_1=b_2$ tend to infinity, leaving the other coefficients fixed. This specialization cannot decrease kernel dimension. In the resulting first two slots let $x,y$ denote horizontal derivatives. The polarized cubics $x^3+y^3$ and quartics $x^4+y^4$ annihilate the limit.

Every product of six derivatives in these two slots belongs to the ideal of these operators. Indeed, if both slot labels occur, at least three coincide. Interchange any horizontal direction of that triple and one with the other label by replacing the triple by its negative in the other slot. This makes the product symmetric in all horizontal directions modulo the ideal. For a common direction, the cubic and quartic in two variables are coprime. Their multiples of degree six have dimensions four and three with zero intersection, spanning the seven-dimensional degree-six space. Polarize to conclude. Hence the two-plane degree is at most five.

At maximal two-plane degree the remaining tensor is harmonic in dimension three. Its shape lies in $(6,6,1)$ and has at least $13-5=8$ boxes. The two-column bound in dimension three permits at most $(6,1)$ or $(1,1,1)$ there. This excludes the case.

## The doubled cubic test

In six dimensions let $\ell=5,6$. The space of traceless slot tensors of shape $(6,6,\ell)$ has dimension
$$
 2\prod_{1\le i<j\le3}\frac{h_i^2-h_j^2}{r_i^2-r_j^2},\qquad
 h=(8,7,\ell),\qquad r=(2,1,0).
$$
This is the type $D_3$ dimension formula for the two determinant-conjugate summands. It gives $2340$ and $910$. Work at $b=(1,2,3,4,5,6)$. For a skew three by three matrix $A$ use the isotropic frame with rows of
$$
 W=(I+A,\ \mathrm i(I-A)).
$$
Also take its reflection in the first ambient coordinate. For six-component horizontal rows $x,y,z$, let $T$ be the determinant of $Wx,Wy,Wz$ and $B$ any component of the cross product of $Wx,Wy$. Then $T^6$ and $B T^5$ are traceless and of the required respective shapes, by the nested minors and $WW^{\mathsf T}=0$.

Take the three independent upper entries of $A$ nonnegative with sum at most twelve. On these columns apply two cubics, first both in the $x$ row. Equivalently evaluate
$$
 \left(\sum_i b_i\,\partial_{x_i}^3\right)^2
$$
on the columns. Use also mixed rows, one cubic in $x$ and the other in $y$ for $\ell=6$, in $z$ for $\ell=5$. For example in the mixed case expand the shifted determinant as $a+bs+ct+hst$. Keep the coefficient of $s^3t^3$ in its sixth power or in its fifth power times the shifted minor. The evaluation divides out common nonzero scalar factors. The [exact ranks](doubled.log) modulo $1009$ are the full dimensions above. Reduction of the Gaussian integers uses one square root of $-1$ modulo this prime. Thus the doubled cubic has zero kernel on both shapes over characteristic zero for generic weights.

The [enumeration](cubic.py) and [output](cubic.log) apply these exclusions to every corner. Their surviving lists are necessary conditions only.
