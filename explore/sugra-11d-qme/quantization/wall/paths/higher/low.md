# Low exterior degrees of the determinant calculation

Use the [endpoint complex](../endpoint.md) on five first-jet directions $E$. In its diagonal calculation the fifteen even-head singleton variables have a top product of character $(\det E)^3$. An omitted singleton is an exterior variable $\chi$ in $E^\vee\otimes\mathfrak{sl}_2$. Count these omissions by $m$. After removing the top product let the determinant exponent be $n$. Keep $d$ copies of the skew doubleton matrix $D$, the mixed singleton columns $2s,U$ with $U$ traceless, and arbitrary spectator exterior powers of $E$ whose lengths sum to $T$. Here $D$ denotes the matrix of paths, independently of the two-form current in the physical problem.

Use $\partial_0$ for the differential sending the traceless columns to $\chi D$, zero on the other variables. Divide out the three exterior relations $l_v=\langle\chi,(2s+\operatorname{ad}U)v\rangle$ of the [one-hole calculation](../twenty.md#the-four-distributions-of-the-extra-letters). In this expression a spatial vector contracts the corresponding dual spatial slot, and the traceless pairing is the trace pairing of the same calculation.

The following tests suffice for vanishing on the indicated determinant character, even with spectator colours:
$$
 \begin{array}{c|c}
    m & \text{sufficient condition}\\ \hline
    0 & 4n>2d+T\\
    1 & \displaystyle
        \left\lceil(4n-2d-T)/2\right\rceil>
                     \left\lfloor(d+2)/3\right\rfloor .
 \end{array}                                                     \tag{1}
$$
The assertion is on the diagonal complex. The maps between different marked path types in the full joining operation are a separate step.

## Lifting to three auxiliary variables

Write $z$ for the three commuting variables dual to the relations, identified using the same invariant pairing. Work with the differential
$$
                \partial_0+\delta,\qquad \delta z=l .
$$
Use the [polynomial lift](../twenty.md#a-polynomial-lift-of-the-one-hole-equation) of the one-hole equation. In fact the same argument works for $m=0$, beginning with a scalar closed modulo the relations. At $z$-degree $k$, the degree in $D$ is $d+k$ and in the mixed columns it is
$$
                           5n-2d+m-T-2k.
$$
This bounds $k$. Use the highest remaining coefficient $A_k$ of the lifted cocycle. It is $\partial_0$-closed.

Write $P$ for the signed vector of four-row Pfaffians of $D$, $Y=P^i U_i$ and $p=2P^i s_i$, with $i$ a direction label paired against the Pfaffian. In degree zero $\partial_0$-closed coefficients are polynomial in $D,s,Y,z$. In degree one the map
$$
                             b=P^i(A_k)_i
$$
on cohomology is injective and polynomial in the same variables by [extension across the decomposable locus](../twenty.md#cohomology-of-the-leading-term). It takes values in the traceless matrices. We use the analogous scalar test $b=A_k$ for $m=0$. In both cases the determinant character required of $b$ is $n+m$. At degree $j$ in $Y$, the remaining factors have
$$
         \deg_D b=d+k+2m-2j,\qquad \deg_s b=5n-2d+m-T-2k-j .    \tag{2}
$$
Each $Y$ uses one determinant. Since the $s$ factor is a single symmetric power, its exponent is at most $n+m-j$ by Pieri. This requires
$$
                          2k\ge4n-2d-T.                         \tag{3}
$$
Here and below the coefficient of $Y$ is treated as a polynomial in independent variables. Its spatial determinant character follows by equivariance of the substitution on the rank-four open.

On the residual exterior variables the next equation is induced by
$$
                  M\partial_z,\qquad M=pI+\operatorname{ad}Y .
$$
In degree zero this says $M\partial_z b=0$, so $b=0$ for $k>0$ by generic invertibility. Equation (3) proves the scalar assertion. For $m=1$ we need only $k>(d+2)/3$ by (1) and (3). The equation is $(M\partial_z)\wedge b=0$.

## The two possible poles

Over the fraction field $M^{-1}b$ is a closed one-form in $z$. Its only possible denominators are the two reduced coprime factors
$$
                         p,\qquad p^2-2\operatorname{tr}(Y^2)
$$
of $\det M$. On the second divisor, a left null vector pairs $b$ to a scalar multiple of the $k$th power of the linear form from a right null vector. Under unipotent conjugation fixing the left null vector, that right null vector varies quadratically with coprime components while $Y$ varies linearly. This is the [second-divisor test](../twenty.md#cohomology-of-the-leading-term), which requires only $\deg_Y b<2k$. Here $2j\le d+k+2<4k$ by (2). Thus only the factor $p$ remains.

Modulo $p$, the left and right null vectors for generic $Y$ are both $Y$. Consequently $\langle Y,b\rangle$ is a multiple of $\langle Y,z\rangle^k$. Also,
$$
                 \langle Y,b\rangle
                    =\langle Y,\partial_z u_0\rangle,\qquad
                 \partial_z u_0=p M^{-1} b .
$$
Indeed the polynomial primitive $u_0$ is obtained by Euler contraction in $z$ and has $z$-degree $k+1$. Modulo $p$, $[Y,\partial_z u_0]=0$, so $u_0$ there is a multiple of $\langle Y,z\rangle^{k+1}$ with polynomial coefficient in $Y$ over the fraction field of the base divisor in $D,s$. The coefficients of this power have no common factor. Hence a nonzero contribution to $\langle Y,b\rangle$ on this divisor must have
$$
                               j\ge k+1 .                         \tag{4}
$$

## A binary calculation at rank two

The following extra condition uses the **entire lifted cocycle**, including its lower $z$-orders. It avoids a large frame matrix. For a nonzero traceless $v$ of nonzero norm specialize $U_i$ to $u_i v$, the exterior variables to $\xi^i v$ and $z$ to $\zeta v$, with scalar $u_i,\zeta$ and exterior $\xi^i$. On these expressions the traceless commutator disappears. This is a chain substitution for the scalar differential
$$
                 d u_j=\xi^i D_{ij},\qquad d\zeta=2s_i\xi^i .
$$
On $p=0$ pair the full specialized closed one-form with $P$, obtaining a polynomial $B$ in the scalar variables. Its coefficient at $\zeta^k$ is the corresponding evaluation of $\langle v,b\rangle$. In particular $Y=(P^i u_i)v$.

Fix a two-dimensional block on which $D$ has a nonzero entry and take a complementary three-dimensional block, with no mixed entries. On the latter let $2s$ have entries $(0,0,1)$ and take
$$
 D_{\rm rem}=\begin{pmatrix}0&0&-b_2\\0&0&b_1\\b_2&-b_1&0\end{pmatrix}.
$$
This gives $p=0$, and $P$ is a fixed nonzero multiple of $(b_1,b_2,0)$ in the last block and zero on the first block. Write $u_1,u_2,u_3$ for the variables of the last block in this paragraph. The contraction with $P$ anticommutes with $d$ on this specialization since $P D=0$ and $p=0$. Thus $dB=0$. Its coefficient of the last exterior generator gives
$$
             (\partial_\zeta+b_2\partial_{u_1}
                                      -b_1\partial_{u_2}) B=0.
$$
Consequently the coefficient of $\zeta^k$ is in the image of
$(b_1\partial_{u_2}-b_2\partial_{u_1})^k$ on **polynomials**. The calculation has no division by $b_1$ or $b_2$. It is killed by the same first-order operator since it depends on $u$ only by $P^i u_i$.

Use the two-row $\mathfrak{sl}_2$ acting on $(b_1,b_2)$ and $(u_2,-u_1)$, with the displayed first-order operator as raising operator. The weight is the degree in the first row minus that in the second. In a finite-dimensional representation a highest vector in the image of the $k$th power of raising has weight at least $k$. The factor $(b_1u_1+b_2u_2)^j$ has weight zero. Thus at each $Y$-degree $j$ the coefficient left after removing this factor vanishes to order at least $k$ in $(b_1,b_2)$. Homogeneous components in this argument can be taken separately since the raising operator shifts both row degrees by fixed amounts.

Apply this bound at **both** ends of a pencil of skew forms. A generic pair $D,s$ on the divisor $p=0$ has $D$ of rank four, with $s$ nonzero and annihilating its null line. Split the symplectic quotient into two orthogonal two-planes on each of which $s$ is nonzero. Such splittings exist because nonvanishing on each plane is a nonempty open condition among symplectic frames. Write $D=D_1+D_2$ for the corresponding rank-two blocks and vary $D$ as $x D_1+y D_2$. The fixed $s$ annihilates the common null line. With the first block fixed, the last three directions admit exactly the preceding description, since the annihilation condition says that the remaining two-plane block is in the span of the two entries using the direction of $s$. The same holds with the roles interchanged. Hence the specialized coefficient of $Y^j$, a homogeneous polynomial of degree $d+k+2-2j$ in this pencil, must be divisible by $x^k y^k$. This statement is about the coefficient **after** removing $(P^i u_i)^j$, so the change of scale of $P$ is already accounted for.

A nonzero value would therefore require
$$
                       2k\le d+k+2-2j\le d-k ,
$$
where the last inequality uses (4). This contradicts $3k>d+2$. The collinear tests detect the whole possible pole: on the dense subset with $Y$ nonisotropic the pairing $\langle Y,b\rangle$ is a multiple of $\langle Y,z\rangle^k$, and taking $z$ along $Y$ detects that multiple. Thus $M^{-1}b$ is polynomial on both divisors.

## Descent

Take the homogeneous polynomial primitive in $z$ of $M^{-1}b$. As a polynomial in $D,s,Y,z$ it is $\partial_0$-closed. Subtract its full differential. The top coefficient now has zero Pfaffian contraction. Subtract the full differential of a $\partial_0$-primitive of this coefficient using the degree-one injection. Both steps preserve the specified character and spectator summand by equivariant projection. Descend in $k$. At $k=0$ condition (3) fails. Taking the coefficient independent of $z$ gives the required primitive modulo the exterior relations. This proves (1).
