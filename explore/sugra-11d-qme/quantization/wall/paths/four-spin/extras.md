# Removing the excessive first-row spins

On the two-head first-relation row let $p$ count nonempty paths, so the first rotation has spin $a=p-9\ge0$ and the species rotation has spin $b$. Write $f=p+b$ for the first row on the two species. The physical spin bound is $a+b\le8$, or $f\le17$. Before imposing it consider the full polynomial row with leading singleton insertion
$$
          \sum_{\substack{1\le i\le3\\\text{axes}}} F_i(t) X_i\cdot\partial_{p_i},
$$
where $t$ is the binary variable of degree $2a$, the $p_i$ are momenta, and the sum is over the [three orthogonal axes](tail.md#three-independent-momentum-directions). Insertion adds a horizontal pair and cannot decrease $f$. Thus $f\ge18$ is a subcomplex. At determinant nine, no vector arguments and raw gauge count $Q\le20$ this subcomplex has zero cohomology, with arbitrary current jets. The count is before subtracting one for the first-relation row. This assertion concerns the leading singleton page.

## Counting the first ends

Let $q_c$ be the combined gauge degree of the closed factors. Let $x,y,z$ count the $11,12,22$ singleton columns and $M$ the longer paths. A path of length $L\ge2$ contributes at most $L-1$ first ends and at most two. Thus
$$
      18\le f\le Q-q_c+x-z-M,\qquad
      f\le2x+y+2M,\qquad x,y,z\le5 .
$$
In particular $z+M\le7-q_c$. For $q_c\ge6$ the second inequality gives $f\le15+2(7-q_c)\le17$. Otherwise the first spatial row of the open part is at most
$$
                 2+z+M\le Q-q_c-11 ,
$$
since each species of exterior singletons is a column.

For $q_c=0$ three momentum strips require the first two spatial rows to reach nine. This forces $Q=20$ and $x=5$, by the two preceding bounds. The fivefold $11$ column would occupy three positions below the first two rows, but $Q-18=2$. If just one current occurs, use its potential column and one strip as in [the current calculation](currents.md). The open width must be at least eight, while the bound gives at most seven. Only two two-forms remain.

## Two arbitrary two-form jets

Filter by $f$. At fixed $f$ the leading insertion takes $b$ to $b-1$. Use the two ordinary labels $1,2$ and take the highest quotient by the lowering $1\to2$. At second weight $m=2p-f$ this quotient has species representation factor $\operatorname{Sym}^{2b}$ up to the determinant shift. For the insertion preserving $f$, the highest quotient map is appending $X_{22}$ and the species factor contracts by the corresponding quadratic. Indeed the unique coupling of a symmetric pair to spin $b-1$ is the double alternating contraction. On the highest source vector and the fresh pair $22$ its highest target coefficient is nonzero for $b\ge1$. This coefficient fixes the normalization on every multiplicity space by the definition of the quotient. Absorb the common nonzero scalar on successive levels. With $w$ the species binary variable one obtains
$$
        X_{22}\cdot\sum_{\substack{1\le i\le3\\\text{axes}}} F_i(t)G_i(\partial_w)\partial_{p_i}.
$$
Here the $G_i$ are the species quadratics for the same three axes. Each triple has at most one vanishing member at any projective point in its own variable.

Resolve the highest quotient by the single lowering chain with count $k=0,1$. It is exact in positive chain degree since $f\ge m$. Appending $X_{22}$ commutes with the lowering. At fixed $k$ the raw letter count and the first weight are $Q+k$ and $f+k$, so the previous count still gives $z+M\le3$ when $q_c=4$. In particular
$$
            p=x+y+z+M\le13,\qquad b=f-p\ge5 .
$$

Compute insertion at fixed $k$ and fixed other columns, holding the combined singleton and momentum size fixed. On the product of the binary projective lines use
$$
                       \mathcal O(2a,-2b-2)
$$
and multiplication by $F_iG_i$, extending to all $p$ for which the columns exist. The first weight $f+k\ge18$ forces $p\ge9$, so there is no $H^2$. The $H^1$ row recovers the required differential by Serre duality in divided powers. Its only possible higher differential goes to $H^0$ two positions later. This requires $b-2<0$, excluded at the tested position.

Locally at least one coefficient $F_iG_i$ is invertible. Contract the corresponding linear momentum combination with $X_{22}$. This leaves at most two momentum strips. The two further strips from the currents require width nine before all four strips. The $11,12$ columns, $M$ longer paths and the two potential boxes supply at most $2+3+2=7$. This bound holds throughout the fixed summand because the other columns do not change. Thus the local cohomology sheaves have no determinant-nine part. Vanishing of hypercohomology and the preceding row comparison prove the claim. No nonlinear transport assumption or spinor permutation projection enters.
