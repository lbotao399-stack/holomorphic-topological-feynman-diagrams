# Two spinor arguments at the orthogonal wall

Use the splitting of the $\mathfrak e_8$ gauge algebra into the skew algebra of its sixteen-dimensional orthogonal space $V$ and one half-spinor $S^+$. Write $A$ for the skew gauge field and $\Psi$ for the spinor. The zero- and two-spinor parts of the cocycle equation are triangular. The part preserving the two spinors is the differential of the semidirect product with an abelian spinor ideal, together with transport. The source is obtained by substituting the spinor bracket for one skew argument of the zero-spinor term.

Allow unrestricted Taylor orders for the two spinor slots and keep the other gauge and vector slots positive. Use the invariant symmetric spinor form to write the coefficient of an integrated pair as a matrix differential operator on the second spinor. Concretely eliminate the first spinor momentum by total conservation and let $\zeta$ be the momentum on the second. All remaining momenta are independent subject to the divergence relation on each vector. Exchange is the negative formal transpose, with $\zeta$ replaced by minus itself minus the total spectator momentum. We work at each highest $\zeta$ degree before lower-order terms of this substitution.

## The colour modules

Use the even Clifford algebra and its action on $S^+$. Exterior degree $2m$ is represented by the antisymmetrized product of $2m$ gamma matrices. With all external skew matrices retained, the actual coefficient space is the direct sum for $0\le m\le8$ of the orthogonal covariants with values in $\Lambda^{2m} V$, mapped to endomorphisms of $S^+$. Indeed the two complementary degrees are related on $S^+$ by the volume tensor. This converts the reflection-odd part of a special-orthogonal covariant of one degree into the reflection-even part of its complementary degree. It does not identify two orthogonal covariants. At middle degree projection onto the required half is injective on orthogonal covariants since a reflection interchanges the two halves. Conversely an equivariant map into one half extends to an orthogonal map by adding its reflection into the other half. These statements use the ordinary Clifford decomposition of the two half-spin endomorphism algebras.

Use a common auxiliary label space $U$ larger than the number of ordinary endpoints under consideration. Over $R=\operatorname{Sym}(\operatorname{Sym}^2 U)$ the formal coefficient module for grade $m$ is
$$
                   R\otimes\Lambda^{2m}U,\qquad m\ge0 .
$$
Here a metric contraction uses an entry of $R$ and the free endpoint positions are wedged. Take the multilinear part and project to the prescribed skew pairs as in the [path resolution](README.md). A metric matching with free ends now consists of cycles and paths, each path joining two free ends. The formal maps onto the actual module by orthogonal invariant theory. Write $K_m$ for the kernel, the whole module if $m>8$. We retain the formal higher grades when applying operations.

## The filtration by symbol order

For highest symbol order $l$ and Clifford grade $2m$ take
$$
                              f=m-l.
$$
The transposition of the Clifford word has sign $(-1)^m$, since skew generators act by skew matrices and the reversal of $2m$ orthogonal generators has $m(2m-1)$ transpositions. The highest momentum sign is $(-1)^l$. Thus the allowed symbols have $f$ odd. The filtration by $f$ at least a given integer is preserved by the full transposition rule, and the associated graded is exactly the allowed space by the order-two projection.

Both the formal and actual semidirect differential preserve this filtration. Undifferentiated gauge terms cancel by equivariance. The positive gauge variation of a spectator gauge letter is the usual nonempty Taylor splitting. In the spinor action the Leibniz terms with $k\ge1$ derivatives on the skew gauge field lower $l$ by $k$ and multiply by a two-generator Clifford element. Thus the grade $m$ can change by $-1,0,1$ only. At unchanged $f$ necessarily $k=1$ and the two new generator positions are both contracted into the exterior endpoints. This is a nonzero multiple of the map replacing two wedged endpoints by one skew first jet, differentiated in the corresponding $\zeta$ direction. The first-order Leibniz coefficient is precisely that of a momentum derivative. On a fixed ordered exterior word each unordered pair contributes the sign of bringing those entries to the front. The overall factor is the same nonzero spin representation factor on each such pair. All uses here test the rank of this map, so its common scalar is immaterial.

The vector action on the associated graded acts by ordinary transport on all spectators and by the linear Jacobian action on the symbol of the spinor. The constant transport part drops out of the integrated expression by zero divergence. Nonlinear actions on the differentiated spinor strictly lower its order. This identifies the associated graded with pointwise cochains of vector fields fixing the origin. These operations are valid also on formal tensors, by the Clifford identities before specialization in rank. In particular taking a kernel commutes with the graded decomposition. Every filtration is finite at fixed total weight.

## Which grades enter the hexagon

In the order-one wall loop with a distinguished two-spinor vertex and all external gauge letters skew, the two spinors must be internal. Every other vertex contributes either one skew gauge action or a vector transport. On a component with $h$ vector arguments at the distinguished vertex and $h'$ in the output there are $5+h-h'$ skew actions. The reflection-even trace of the Clifford product is zero when
$$
                                m>5+h-h' .
$$
Indeed the ordinary scalar trace requires contracting every one of the $2m$ exterior entries with a different supplied entry. The volume part of the chiral trace changes sign under a reflection. Thus for every output with $h'\le5$ the whole required filtration has $f\le5$, since the external vector count cannot decrease. A spinor-bracket substitution into a reflection-odd skew functional has grade $m=7$ at symbol order zero. To see the order, integrate its Euler derivative against the undifferentiated bracket of the spinors. To see the grade, the adjoint spinor action has two Clifford entries, and the sign character converts it by the volume tensor to the complementary fourteen. Such a term therefore lies beyond the required filtration.
