# The eighth wall equation on all strict jets

Take the [joint solution through seven](full-seven.md) and the [full eighth bulk solution](paths/). Write $R_8,H_8$ for the bulk and wall defects respectively. We show that the same bulk equation admits a choice with $H_8=0$. All changes below are polynomial, on the unlocalized field space.

## Lifting the actual wall identity

Recompute the wall defect after removing $R_8$. By the [heat identity](heat.md#the-two-identities), with $d_X$ vector transport and $d_g$ positive gauge splitting,
$$
                   (d_X+d_g)H_8=0,\qquad h+q=20 .
$$
Here $h$ counts positive vectors, $q$ counts gauge jets and the spatial derivative count is $40+h$. Use the [smaller exceptional model](minimal/) without the [metric multiples of the mixed tetrahedron](first19/). For clarity, write $L$ for the free Lie algebra of gauge letters, $M_\lambda=(S_\lambda L)_L$ for the indicated Schur functor modulo the diagonal action and $C_j=M_{(j)}$. Before taking relations the [source](minimal/check.py) is precisely
$$
\begin{aligned}
 &\operatorname{Sym}(C_2)\otimes\big(
 \mathbf1\oplus C_8\oplus C_{12}\oplus C_{14}\oplus C_{18}
       \oplus\operatorname{Sym}^2 C_8\\
 &\hspace{38mm}{}\oplus M_{(6,6)}\oplus M_{(10,4)}
       \oplus M_{(5,5,5)}\oplus M_{(15,3)}\big)\\
 &\quad{}\oplus M_{(8,4,4)}\oplus C_{20}\oplus(C_8\otimes C_{12})
       \oplus M_{(13,5)}\oplus M_{(12,6)}\oplus M_{(11,5,2)} .
\end{aligned}
$$
Each summand is closed under substitution of a bracket in one letter. In particular there is no $C_8\otimes M_{(6,6)}$ summand. Divide by the two linear images of Lie substitutions of the relations of types $(7,5,5)$ and $(12,6,1)$. No products with the relations are imposed.

Evaluation in the actual adjoint colours commutes with both differentials. At each letter count an equivariant splitting for the ordinary permutation modules induces a splitting after jet substitution and integration, commuting with transport. No compatibility of a chosen splitting with the gauge differential is needed.

Through seventeen gauge inputs lift by the [comparison isomorphism](seventeen/). Suppose the actual components $T_j$ of the current defect have lifts $Z_j$ satisfying the formal identities for $j<q$. The equation
$$
                       d_X T_q=-d_g T_{q-1}
$$
makes the projection of $T_q$ to the evaluation cokernel transport closed. Use the following comparisons. At twenty-one there is no component to lift, only an equation.

| $q$ | Transport degree in the cokernel | Transport degree in the kernel |
|---:|---|---|
| 18 | [2](two18/) | [3 on the bracket span](bracket18/) |
| 19 | [1](h119/) | [2](lower19/) |
| 20 | [0](support20/) | [1 on the bracket span](spin21/) |
| 21 | | [0](spin21/) |

Every indicated group vanishes. For the two new entries use the [previous comparisons](minimal/#relation-quotients-and-remaining-tests) on the already tested types. Of the 57 additional one-vector types, [five](sixshear/) have zero transport cohomology for arbitrary multiplicity. On the other 52 take the bracket span. Of the 39 additional scalar types use [direct evaluation](direct21/) on three and the [twenty-slot calculation](first21/) on the other 36. The [joint ranks](spin21/#joint-ranks) on 52 and 36 give respectively
$$
 \begin{aligned}
  1593+1823+59+131-119-2609&=878=865+1+12,\\
  2533+2319+72+329-301-3686&=1266=1235+3+28.
 \end{aligned}
$$
The three terms on the right of each line are the ambiguity of lifting the double octic and the two relation images. After removing them, the [internal projections](spin21/#restoring-the-metric-factors) give a vanishing formal trace identity. The [product argument](products21/) then separates all remaining summands. These comparisons are on the support required for transport. They do not assert unrestricted injectivity on every ordinary letter type.

Lift a transport primitive of the cokernel term to the actual cochains and subtract its **total** boundary, retaining its gauge component at $q+1$. At transport degree zero the cokernel term itself is zero. We now have $T_q$ in the image. At eighteen and twenty split its image into the span of bracket substitutions and an equivariant complement. The complementary component is transport closed and so is its section. Use bracket lifts for the other component. At nineteen any section suffices. With this choice
$$
                         d_X Z_q+d_g Z_{q-1}
$$
is a transport cocycle in the kernel, on the indicated span where required. Subtract a kernel primitive from $Z_q$. At twenty-one $d_g Z_{20}$ itself is a transport-closed scalar in the kernel and hence zero. Thus the total cocycle lifts in the quotient by the two relations.

## Cancelling the current and the boundary

By the [resolved comparison](resolved8.md) lift through the relation images and reduce the lifted cocycle to a total boundary plus a transport-closed polynomial in the vector and free metric current. Upon evaluation and restoration of the earlier actual boundaries this gives
$$
               H_8=(d_X+d_g)U+P(X,D),\qquad
               D=\tfrac12 B(\partial A\wedge\partial A).
$$
Here $B$ is the [wall pairing](heat.md), $A$ denotes its gauge field, and $U$ is a wall cochain of degree nineteen.

Use the [initial substitution](heat.md) on a bulk term of the same determinant order. A monomial with $h$ vector arguments and $w$ field strengths has
$$
       h+2w=20,\qquad
       t^{h+w-3}t^w=t^{17},\qquad
       F\longmapsto t\left(D-\tfrac12\operatorname{tr}
                              (\partial JX\wedge\partial JX)\right),
$$
where $F$ is the closed bulk two-form, $JX$ the Jacobian of the vector and $t$ the auxiliary coupling. Strip the common power from the wall coefficient. In its negative replace $D$ by
$$
                   F+\tfrac12\operatorname{tr}(\partial JX\wedge\partial JX)
$$
and restore the power $t^{h+w-3}$ on each resulting bulk term. By [Jacobian variation](initial.md#order-one) this is closed for bulk transport. Its addition preserves $R_8=0$ and cancels the current part of $H_8$, including the terms with gravitational replacements. The wall input given by the negative of the degree-nineteen primitive cancels the remaining boundary. No lower determinant order changes. Higher defects must be computed on these new inputs.
