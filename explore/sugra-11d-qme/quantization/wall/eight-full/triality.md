# Factoring the remaining anomaly on two copies of D4

The [pair projection](README.md) on eight simple factors has a second description using only one nontrivial triality representation at a time. Write $U=dZ+C$ for the reflection-even restriction of the eighth wall defect to $\mathfrak s=\mathfrak{so}_{16}$. The formula holds also with the four-form current terms of $C$ retained.

## The two blocks

Split the ordered frame into the first and last four labels, $L,R$, and enlarge each group of four commuting factors to
$$
        \mathfrak k=\mathfrak{so}_8^L\oplus\mathfrak{so}_8^R
                       \subset\mathfrak s .
$$
For a four-label block the extra sixteen roots have support equal to the whole block. For each of the three perfect matchings $i$ on that block take the sum of the two products of doublets on its two edges. These are the restrictions of the three eight-dimensional orthogonal representations. Indeed the consecutive matching gives the vector representation, and permutations of the frame give the other two sets. Such permutations preserve the $D_4$ root system by the support description. They induce all six permutations of the three matchings. The kernel acts by inner automorphisms, since the outer group of $D_4$ permutes the three arms of the diagram.

Write $M_{ij}$ for the product of representation $i$ on $L$ and $j$ on $R$. Number the matchings by the common nonzero two-bit difference of their two edges inside the block, with the consecutive matching first. The four-element supports of sum zero crossing the blocks consist of one edge on either side with the same difference. Thus
$$
      \mathfrak e_8=\mathfrak k\oplus M_{11}\oplus M_{22}\oplus M_{33},
          \qquad
      \mathfrak s=\mathfrak k\oplus M_{11}.
$$
Here $248=56+3\cdot64$. The roots give both the weights and their multiplicities. Simultaneous triality preserves the full root system. Independent trialities act on the cochains restricted to $\mathfrak k$.

Let $Q'$ average over the two independent triality groups. After subsequently restricting to $\mathfrak h$ and applying $Q$, the result is the original eight-factor average. Already at the $Q'$ stage the tree and hexagon proof of [(1)](README.md#counting-the-off-diagonal-loops) gives
$$
 Q'(T_{\mathfrak e_8}H_8)|_{\mathfrak k}
    =\mathcal T'(U),\qquad
 \mathcal T'(U)=Q'\left(3(T_{\mathfrak s}U)|_{\mathfrak k}
                                  -2T_{\mathfrak k}(U|_{\mathfrak k})\right).
$$
The three paths through $M_{ii}$ have the same average by simultaneous triality. The reflection averaging $H_8|_{\mathfrak s}$ can be taken inside one of the two blocks. A single derivative in the complement vanishes by the central sign on the vector representation in that block.

## The two separate triality components

Write $P_{11}=Z|_{\mathfrak k}$ and transport it by independent trialities to $P_{ij}$. This is well-defined since the stabilizer of the two vector representations acts by orthogonal changes of basis. Define
$$
 P^L_i =\tfrac13\sum_jP_{ij}-\tfrac19\sum_{a,b}P_{ab},\qquad
 P^R_j =\tfrac13\sum_iP_{ij}-\tfrac19\sum_{a,b}P_{ab}.
$$
Use the same projections for $C$ and for the anomaly
$$
               B_{11}=3 A_{\mathfrak s}|_{\mathfrak k}-2 A_{\mathfrak k}.
$$
The actual $H_8|_{\mathfrak k}$ is invariant under simultaneous triality. Averaging on one block alone therefore makes it invariant on both blocks. Either of the two differences kills it and all its independent translates, including the reflection average. Consequently
$$
                         d P_i^L=-C_i^L,\qquad d P_j^R=-C_j^R .
$$
Each difference transforms by the two-dimensional standard representation on its own block and trivially on the other. When $C=0$ the two cochains are closed for the sum of the two gauge differentials and transport.

## Exact factorization

In the [ordered hexagon convention](../../../../type-i/gravity/#ordered-wheel), write $p=\operatorname{tr}R^2$ for the tangent Jacobian polynomial. Use $T_{d,i}^L$ for the trace of the $d$th power of the left gauge argument in its representation $i$, and similarly on the right. Write $\Delta T_{d,i}^L=T_{d,i}^L-\sum_a T_{d,a}^L/3$. On the four left Cartans let the two eigenvalues of the doublet on factor $a$ be $\pm u_a$. All sums below are within that block. Then
$$
 \begin{aligned}
 T_2^L &=4\sum_a u_a^2,\\
 T_{4,i}^L &=4\sum_a u_a^4+24\sum_{ab\in i}u_a^2u_b^2,\\
 T_{6,i}^L &=4\sum_a u_a^6+60\sum_{ab\in i}u_a^2u_b^2(u_a^2+u_b^2).
 \end{aligned}
$$
The quadratic trace is independent of $i$ and equals the restriction of the kinetic form on the diagonal, since the adjoint trace on $D_4$ is six vector traces at degree two and the three complementary modules add $3\cdot8$ more. For each matching
$$
 \left(\sum_c u_c^2\right)\sum_{ab\in i}u_a^2u_b^2
 =\sum_{ab\in i}u_a^2u_b^2(u_a^2+u_b^2)
      +\sum_{a<b<c}u_a^2u_b^2u_c^2.
$$
Each triple contains one edge. Subtracting the mean gives
$\Delta T_{6,i}^L=(5/8)T_2^L\Delta T_{4,i}^L$.
This polynomial identity on a Cartan holds on the full algebra by invariance and density of semisimple elements.

Write $C_d$ temporarily for the trace of the $d$th power in $M_{ij}$. The left differences of its sixth and fourth traces are
$$
 \begin{aligned}
 \Delta_L C_6
   &= 8\Delta T_{6,i}^L+15T_2^R\Delta T_{4,i}^L
     =(5 T_2^L+15 T_2^R)\Delta T_{4,i}^L,\\
 \Delta_L C_4 &=8\Delta T_{4,i}^L.
 \end{aligned}
$$
All odd traces vanish. No trace through degree six contains two differences because each needs degree four. The open polynomial through these terms is $C_6/2-5p C_4/8$ plus terms depending only on dimension and $C_2$. In $B_{11}$ the smaller-theory anomaly cancels against the sum of the three diagonal module wheels by the order-one exceptional identity. The characteristic polynomials for the two components are exactly
$$
 \begin{aligned}
     B^L_i &\longleftrightarrow \tfrac{15}{2}(T_2^L+3T_2^R-2p)\,\Delta T_{4,i}^L,\\
     B^R_j &\longleftrightarrow \tfrac{15}{2}(T_2^R+3T_2^L-2p)\,\Delta T_{4,j}^R.
 \end{aligned}
$$
They take the same determinant, polarization and $-\hbar/(2\pi i)^5$ as the [initial equations](../initial.md#order-one). In particular $B_{ij}=B_i^L+B_j^R$. This uses the mixed gauge and gravitational terms as well as the pure gauge term.

Averaging the bracket over the nine choices and using $\sum_i B_i^L=\sum_j B_j^R=0$ now yields
$$
 \begin{aligned}
 Q'(T_{\mathfrak e_8}H_8)|_{\mathfrak k}
   &=\mathcal T'(C)-d\mathcal T'(Z)\\
   &\quad-\tfrac13\sum_i\{P_i^L,B_i^L\}_{\rm op}
          -\tfrac13\sum_j\{P_j^R,B_j^R\}_{\rm op}.
 \end{aligned}
$$
The two sums exchange under block interchange. They therefore give identical answers after restriction to the eight simple factors and averaging there.

## Counts for the eight-factor observation

Consider the left sum and let $x, q_L, q_R$ count vectors and the two sets of gauge letters in $P_i^L$. Thus $x+q_L+q_R=19$. After the bracket, retaining all eight active frame factors requires at least eight gauge letters in each block. The complete inequalities are

| Factor multiplying $\Delta T_{4,i}^L$ | Contracted block | Output vectors | $q_L$ | $q_R$ |
|---|---|---:|---:|---:|
| $T_2^L$ | left | $x$ | $\ge4$ | $\ge8$ |
| $T_2^R$ | left | $x$ | $\ge6$ | $\ge6$ |
| $T_2^R$ | right | $x$ | $\ge4$ | $\ge8$ |
| $p$ | left | $x+2$ | $\ge6$ | $\ge8$ |

For example the second row leaves $q_L+2,q_R+2$ letters. The last row leaves $q_L+2,q_R$. At five output vectors one needs at most **eight** left letters in every row. The projection $P_i^L$ is invariant under the reflection fixing representation $i$, so it is orthogonal in that realization. Its ordinary traces through eight letters on the left have no relations by the [disjoint rotation test](../projection.md#the-only-possible-failure-of-the-stable-colour-projection). At eight letters the outgoing gauge differential still reaches the first possible relation. At fewer output vectors the bound on the left can increase. Thus these counts alone do not prove the bracket a boundary.

The [replay](triality.py) checks the module supports, both factorizations on every monomial, and the counts. Run `python3 -IB triality.py | cmp - triality.log` here.
