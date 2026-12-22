# Six-row types at twenty gauge letters

At determinant order eight the one-vector transport cohomology on twenty positive gauge arguments vanishes on
$$
             (a,b,1,1,1,1),\qquad a+b=16,\qquad a\ge b\ge4.
$$
This holds with arbitrary colour multiplicity. In particular it applies to the evaluation kernel without any cyclic rank assumption on these five types.

## A quadratic class tested by the cubic

Apply the [one-vector reduction](../shear8.md#one-vector). A corner deletion outside the first four columns leaves a shape excluded by the scalar test. Its first four column heights are $(6,2,2,2)$. In the [moving frame](../scalar-one.md#reduction-to-the-stabilizer) the vertical degree is nine, the number of residual functions is $19-12=7$, and eliminating the linear shear leaves six slots. The combined horizontal shape of the momenta and the shear ghost is
$$
                         \sigma=(6,6,6,2).
$$
First work over the field of vertical momenta. Write $D_k$ for the polarized degree-$k$ shear operators, $A_k$ for the corresponding components of the cocycle. Use the [quadratic Laplacian](../h1/README.md#the-one-vector-test) after taking orthonormal slot coordinates. For momentum type $\tau$ its constant term is twice $6+c(\sigma)-c(\tau)-1$, where $c$ is the sum of the box contents. Its other term is the sum of the adjoint squares of the momentum traces. The two-strip removals and constants are
$$
 \begin{array}{c|rrr}
 \tau &(6,6,6)&(6,6,5,1)&(6,6,4,2)\\ \hline
 \text{constant}&0&12&20 .
 \end{array}
$$
Thus the quadratic cohomology has just the traceless momentum type $(6,6,6)$, once in horizontal highest weight by Pieri. It is essential to test this class before subtracting a quadratic primitive.

By commutativity $D_3$ acts on quadratic cohomology. In the identity
$$
                         D_3 A_2=D_2 A_3
$$
keep the three directions of $D_3$ external. Project the residual quadratic cohomology onto horizontal type $(6,6,3,2)$. The right side is zero there. In the target the constants are $0,6,14,18,24$, with zero only on $(6,6,3)$. Hence the target at highest weight consists precisely of traceless tensors of that momentum type.

With the slot cubic variable, this projected map is a scalar multiple of ordinary contraction of three slot indices of the traceless tensor. Indeed under the full orthogonal group no two indices on either traceless tensor can be contracted together. All three cubic indices must therefore pair with source indices, by the difference in sizes. The remaining pairings span a single map by the horizontal three-strip rule from $(6,6,6)$ to $(6,6,3)$. This uses the full orthogonal group, retaining both special orthogonal constituents of the middle height. The horizontal coupling of the external directions is also unique by the three-strip rule from $(6,6,6,2)$ to $(6,6,3,2)$.

## The contraction coefficient

Choose a maximal isotropic frame in the complexified six-dimensional slot space. Let $M$ be the four-by-three matrix of horizontal momenta evaluated on that frame. Encode one symmetric quadratic ghost by degree two in a column $z$ of four commuting variables. Write $D=\det[M,z]$, and let $\Delta,R$ be the leading minors of $M$ of sizes three and two. Source and target highest polynomials are respectively
$$
                        \Delta^4 D^2,\qquad \Delta R^3 D^2 .
$$
The momenta are traceless by isotropy, with momentum column weights $(6,6,6)$ and $(6,6,3)$. Both polynomials are highest under the row raising operators and the raising operators on the first three columns, so the zero constants above put them in quadratic cohomology.

Take the slot cubic to be the cube of the third dual frame vector and the three horizontal directions to be the third row. Pair with the target on the dual isotropic frame. The induced monomial pairing has the product of the exponent factorials on its diagonal. With $M_{33}$ denoting the entry in row three and column three, adjunction gives
$$
 \begin{aligned}
 \left\langle\partial_{M_{33}}^3(\Delta^4 D^2),\Delta R^3 D^2\right\rangle
 &=\left\langle\Delta^4 D^2,M_{33}^3\Delta R^3D^2\right\rangle\\
 &=1008\cdot336\cdot120\,\left\langle\Delta^3,M_{33}^3R^3\right\rangle\\
 &=1008\cdot336\cdot120\cdot864\\
 &=35\,115\,171\,840 .
 \end{aligned}
$$
The successive determinant differentials give $1008\Delta^4D$, $336\Delta^4$, $120\Delta^3$. In the last pairing the coefficient of $M_{33}^3$ in $\Delta^3$ is $R^3$, and the norm squared is $3!\,3!\,4!$. These operations are also [checked by integer expansion](check.py). In particular projection onto quadratic cohomology preserves a nonzero contraction coefficient.

For the [normalized diagonal cubic](../cubic.md#normalized-equations) the ordinary contraction is injective on $(6,6,6)$ by [complementary columns](../cubic.md#complementary-columns), since it has six columns of height three. The unique three-strip removal is $(6,6,3)$. Thus the induced map on quadratic cohomology is injective there. The quadratic ranks are constant on nondegenerate metrics, so specialization gives injectivity for generic vertical momenta. The compatibility identity now forces the quadratic class to vanish.

## Polynomial exactness

The full shape violates the two-column bound in dimension six, so the quadratic primitive is unique. Subtract its full shear boundary. At degree three only the traceless type $(6,6,5)$ can remain. The [two cubic exchange values](../shear8.md#one-vector) are $-5,-9$, both strictly below $-1$, so $D_3 A_3=0$. Five columns of height three exclude this type. At degrees four, five and six the remaining harmonic possibilities are $(6,6,4),(6,6,3),(6,6,2)$ in turn. All are killed by the cubic after the preceding terms vanish, and each contains $(5,5,2)$, excluded by the [six-slot calculation](../shear8.md#restrictions-on-a-scalar-symbol). Higher degrees exceed the width.

A leading pole of the primitive must therefore be invariant under every shear. At nondegenerate metric the two-column bound again excludes it. On either kind of rank-drop divisor the [radical calculation](../shear8.md#one-vector) gives one of fifteen horizontal-strip removals in dimension five. Every one contains $(5,5)$ and fails the cubic test. Thus the primitive is polynomial, of vertical degree eight by uniqueness. Projection to positive arguments and to the specified label symmetry completes the integrated calculation.

Run **python3 -IB check.py | cmp - check.log** here for the [five corner deletions, constants, pairing and residual tests](check.log).
