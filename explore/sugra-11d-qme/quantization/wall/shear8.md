# Scalar and one-vector transport at determinant order eight

Let $q$ count the positive gauge jets and $h$ the positive vector jets. Take integrated coefficients with $40+h$ holomorphic derivatives. Use ordinary colour types and their transposes on the odd gauge arguments. The following are **upper bounds** on the number of colour types supporting $H^h(d_X)$.

| $q$ | $h=0$ | $h=1$ |
|---:|---:|---:|
| 18 | 4 | 21 |
| 19 | 8 | 31 |
| 20 | 15 | 72 |
| 21 | 42 | 122 |

The [enumeration](shear8.py) gives the [individual lists](shear8.log). The transport tests commute with projections on finite permutation modules, so these bounds also apply in any ordinary colour kernel or cokernel. They do not assert that any surviving type actually occurs.

## Restrictions on a scalar symbol

Use the [four-coordinate argument](straighten.md) at $n=8$. At a corner deletion $\rho$ of the ordinary shape, let $a$ be the first four entries of $\rho^\top$, padded by zeros. Put
$$
 m=q-1-|a|,\qquad d=m-1,\qquad
 \sigma=(8-a_4,8-a_3,8-a_2,8-a_1).
$$
A nonzero scalar requires $m>0$ and $a_1\le8$. In the [normalized equations](cubic.md#normalized-equations) on $d$ slots use the operators
$$
 D_k=\sum_{\text{slots }i} b_i^{k-2}\partial_i^k,\qquad k\ge2 ,
$$
where each product of derivatives in slot $i$ is polarized in arbitrary horizontal directions. These give necessary tests by sending the last vertical momentum to infinity in the original shear equations. Write *harmonic* for annihilation by all $D_2$. The first two column heights of a harmonic shape must sum to at most the slot dimension. Vanishing in a given shape for a common kernel of polarized operators implies vanishing in all larger diagrams containing it, by [separation of one horizontal tensor index](descendant.md#harmonics-and-a-pencil-of-vertical-momenta). The argument works for products of operators as well.

For harmonics killed by $D_3$, use the [complementary-column argument](cubic.md#complementary-columns) whenever $d$ is even and at least four columns have height $d/2$. We also exclude the following diagrams and all diagrams containing them.

| $d$ | Killed by $D_3$ | Killed by all products of two $D_3$ |
|---:|---|---|
| 5 | $(5,5)$ | |
| 6 | $(5,4,3),(5,5,2)$ | $(5,5,4)$ |
| 7 | $(5,5,5),(5,5,3,1)$ | |
| 8 | $(7,6,6)$ | |
| 9 | $(5,5,5,5)$ | |
| 10 | $(6,6,6,6)$ | |

The last three dimensions use the [isotropic Grassmannian tests](planes.md). For seven slots the argument below proves the weaker $(5,5,4,1)$ first, then the [quartic calculation](skew8.md#the-quartic-component) establishes the two listed types.

The five-slot calculation is [here](descendant.md#the-three-taller-colour-shapes). For six slots use the [integer calculation](sixslot.cpp) with metric $(1,1,1,-1,-1,-1)$ and cubic weights $1,\ldots,6$. These simultaneous coefficients are a specialization of the normalized equations after extending scalars. Equivalently take the first six vertical weights $v_i=\epsilon_i/i^2$ for slot signs $\epsilon_i$, let $v_7$ tend to infinity, and rescale the directional derivatives in these slots by $\epsilon_i i$. The harmonic dimension for shape $(a,b,c)$ with $c>0$ is
$$
 \frac{(p^2-q'^2)(q'^2-r^2)(p^2-r^2)}6,\qquad
 (p,q',r)=(a+2,b+1,c).
$$
Use the [isotropic-frame columns](descendant.md#harmonics-and-a-pencil-of-vertical-momenta) $L_1^{a-b}L_2^{b-c}L_3^c$ of nested minors, now in the split six-slot space. Each frame consists of two blocks $I+A,I-A$ with $A$ skew, a right change of generators and an optional ambient reflection. All parameters lift directly to integers. On the single-cubic rows shift one slot simultaneously in the three horizontal rows by $t$ times an arbitrary triple and take the coefficient of $t^3$.

For $(5,5,4)$ shift the first horizontal row in slot $i$ by $t$ and the third row in slot $j$ by $s$. The shifted minors are $L_2+t\ell_i$ and $L_3+t m_i+s n_j+ts h_{ij}$, where the coefficients are obtained by replacing the shifted rows by the corresponding rows of the frame. After taking the coefficient of $s^3$ in $L_2L_3^4$ with these shifts and dividing by four, one gets
$$
 (L_2+t\ell_i)(L_3+t m_i)(n_j+t h_{ij})^3 .
$$
Take the coefficient of $t^3$ and sum over slot pairs with weights $ij$. The [ranks](sixslot.log) modulo $127$ are respectively $2560,3120,1430$, equal to the three harmonic dimensions. A full minor in each gives injectivity in characteristic zero for generic weights. Compile with C++17.

## Concentrating one cubic

For the seven-slot assertion let $X$ denote a derivative in slot one, $\delta=1/b_1$ and $R_k$ the remaining-slot operators. With $b_2,\ldots,b_7$ generic, take the first nonzero coefficient of a rational solution at $\delta=0$. Its highest first-slot degree $j$ is at most two by $X^3+\delta R_3$. The part of degree $j$ is harmonic on the other six slots, and has remaining shapes obtained by removing a horizontal $j$-strip from $\sigma=(5,5,4,1)$. Thus $j=0$ is impossible. For $j=1$ the only harmonic possibility is $(5,5,4)$, and for $j=2$ they are $(5,5,3),(5,4,4)$.

The cubic equations with independently labelled directions give
$$
 (X_i R_3(j,k,l)-X_j R_3(i,k,l))P=0 ,
$$
by taking the difference after one further first-slot derivative. Here $i,j,k,l$ in the equation label horizontal directions. Hence applying $R_3$ to the top part leaves a tensor fully symmetric in the $j$ first-slot indices and the three indices separated by $R_3$.

To see that this tensor vanishes, let $c(\lambda)$ denote the sum of column number minus row number over the boxes of $\lambda$. Use the invariant positive inner product on horizontal tensors. Project the remaining momentum indices to a fixed shape $\mu$. Write $\lambda$ for their type together with the separated triple. The transposition sum coupling one first-slot index to the remaining momentum indices has the same expectation as the sum coupling one index of the triple to them. The two expectations are weighted averages, with the same weights, of
$$
 \frac{c(\sigma)-c(\lambda)-\binom j2-3j}{j},
 \qquad
 \frac{c(\lambda)-c(\mu)-3}{3}.
$$
Indeed central transposition sums for the nested groups diagonalize simultaneously. The first group of $j$ indices is symmetric, and the $3j$ exchanges with the triple all act as the identity. The weights are squared norms of the intermediate $\lambda$ projections divided by the full squared norm. The first number is $-6$ for $j=1$ and at most $-7/2$ for $j=2$. The second is at least $-2$ since a three-strip in three rows has content at least $-3$. This contradiction proves annihilation by $R_3$. All listed six-slot shapes are excluded by the single cubic. This proves the seven-slot assertion.

## Higher shear tests

For a harmonic killed by both $D_3,D_4$ the [one-slot argument](cubic.md#removing-one-slot) gives slightly more. On a solution the normalized operators $A_k=X^k+\delta^{k-2}R_k$ vanish for $k=3,4$. Therefore
$$
 XR_3=\delta R_4,\qquad R_3R_3=-X^2 R_4 .
$$
The second identity follows by applying the first to one of the three first-slot derivatives in $A_3R_3$. All directions of the two cubics can be chosen independently. In highest first-slot degree $j=1,2$ the remaining harmonic part is killed by $R_3$. For $j=0$ it is killed by all products of two residual cubics. In particular in seven slots **every shape containing $(5,5,4)$** is excluded for the joint cubic and quartic equations. At $j=0$ use the six-slot doubled cubic. At $j=1,2$ the shapes $(5,5,3),(5,4,4),(5,5,2),(5,4,3)$ are excluded by the single cubic.

If all $D_k$ vanish, the same one-slot argument gives $X R_k=\delta R_{k+1}$ for all $k\ge3$. Thus at $j=1,2$ apply the full scalar test recursively. There is also a two-slot recursion. Set $b_1=b_2=1/\delta$ and use derivatives $X,Y$ in those slots. Specializing to equal weights cannot lower the kernel dimension. The [plane bound](cubic.md#a-two-plane-test) gives maximal plane degree $j\le5$. The remaining top part is harmonic in dimension $d-2$, with shapes obtained by deleting two horizontal strips of total size $j$.

For $j\ge4$ this part satisfies all the remaining shear equations. Indeed put $A_k=X^k+Y^k+\delta^{k-2}R_k$ for $k\ge3$. With two distinguished directions $i,l$, use
$$
 \delta^{2-k}\big(2 A_{k+2}-(X_i+Y_i)A_{k+1}(l)
                 -(X_l+Y_l)A_{k+1}(i)+(X_iY_l+X_lY_i)A_k\big)
$$
where $A_{k+2}$ uses both distinguished directions and all terms use the same other $k$ directions. In the limit this gives $(X_iY_l+X_lY_i)R_k=0$. Every mixed monomial of plane degree at least three in the result of $R_k$ must vanish. Its coefficient would be antisymmetric on every cross-pair and symmetric on the two indices in some common slot, inconsistent by composing the transpositions. The remaining pure parts of degree at least four are killed separately by the limiting plane cubic $X^3+Y^3$, since their images have positive degree in different slots. This proves the recursion.

## One vector

For a given corner deletion $\rho$, first test the scalar support of $\rho$ itself. If it is excluded, use the [integrated-to-point comparison](scalar-one.md#reduction-to-the-stabilizer) and the [quadratic Casimir test](h1/README.md#the-one-vector-test). At one vector the vertical degree is nine, greater than every box content of $\sigma$, so the same linear reduction holds. If $m=0$ there is no vertical degree. If $m=1$, the residual momentum space has dimension zero and the single nonlinear ghost cannot supply $\sigma$ since $|\sigma|\ge12$ and its width is at most eight. Also $a_1>8$ is impossible.

Retain a possible contribution when the full $\sigma$ satisfies the two-column bound in dimension $d$. Also retain one if, after removing a two-strip to obtain $\tau$ of at most $d$ rows, both of the following hold.
* $d+c(\sigma)-c(\tau)-1\le0$.
* There is a subdiagram $\xi$ of $\tau$ with $|\tau|-|\xi|$ even, satisfying the two-column bound in dimension $d$ and
$$
 2c(\sigma)+(d-1)|\sigma|=2c(\xi)+(d-1)|\xi| .
$$

Otherwise the quadratic part of the cocycle has a unique primitive over the field of vertical momenta. Subtract its full shear boundary there. Each residual ghost coefficient $A_k$ is harmonic and has momentum types obtained by removing a horizontal $k$-strip. If the preceding components vanish, the cocycle identity gives $D_l A_k=0$ for all $2\le l<k$. Use the preceding generic kernel tests on these coefficients. Here $D_l$ denotes the original, unnormalized shear. The normalized equations are used only to certify upper bounds for common kernels.

For $k=3,4$ there is an additional test on the outstanding momentum shapes $\lambda$. In $D_k A_k$ the two $k$-tuples are exchanged by the cocycle identity. Projecting as above to remaining shape $\mu$, the expectation of the sum of all transpositions between the two tuples is a weighted average of
$$
                    c(\sigma)-2c(\lambda)+c(\mu) .
$$
This is the [exchange calculation](descendant.md#the-cubic-compatibility-equation) with the intermediate projections left in place. In the symmetric square of the symmetric $k$th power the shapes are $(2k-2i,2i)$ for $0\le2i\le k$. Subtracting $2\binom{k}{2}$ from their contents gives minimum $-1$ at $k=3$ and $-4$ at $k=4$. If every candidate number is strictly smaller, $D_k A_k=0$ as well. Apply the corresponding single cubic or joint cubic and quartic exclusion. For instance the four seven-slot types
$$
 (6,6,5,5),\quad(6,6,6,4),\quad(7,5,5,5),\quad(7,6,5,4)
$$
are all removed this way at nineteen gauge letters.

Only **after** all residual coefficients vanish do we test the possible poles of the unique primitive. A leading pole must be invariant under every shear. At a divisor with nondegenerate quadratic metric this already contradicts the two-column bound on $\sigma$. At a rank drop the radical has dimension one. At $v_i=0$ use that coordinate as radical and delete it. At $\sum_i v_i=0$ use the all-ones radical and the complement in the linear kernel with last entry zero. In each case the remaining $m-1$ weights are generic. In the highest radical degree every shear acts on the remaining coordinates by just the ordinary reduced operator, since all terms involving a radical derivative lower that degree. Remove one horizontal strip of arbitrary size and apply the full scalar test there in dimension $d-1$. If all these possibilities are excluded there are no poles. The polynomial primitive has vertical degree eight by uniqueness, and the positive-jet and label projections apply as in the one-vector comparison. One successful corner deletion suffices.


For $(d,\sigma)=(8,(6,6,6,5))$ use the [two-component cubic comparison](skew8.md) and the subsequent polynomial argument instead. This excludes the six shapes $(a,b,1)$ with $a+b=18$ and $a\ge b\ge4$.
