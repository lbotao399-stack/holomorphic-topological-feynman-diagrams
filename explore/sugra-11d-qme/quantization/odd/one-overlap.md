# A nonzero obstruction to gluing the rank-one primitives

Keep the [rank-one support](one-cubic.md), with $f=0$ and first-jet map rank one, at principal weight twenty. Use the two cubic opens
$$
               U=\{\Delta(Q_3)\ne0\},\qquad
               V=\{I_4(Q_3)\ne0\}
$$
of the [affine descent](one-quartic.md). On their union,
$$
  \boxed{\displaystyle
       \dim H^{15}_{f=0,\,{\rm rank}(A)=1}
         (U\cup V,\mathfrak{sl}_5)_{20}\ \ge\ 1516 .}
 \tag{1}
$$
This is a lower bound on the intermediate supported open. There is no lower bound here on its image in ordinary cohomology. A prescribed physical class would still need to reach this part of the support and have nonzero image after all connecting maps.

In particular the locus $I_4=0$ with a nonzero positive-degree sextic invariant $I_6$ is already in $U$. Indeed in the singular presentation $w q(u,v)+g(u,v)$ the [quartic contraction](one-points.md#affine-parameters) is nonzero for rank-two $q$. For $q=u^2$ or $0$, determinant-one weights $(2,1,-3)$ on $(u,v,w)$ send every monomial to zero in the limit. All positive-degree invariants vanish there.

Use $H^i$ below for the relative groups with the stated support and weight. Mayer–Vietoris injects
$$
           H^{14}(U\cap V) \big/
             \big(\operatorname{im}H^{14}(U)+\operatorname{im}H^{14}(V)\big)
                   \ \hookrightarrow\ H^{15}(U\cup V).
 \tag{2}
$$
In fact this is an isomorphism by the two chart calculations. We bound the cokernel from below using only the first three lengths in degree fourteen.

## The pencil and the frame action

Let $P$ be the three-dimensional space of linear polynomials in $y$, and $P_i=\operatorname{Sym}^i P$. The Hesse pencil $\mathcal H\subset P_3$ consists of
$$
     Q_3=A(y_1^3+y_2^3+y_3^3)+B y_1y_2y_3 .
$$
Here $A,B$ are pencil coordinates only. Its singular members are the four zeros in $\mathbb P(\mathcal H)$ of
$$
                       D(A,B)=A(B^3+27A^3).
$$
This follows from the three gradient equations. They are triangles, as is seen from the factorization of $u^3+v^3+w^3-3uvw$ and diagonal rescaling. The quartic is nonzero at each triangle and zero at the Fermat member, since four pure cubes cannot give four occurrences of each variable. The inverse images of $U,V$ form a two-affine cover of the pencil line.

We specify the finite group used to descend the smooth calculation. In $SL(P)$ take the cyclic permutation of the variables, the diagonal matrix with entries $1,\omega,\omega^2$, and the matrices
$$
      \xi^{-1}\operatorname{diag}(1,1,\omega),\qquad
      \frac1{\omega-\omega^2}
        \begin{pmatrix}1&1&1\\1&\omega&\omega^2\\1&\omega^2&\omega\end{pmatrix},
       \qquad \xi^3=\omega ,
$$
where $\xi$ has order nine. Denote their group by $\Gamma$ and the character $\det\mathcal H$ by $\delta$. The four generators preserve the pencil by substitution. One obtains
$$
                   D(\gamma Q_3)=\delta(\gamma)D(Q_3),\qquad
                   \delta^3=1 .
$$
For the last generator the two coefficients become $(3A+B,18A-3B)/(\omega-\omega^2)^3$. For the preceding one they become $(\omega^2 A,B)$.

Here are details justifying passage to the pencil. Embed a smooth cubic with a flex origin by the divisor of three times that origin. Its translations by the three-torsion points form a projective group of order nine. Every nonidentity element has three distinct eigenlines, since a repeated eigenvalue would give a line of fixed points meeting the curve. Diagonalize one such element. A second independent one must cyclically permute its eigenlines, since a diagonal group of order nine and exponent three in the projective diagonal torus would contain a repeated eigenvalue. Diagonal rescaling puts this second element in permutation form. The defining cubic is invariant under both displayed lifts. Indeed the coordinate points and the point $[1:1:1]$ are fixed points of the respective lifts and lie off the curve, forcing eigenvalue one. This gives exactly $\mathcal H$.

Conversely on every smooth member the diagonal and cyclic generators give the translations. Their nonidentity projective products have fixed points only among the coordinate points and points with all three cubes equal and nonzero. The latter would force $B^3=-27A^3$ on the cubic. A fixed-point-free automorphism of an elliptic curve is a translation, since a nonzero endomorphism of the curve is surjective. Every projective transformation between smooth members therefore normalizes this nine-element group. Its projective centralizer is the group itself, by simultaneous commutation up to scalars with the diagonal and cyclic generators. The action on it preserves the commutator of lifts, a nondegenerate alternating pairing over $\mathbb F_3$. Hence the normalizer has order at most $9\cdot24$, and its lift to $SL(P)$ has order at most $648$. The [replay](one-overlap.py) already finds $648$ distinct products after reduction, giving equality.

The orbit map from the linear group times the smooth pencil is smooth and surjective. For the derivative, the eight traceless directions span the complement of $\mathcal H$ in $P_3$. Their map is injective by the finite stabilizer, and they have no trivial character under the nine-element translation group since the commutant of its lifts consists of scalars. The pencil directions supply the two remaining dimensions. Thus descent of regular sections on the smooth opens is equivalent to the central homogeneity and $\Gamma$ invariance on the pencil. Indeed any two frames there differ by a scalar times an element of $\Gamma$ by the normalizer argument. For the chart containing triangles we will need only regular restriction to the pencil.

## The three lengths

Use the [weighted frame](one-cubic.md#coordinates-and-the-weighted-filtration), with $Q_2,Q_1$ and $Q_3$ all counted as base. Write $N,M$ for the normalized quadratic and linear parameters in
$$
                        Q=Q_3+zN+z^2M .
$$
The three translations in $y$ remove the three gradients in the first quadratic potentials. The supported quadratic directions with $dz$ then form
$$
         (P_2\oplus zP)\big/\{(\partial_a Q_3,z\partial_a N):a\in P^*\}.
 \tag{3}
$$
Here $\partial_a$ is the constant derivative given by $a$. This space has subspace $zP$ and quotient $J=P_2/\partial Q_3$. The three constant potentials with $dz$ give $P$. Denote the Laurent dual multiplicities in $P,J,zP$ by $f,r,t$, respectively, excluding simple poles. In this section $f$ counts extra powers only. Use $\eta_0$ for the dual of the $z$ translation.

The spatial weights after the four translation residues and the nine passive supports are $E=59,L=69/2$ in degree fourteen. The simple poles contribute $48,69$ and $\eta_0$ contributes $-9,3/2$. Thus in the component with only $\eta_0$ the scalar budgets of the [triangle weight table](triangle.md#the-weights) are $5,8$. Let $q$ count ordinary scalar slots outside the base minus the extra Laurent powers. Length for this component is $q+1$ up to the common simple-pole shift. A positive slot of potential degree $n\ge4$ costs $n-3$ and a low dual costs $2,1,1$ respectively. At $q\le-3$ the complete list is
$$
 \begin{array}{c|c|c|c}
    q & f & r+t & \text{ordinary slots outside the base}\\ \hline
    -5&0&5&0\\
    -4&1&3&0\\
    -3&2&1&0\\
    -3&0&4&\text{one degree-four potential}.
 \end{array}
 \tag{4}
$$

We explain why these are the leading cohomology slots, including at a triangle. On the smooth open this uses the [linear calculation](one-cubic.md#linear-calculation-at-the-weighted-form). Near a triangle use the [formal pairs](triangle-nonlinear.md#computing-the-required-higher-actions) before taking cohomology. The linear splittings at $Q_3=y_1y_2y_3$ continue in the completion by inversion of their blocks, now treating the cubic parameters as coefficients. This respects length outside the cubic base. One can complete $N,M$ as well since their negative $L$ bounds all their powers in each fixed weight. The resulting ordinary form slots are pure potentials. With ghosts zero their mutual wedge vanishes, so the preserving differential acts by the linear vector variations of the base only.

For clarity, with $s$ exterior factors including the translation the first weight equation is $4C-5s=11$ in degree fourteen, using $c=-1$ for $\eta_0$. Thus $s=1,5,\ldots$. At $s=5$ the cheapest five vectors cost $-1+1+1+2+2=5$ against $C=9$, leaving at most four extra Laurent powers. This length is already positive. Every four further vectors increase the cost by more than five. On the smooth open the available list is smaller. For $s=1$ the only other possible vector at lengths through $-2$ is the pair of current coordinates for $L_{0,1}$ at a triangle. They have cost one and allow three low duals at most. Their components are determined by the $\eta_0$ projection below.

On the adjoint page the translation is multiplication by
$$
                        T=N\cdot r+2M\cdot t .
 \tag{5}
$$
In this formula $r,t$ are the dual-variable triples in any split frame of (3). The contractions use the quadratic and linear potential coordinates. Translation differentiates $Q$ in $z$ and leaves $Q_3$ fixed at this step. The multiplier is injective. Projection to the $\eta_0$ coefficient modulo $T$ is injective on this one-vector cohomology. In fact if this coefficient is a multiple of $T$, subtract the corresponding scalar differential. Closure of the remaining vector terms forces each to vanish by injectivity of $T$. Conversely the scalar multiples in (5) are the projections of precisely the needed degree-thirteen boundaries. No earlier-page incoming differential can remove the smooth profiles in (4). The scalar source has injective translation on the preserving step, and a source with more vector factors cannot map to a one-vector term. After the pairs, the scalar variation starts with one ghost and the vector variation with two, since the pure potentials wedge to zero.

On the smooth overlap every adjoint class in (4) lifts to a full cycle. Indeed the only degree-fifteen adjoint profile has three ordinary tests and two vectors with no extra poles, hence length five here. It cannot be reached from these lengths by the first increase. It is exhausted at that step by the [marked degree-six test](one-cubic.md#removing-the-last-profile). Later obstructions therefore vanish. The outside-base filtration is finite at fixed weights. This lifting argument is on the affine smooth overlap, including its localized base and exact frame invariants.

## The fourth-degree test

Write the ordinary slot as $z^{4-b}P_b$, $1\le b\le4$. Filter a functional by its least nonzero horizontal degree $b$. A shear $y\mapsto y+az$ changes a polynomial only by terms of smaller horizontal degree, so a functional supported in degrees at least $b$ retains this property.

At $R=x^2/2+Q(z,y)$ a pure-potential vector variation at this order has $z$ component $u z^2$. Indeed the horizontal differential of that component must wedge to zero with the horizontal differential of $R$. Horizontal division and the weights then give the stated component. Setting the $x$ dependence of the potential variation to zero fixes the $x$ component to $-u z x$. The $y$ component is a quadratic vector $Y$ in $z,y$ with $\operatorname{div}_yY=-uz$. The potential variation is
$$
                   YQ+u z^2\partial_z Q+2u z Q .
 \tag{6}
$$
For the least horizontal degree of a functional the relations at that degree are first computed with $Q_3$ alone. The other terms in each variation have smaller degree. In degree two the relations are the three gradients. In degree three they are the traceless linear variations and the radial direction supplied by $u$. For degree four they are the derivatives along divergence-free quadratic vectors in $y$.

On the smooth locus the ranks of these three blocks are $3,9,12$. For the last block there are fifteen divergence-free quadratic vectors. Those killing $Q_3$ are the three cross products of its gradient with constant vectors by the regular-sequence relations on the gradient. Each prolongs to the corresponding cross product for $Q$. Hence the lower-degree terms give no extra constraint and every leading functional subject to the indicated block lifts. Equivalently use the triangular matrix (6) with the three kernel columns prolonged. In one-vector cohomology these are the ordinary dual test spaces modulo (5). In fact the vector equations on the coefficient of $\eta_0$ impose annihilation of (6) modulo $T$. On the smooth base the image is a subbundle by these ranks, so representatives can be chosen in its actual annihilator. The translation does not act on the fourth-degree coefficients in this preserving differential.

Let $\mathcal O(-1)\subset\mathcal H$ denote the tautological line. The gradient map $\mathcal H\otimes P^*\to P_2$ is an isomorphism, since the six displayed gradients of the two basis cubics are independent. Consequently
$$
         J=\mathcal O(1)\otimes\delta P^*,\qquad
         \det J=\mathcal O(3).
$$
Here a character next to a representation denotes a tensor product. The degree-three quotient on the smooth pencil is $\mathcal H/\mathcal O(-1)$ by the traceless variation argument above. The four **dual** test spaces used for the leading terms on the pencil line are
$$
 \begin{array}{c|c}
    b&\text{bundle of test functionals}\\ \hline
    1&P^*\\
    2&\mathcal O(-1)\otimes\delta^{-1}P\\
    3&\mathcal O(-1)\otimes\delta^{-1}\\
    4&\mathcal O(-3)\otimes\delta^{-1}P^* .
 \end{array}
 \tag{7}
$$
For the last line define the map on quartics by the following values, for any permutation $(i,j,k)$ of the three axes.
$$
 \begin{array}{c|c}
 y_i^4 &(B^3+54A^3)y_i\\
 y_i y_j^3 &27A^3 y_i\\
 y_i^2 y_j y_k &3AB^2 y_i\\
 y_j^2y_k^2 &-9A^2 B y_i
 \end{array}
$$
It kills the horizontal curls in (6) at $Q_3$ by direct substitution. Its value on $Q_3y_i$ is $4D(A,B)y_i$. Thus on the smooth locus it identifies the quotient with $P$ with character $\delta$ and twist three. Equivariance follows from this value on the spanning classes $Q_3y_i$. The formula is surjective even at each triangle, since its first two coefficients have no common projective zero. This proves (7) for the regular extension of the smooth test spaces.

## Regularity of the leading coefficients

The image from $V$ in (2) can be smaller than all regular sections in (7). The needed assertion is that it cannot supply principal parts of leading coefficients at the triangles.

Work at one triangle with $B=1$, $A$ the local pencil parameter. Use the formal slice of the [triangle calculation](triangle.md#slice-and-linear-homology) and then put the three smoothing parameters equal to $A$. The quadratic complement is spanned by $y_i^2$ and the linear one by $y_i$. A regular class restricts to a formal cochain there. In the lengths (4) the $\eta_0$ projection modulo (5) takes values in a free module over $\mathbb C[[A]]$. Indeed $T$ is independent of $A$, with a unit leading monomial, and the projection is injective on the preserving cohomology as shown above. If a lower length vanishes in the smooth restriction, it already vanishes on this formal leading step. Subtract its preserving primitive by a full differential and proceed to the next length. In this argument there is no incoming higher differential on the punctured smooth restriction in these lengths, by the same translation injection. Thus vanishing of a leading cohomology class on the puncture is precisely what is required for the subtraction.

For the fourth-degree test one can also see the extension directly. Use the twelve pure axis coefficients $z^{4-b}y_i^b$ of the triangle calculation. The two remaining vectors $z\sum_{\substack{i=1,2,3\\\text{horizontal axes}}}\ell_i y_i\partial_{y_i}$ with $\sum_{\substack{i=1,2,3\\\text{horizontal axes}}}\ell_i=0$ impose equality, modulo $T$, of the three expressions
$$
             M_i u_{i,1}+2N_i u_{i,2}+3A u_{i,3},
$$
where $u_{i,b}$ are the coefficients of the functional. This is the exact variation of the cubic and requires no division by $A$. If the lower $b$ coefficients vanish on the puncture they vanish integrally modulo $T$. Thus at $b=3$ only the common functional remains, and the degree-four test is regular in the basis of the last line of (7), whose coefficient $1+54A^3$ is a unit here. The degree-two complement and the degree-three pencil quotient also use unit coordinates at this triangle. This proves the assertion at each triangle by the frame action. It applies after taking leading coefficients at the successive lengths, even if the original representative had lower-length terms.

There is a final triangular change of frames within the low slots. Use the filtration by $r+m$ with smaller values first, where $m$ counts powers of the linear base $M$. Changing the quadratic splitting translates $y$ by $az$ with $a$ linear in $N$. It changes $M$ by a quadratic function of $N$ and changes a lifted quadratic low dual by a linear low dual with coefficient linear in $N$, by (3). Both changes lower $r+m$. The leading transformations are those of $J,P$ and their duals. Both terms of $T$ raise $r+m$ by one, with injective leading multiplication. Thus the associated graded quotient is given by exactly the same multiplication. This filtration is used after the horizontal-degree filtration in (7).

These arguments give an upper bound by regular sections for both chart images at every successive leading step. On the smooth overlap the entire graded spaces of regular sections are attained. The vector bundle splittings and lifts used above can be made on the affine overlap of the pencil, with finite group averaging, and descended by the smooth frame map. The finite weight and filtration arguments are those of the [affine chart](one-quartic.md#the-base-and-the-two-completions).

## Invariant Euler characteristics

Here is the full enumeration of the graded spaces. Let $v=0$ if there is no fourth-degree test, in which case put $b=0$. Otherwise $v=1$ and $1\le b\le4$. Write $n,m$ for the degrees in $N,M$ and put $u=0$ for the middle terms, $u=1$ for the subtracted translation multiples. The two budgets, length and total signed scalar count $q'$ are
$$
 \begin{aligned}
       2f+r+t+v+u&=5,&
       n+2m&=8-u+t-v(4-b),\\
       q&=v-f-r-t-u,& q'&=v-f-r-t+n+m .
 \end{aligned}
$$
Keep $-5\le q\le-3$. In the translation source the multiplication lowers outside-base scalar length by one and preserves $q'$.

The central homogeneity in $Q_3$ is $5-q'$. Indeed under the frame torus $(3,-6,1,1,1)$ the simple poles and $\eta_0$ have weight $66$ in total. For the middle terms the remaining contribution is
$$
          (7b-30)v-10n-17m+5f+4r+11t .
$$
The sum is $15-3q'$ by the budgets, and $Q_3$ has weight $-3$. For the source omit the six units of $\eta_0$, giving the same homogeneity by the source budgets. The determinant of the simple pole bundle supplies $\det J=\mathcal O(3)$, the other determinant factors being trivial for $\Gamma$. Thus each term on the pencil is
$$
 \mathcal O(8-q')\otimes
 \operatorname{Sym}^f P\otimes\operatorname{Sym}^r J\otimes
 \operatorname{Sym}^t P\otimes\operatorname{Sym}^n J^*\otimes
 \operatorname{Sym}^m P^*
 \otimes\text{the test in (7)} .
$$
For $b=0$ omit the test. The twist is $l=8-q'+r-n-d_b$ with $(d_0,d_1,d_2,d_3,d_4)=(0,0,1,1,3)$. The multiplication (5) relates equal twists and is injective, so subtract its source with the same twist.

For twist $l\ge0$ use $\operatorname{Sym}^l\mathcal H^*$ in degree zero. For $l\le-2$ use $\delta\operatorname{Sym}^{-l-2}\mathcal H$ in degree one by duality. Twist $-1$ contributes neither. The [character calculation](one-overlap.py) averages over $\Gamma$. Reduction at the prime $1000000009$ evaluates the ninth root exactly and all group denominators are invertible. The sum of the dimensions before averaging with absolute signs is at most $4145870$, so the integer answers are recovered uniquely. The [output](one-overlap.log) gives

| $q$ | graded $h^0$ | graded $h^1$ | difference | contributions to the difference at $b=0,1,2,3,4$ |
|---:|---:|---:|---:|---|
|$-5$|1677|1198|479|$479,0,0,0,0$|
|$-4$|738|485|253|$253,0,0,0,0$|
|$-3$|2833|5081|$-2248$|$36,810,271,-103,-3262$|

Finally truncate the overlap group to these lengths, and give each of the two images its induced filtration in this truncation. At a graded step the overlap is the full invariant section space on the intersection. The two images are subspaces of restrictions of regular invariant sections on the respective pencil opens. Their difference map has cokernel of dimension at least the graded $h^1$ by the two-affine Čech sequence, and kernel of dimension at most the graded $h^0$ since both restrictions are injective. When the filtered map is reconstructed, each cancellation at an earlier step can remove at most one cokernel dimension per kernel dimension. This follows by the exact kernel and cokernel sequence for each successive extension of the filtered map. It also holds if one of the graded cokernels is infinite. Hence the dimension in (2) is at least
$$
                      1198+485+5081-1677-738-2833=1516 .
$$
This proves (1).

Run `python3 -IB one-overlap.py | cmp - one-overlap.log` in this directory.
