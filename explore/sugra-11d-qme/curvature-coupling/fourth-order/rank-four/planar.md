# Eight planar momenta with all other tangent polarizations

Use the [rank-five test](fullrank.md), with the two lists now **separately balanced**, $l_j=0$. Allow any seven vector positions among the twelve. Each vector on a first-plane momentum is Hamiltonian in the first plane. Each vector on the four other momenta can be **any tangent vector**, annihilated by $e$ and transverse to its own momentum. All remaining waves are ordinary forms. **The projection of the fourth equation on this whole family is solvable.** For any scalar lift define $Z$ as in that test. Its projection belongs to a space of dimension at most six. The differentials of six explicit corrections vanishing on every four-plane span this space. These corrections preserve the puncture condition too. The argument uses existence of the scalar lift and does not compute its full coefficients.

## The planar insertion

The planar argument works at every curvature order $g\ge2$. Put $n=2g$. Call the four complementary positions high and the $n$ first-plane positions low. Use the momentum and form conventions in [the family](fullrank.md#the-family-and-the-ward-argument). In the four high positions expand each tangent vector into its first-plane part and a multiple of $u_{k_j}$, initially at nonzero $k_j$. Let $r$ count the first-plane Hamiltonians in the $n$ planar positions and $s$ the first-plane vectors among the four high waves. Then $r\ge3$ and $r+s\le5$ for a nonzero response. Indeed with at most one second-plane vector, use a Ward equation with $e\wedge a$ for a second-plane covector $a$ killing that vector. Change an ordinary slot to a transverse tangent vector on which $a$ is nonzero. Such a vector exists at generic momenta, since the high directions can be pairwise distinct. Only this one replacement contributes.

Polynomiality extends the resulting identities through the degenerate high lists. In fact, if some $k_j$ is nonzero, perturb the zero momenta transversely to their assigned vectors and put the balancing change at a nonzero $k_j$, varying its vector continuously to restore transversality. If all four vanish, four generic second-plane vector components admit perpendicular nonzero covectors summing to zero, by a linear relation of four generic directions in a plane with all coefficients nonzero. Scale that tuple to zero and use density in the vector components.

For the planar slot labels let $U$ and $V$ be the spaces of binary momentum polynomials with degrees at least three and two respectively. On
$$
 \Lambda^r U\otimes\mathrm{Sym}^{n-r}V
$$
the insertion $I$ evaluates the response after replacing each planar ordinary position in turn by its Hamiltonian vector, put first, and adds the results. Equivalently it is the Koszul differential for the inclusion $U\hookrightarrow V$ up to invertible factors from polarization. For the two balance equations take the quotient by the sums of the two planar momentum components. The insertion commutes with both sums.

**After balance, the insertion has zero homology at $r\ge3$.** Before balance split $V=U\oplus V_2$, with $V_2$ the binary quadratics. In the Koszul complex each generator in $U$ is paired with its own exterior generator. In fixed momentum degree only finitely many generators occur. The homology is concentrated at zero and equals $\mathrm{Sym}^n V_2$. Resolve balance by the Koszul complex of the two total momenta. In detail, before projecting by the permutation symmetries, the module is the external tensor product of $n$ single-slot ideals in two variables, cubed on Hamiltonians and squared on ordinary slots. Each ideal has depth one at its origin, by the finite-length quotient. The external product has depth at least $n$ at the joint origin, using one regular coordinate per slot. Off that origin some slot is locally free and its two momentum components can be eliminated. Thus the two equations are regular away from the origin. At each step any multiplication kernel is supported at the origin, where the remaining depth is at least $n-1>0$ before the second step. This proves regularity. Likewise the quotient embeds into balanced polynomials off the origin by elimination, hence everywhere since the depth there is at least $n-2>0$. This is the [single-slot argument](README.md#ward-equations-on-the-restricted-interaction) in dimension two.

Permutation projection is exact and commutes with the two total momenta. Taking balance first in the resulting double complex therefore computes the balanced insertion homology. Taking insertion first leaves only the zero row with exterior degrees zero through two. This proves the assertion at every momentum degree.

Use the constant form $e^2\wedge e^3$. It kills the first-plane vectors and the high ordinary forms. Each replaced high Hamiltonian gives $-h_j e$ modulo its momentum and hence a vanishing five-vector response. Therefore $IZ=0$ with these four high slots fixed.

Scaling the first plane gives planar polynomial degree
$$
 2(2g-2)+2r+s=2n+r+(r+s-4).
$$
The minimum is $2n+r$. If $r+s=4$, the term is at minimum degree, so an incoming insertion would require one additional degree and the response is zero. At $r+s=5$ an incoming term has to use only cubics and quadratics. For $r\ge4$ it contains at least five alternating binary cubics, which vanish. Only $(r,s)=(3,2)$ remains.

For this pair the incoming planar factor is a multiple of the determinant of four binary cubics times the matching of the remaining quadratic slots in [the rank-five test](fullrank.md). Denote that polynomial by $L$. Its uniqueness follows from the one-dimensional fourth exterior power and the unique symmetric scalar on an even number of quadratics. This reduction can be taken on invariants by reductivity. In detail $V_i$ denotes the binary forms of degree $i$, and $\mathrm{Sym}^{n-4}V_2$ contains only highest weights $2(n-4),2(n-4)-4,\ldots,0$, by subtracting consecutive weight multiplicities. It has no $V_2$, whereas the tensor of the two free first-plane vectors is $V_2\oplus V_0$. Consequently the two high first-plane vectors $v,w$ enter only by their ordered determinant $[v,w]$.

## The six high coefficients

Fix $g=4$ and order vectors as the three low Hamiltonians, $v,w$ in high slots zero and one, and $u_{k_2},u_{k_3}$ in slots two and three. Write the result as
$$
 (IL)[v,w]\,H(k,h).
$$
Here $[v,w]$ uses the first-plane ordered vector components and $H$ is the remaining polynomial in the four high momenta. The planar factor is nonzero at the three Hamiltonians at $(1,0),(0,2),(1,1)$ followed by the five ordinary positions at $(1,0),(0,1),(1,0),(0,1),(-4,-5)$. Only replacing the last one contributes, with four distinct cubic directions.

The polynomial $H$ has degree sixteen in $k$, since the determinant exponent is six and the two second-plane Hamiltonians each add two. It is linear in $h$ and invariant under adding one common linear functional of the $k_j$ to $h_j$, by a shear fixing $e$. Thus $H$ is divisible by
$$
 D=\det((k_j,h_j)_{0\le j\le2}).
$$
Indeed it vanishes for independent first two $k$'s and $D=0$, and this determinant of three independent triples is irreducible. The quotient is invariant under $SL_2$ of the second plane and has degree fourteen there.

Let
$$
 z_0=[k_1,k_2],\quad z_1=[k_2,k_0],\quad z_2=[k_0,k_1],\quad z_3=0.
$$
The quotient is homogeneous of degree seven in the three independent areas. Indeed, on each patch with one area nonzero, an $SL_2$ frame for that pair expresses the third covector by area ratios. Every triple of areas in that patch occurs. The resulting function on the three area coordinates is regular off their joint origin and so polynomial. Equivalently use $z$ modulo common shifts. For every permutation $(i,j,m,n)$ of the four high positions one has $[k_i,k_j]=\operatorname{sgn}(i,j,m,n)(z_m-z_n)$ by balance. Thus permuting the four wave labels permutes these coordinates with an extra sign, canceled in $H$ by the sign of $D$. Interchanging the first two high slots changes the signs of both the response and $[v,w]$. Interchanging the last two changes only the sign of the response. Hence the polynomial in $z$ is symmetric in zero and one, alternating in two and three.

It vanishes also at $z_0=z_1$. Indeed the two high second-plane Hamiltonians then have a common annihilator and the preceding $e\wedge a$ test applies using a low ordinary position. For generic such $k$, $D$ can still be nonzero. Thus the polynomial is divisible by $(z_0-z_1)^2(z_2-z_3)$. Writing
$$
 U=z_0+z_1-z_2-z_3,\qquad V=(z_0-z_1)^2,\qquad W=(z_2-z_3)^2,
$$
the remaining symmetric polynomial is a linear combination of
$$
 U^4,\quad U^2V,\quad U^2W,\quad V^2,\quad VW,\quad W^2.
$$

## Six independent boundaries preserving the four-plane solution

Use the six seeds in [the replay](planar.py). In each seed the three-index rows $(i,j,k)$ denote the volume coefficients of $F_i\wedge F_j\wedge p_k$, the four-index rows $(i,j,k,l)$ those of $F_i\wedge p_j\wedge p_k\wedge p_l$, and the last row the determinant of its five momenta. In the sixth seed the first row $(3,9)$ means the two ordered vector contractions $p_3(X_0)p_9(X_1)$. Multiply and polarize over all $11!$ assignments, retaining the exterior signs on vector arguments.

The first five seeds use eleven forms at momentum degree $4\cdot3+3\cdot4+5=29$. The last uses two vectors and nine forms at momentum degree $2+3\cdot3+3\cdot4+5=28$. In the last seed label zero occurs as a derivative in the row $(4,5,0)$ and in the final determinant. Label one occurs in $(10,1,3,8)$ and in that determinant. Every form position occurs once as a form and at least once more as a derivative. The code checks all the occurrence counts. Thus the seed weights are $2(29-11)-11=2(28-11)-9=25$ with the positive cutoffs.

The [tenfold product](../endpoint.md#fixed-positive-length) gives a strict primitive candidate at weight $35$ with zero puncture image. Its five-momentum determinant persists through every constant-form action, so this correction vanishes for all polarizations on the four-plane.

On the planar input above set $v,w$ to the two coordinate vectors. On a fused eleven-input list there are six vectors and five ordinary forms. Two ordinary forms wedge to zero and two fused high waves leave momentum rank at most four. Count positions from zero. For two vectors in positions $i<j$ use $(-1)^{i+j}$ times
$$
 p_j(u_i)u_j-p_i(u_j)u_i
$$
in front. For a vector and an ordinary form use $(-1)^{i+1}p_j(u_i)$ with the new ordinary form last. All merged momenta are the sum in the pair.

Here is the exterior calculation used by [the evaluator](planar.cpp). The five-momentum determinant already has one power of $h$. The entire six-vector response has degree one there, so elsewhere set $h=0$ and use the four-dimensional projections $q_i$. As in [the lift](lift.md#the-222-product-columns), the four mixed operators replace four of the six vectors by ordinary forms. For the two positions $i<j$ retained the coefficient is
$$
 C_{ij}=(-1)^{i+j-1}\det(u_{\widehat i,\widehat j}).
$$
Extend this matrix by antisymmetry and zero rows at the ordinary forms. It has rank two or zero by the complementary-minor identity. If $C_{mn}\ne0$, use $R_{i0}=C_{mi},R_{i1}=C_{ni}$, so that
$$
 C_{ij}=(R_{i0}R_{j1}-R_{i1}R_{j0})/C_{mn}.
$$
The code checks this identity entrywise.

For the six remaining operators let $f_A$ run through the lexicographically ordered four-dimensional two-form basis. Introduce exterior variables $\theta_A$ for those operators and $\eta_0,\eta_1$ for the two columns of $R$. In the test substitute
$$
 X_i=(\eta_0R_{i0}+\eta_1 R_{i1})u_i,\qquad \gamma_i=e
$$
at every position, with $u_i=0$ at the ordinary slots. Taking the $\eta_0\eta_1$ coefficient divided by $C_{mn}$ is exactly the signed choice of the two retained vectors.

The sign in the last seed can be fixed directly. Use the even derivation $T$ on the tests
$$
 T X_i=-\sum_{\substack{1\le A\le6\\\text{two-form basis}}}\theta_A
         (f_A\wedge q_i\wedge\gamma_i)^\sharp,
 \qquad
 T\gamma_i=\sum_{\substack{1\le A\le6\\\text{two-form basis}}}\theta_A\iota_{X_i} f_A .
$$
This uses the common negative of the [constant-form variations](../../third-order/constant-forms/ward.md#1-equations-on-the-seven-input-symbol) on all six operators. In the coefficient of all six $\theta$'s it gives the same result. Apply $\exp(T)$ to the seed. Up to the common sign $(-1)^{15}$ from collecting six exterior variables, the top coefficient implements the ordered product. The actions anticommute on the balanced polynomial and the $6!$ orderings cancel the exponential denominator.

Define $y_A(x)$ by $a(y_A(x))=\det(f_A,x,a)$, the four-dimensional volume coefficient, for all covectors $a$. Then $(f_A\wedge x\wedge e)^\sharp=-y_A(x)$, by moving the testing covector through three slots. In particular
$$
 (TX_i)_{\gamma_i=e}=\sum_{\substack{1\le A\le6\\\text{two-form basis}}}\theta_A y_A(q_i).
$$
In a doubled row $(i,j,k)$ let $w$ satisfy $a(w)=\det(q_i,q_j,q_k,a)$, and put $x=q_j-q_i$. With one changed potential the row is its change at $j$ minus its change at $i$, evaluated on $w$. Define
$$
 \begin{aligned}
 a_d&=\sum_{\substack{1\le A\le6\\\text{two-form basis}}}
      \theta_A f_A(R_{jd}u_j-R_{id}u_i,w),\\
 b&=\sum_{\substack{1\le A<B\le6\\\text{two-form basis pairs}}}
      \theta_A\theta_B\big(f_B(y_A(x),w)-f_A(y_B(x),w)\big).
 \end{aligned}
$$
The degree-two part of the doubled row, counting all eight odd variables, is
$$
 -\eta_0 a_0-\eta_1 a_1-\tfrac12 b .
$$
Indeed moving $\theta_A$ past $\eta_d$ gives the minus on the first terms. The second variation divided by two contributes $\theta_A\theta_B f_A(y_B(x),w)/2$ summed over ordered pairs, giving the displayed minus after antisymmetrizing.

Every doubled row needs at least degree two since unchanged potentials coincide. Every vector contraction needs at least degree one. The minima total eight for both kinds of seed. Thus no higher terms contribute and the three single rows retain their ordinary determinants up to a common sign. In the last seed each vector contraction $p_j(X_i)$ supplies
$$
 (\eta_0 R_{i0}+\eta_1 R_{i1}) q_j(u_i)
   +\sum_{\substack{1\le A\le6\\\text{two-form basis}}}\theta_A q_j(y_A(q_i)).
$$
Multiply the two linear expressions in the indicated order. This gives one degree-two row, which can also have a nonzero $\eta_0\eta_1$ coefficient.

The evaluator omits the factor $-1/2$ from each doubled row, replacing it by $2\eta_0 a_0+2\eta_1 a_1+b$. It takes minus the ordered top coefficient of the four degree-two rows, with the two $\eta$'s first, and divides by $C_{mn}$. For two separate $\eta$-linear rows the second $\eta$ passes one $\theta$. The $\eta_0\eta_1$ term of the vector pair requires no such exchange. This gives the relative minus in `combined`. Multiply by the three ordinary determinants and the full five-momentum determinant, and sum over the permutations. The omitted factors rescale each column by a nonzero number invertible modulo $127$.

## Rank and the adjusted lift

The first six lists of triples in `HIGH` give determinant $42$ modulo $127$ on the six high monomials including $DV(z_2-z_3)$. On the six actual boundaries the corresponding determinant with the stated column factors omitted is $52$ modulo $127$. In the sixth list
$$
 (1,0,0),\quad(0,1,0),\quad(-1,0,1),\quad(0,-1,-1)
$$
the last column gives $68$ modulo $127$ and the first five give zero in this field. The [recorded run](planar.log) checks three more lists against the interpolated coefficients, using checked integer arithmetic and $24$ fusions per list. Reversing the relative sign of the $\eta_0\eta_1$ contribution in the sixth column raises the rank of the augmented polynomial matrix to seven. This would violate the six-dimensional bound. Run `python3 -IB planar.py | cmp - planar.log` with python-flint and Clang.

The minor proves rank six over the rationals. For any lift with the prescribed four-plane scalar, solve for the combination of these six boundaries matching its residual on the six lists. Subtract the same combination of the six primitive candidates from the lift. The degree and insertion argument proves vanishing on the entire stated family. The correction preserves both the four-plane restriction and the puncture projection. The [shifted balance argument](imbalance.md) allows further first-plane components in the high positions. The unrestricted rank-five equation remains open.
