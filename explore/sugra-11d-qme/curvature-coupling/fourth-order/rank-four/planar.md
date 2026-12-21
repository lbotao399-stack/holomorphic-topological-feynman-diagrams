# Eight planar momenta with all other tangent polarizations

Use the [rank-five test](fullrank.md), with the two lists now **separately balanced**, $l_j=0$. Allow any seven vector positions among the twelve. Each vector on a first-plane momentum is Hamiltonian in the first plane. Each vector on the four other momenta can be **any tangent vector**, annihilated by $e$ and transverse to its own momentum. All remaining waves are ordinary forms. The following reduction applies to a strict Ward symbol $Z$ vanishing on the four-plane as in that test.

## The planar insertion

The planar argument works at every curvature order $g\ge2$. Put $n=2g$. Call the four complementary positions high and the $n$ first-plane positions low. Use the momentum and form conventions in [the family](fullrank.md#the-family-and-the-ward-argument). In the four high positions expand each tangent vector into its first-plane part and a multiple of $u_{k_j}$, initially at nonzero $k_j$. Let $r$ count the first-plane Hamiltonians in the $n$ planar positions and $s$ the first-plane vectors among the four high waves. Then $r\ge3$ and $r+s\le5$ for a nonzero response. Indeed with at most one second-plane vector, use a Ward equation with $e\wedge a$ for a second-plane covector $a$ killing that vector. Change an ordinary slot to a transverse tangent vector on which $a$ is nonzero. Such a vector exists at generic momenta, since the high directions can be pairwise distinct. Only this one replacement contributes.

For the planar slot labels let $U$ and $V$ be the spaces of binary momentum polynomials with degrees at least three and two respectively. On
$$
 \Lambda^r U\otimes\mathrm{Sym}^{n-r}V
$$
the insertion $I$ evaluates the response after replacing each planar ordinary position in turn by its Hamiltonian vector, put first, and adds the results. Equivalently it is the Koszul differential for the inclusion $U\hookrightarrow V$ up to invertible factors from polarization. For the two balance equations take the quotient by the sums of the two planar momentum components. The insertion commutes with both sums.

**After balance, the insertion has zero homology at $r\ge3$.** Before balance split $V=U\oplus V_2$, with $V_2$ the binary quadratics. In the Koszul complex each generator in $U$ is paired with its own exterior generator. In fixed momentum degree only finitely many generators occur. The homology is concentrated at zero and equals $\mathrm{Sym}^n V_2$. Resolve balance by the two-term exterior directions of the two total momenta. This is a resolution on every term by the [single-slot depth argument](README.md#ward-equations-on-the-restricted-interaction), with $n\ge4$ slots and two equations. Permutation projection is exact. Taking insertion first instead leaves only the zero row with exterior degrees zero through two. This proves the assertion at every momentum degree.

Use the constant form $e^2\wedge e^3$. It kills the first-plane vectors and the high ordinary forms. Each replaced high Hamiltonian gives $-h_j e$ modulo its momentum and hence a vanishing five-vector response. Therefore $IZ=0$ with these four high slots fixed.

Scaling the first plane gives planar polynomial degree
$$
 2(2g-2)+2r+s=2n+r+(r+s-4).
$$
The minimum is $2n+r$. If $r+s=4$, the term is at minimum degree, so an incoming insertion would require one additional degree and the response is zero. At $r+s=5$ an incoming term has to use only cubics and quadratics. For $r\ge4$ it contains at least five alternating binary cubics, which vanish. Only $(r,s)=(3,2)$ remains.

For this pair the incoming planar factor is a multiple of the determinant of four binary cubics times the matching of the remaining quadratic slots in [the rank-five test](fullrank.md). Denote that polynomial by $L$. Its uniqueness follows from the one-dimensional fourth exterior power and the unique symmetric scalar on an even number of quadratics. This reduction can be taken on invariants by reductivity. Consequently the two high first-plane vectors $v,w$ enter only by their ordered determinant $[v,w]$.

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
By the binary determinant invariant theorem the quotient is homogeneous of degree seven in the three independent areas. Equivalently use $z$ modulo common shifts. For every permutation $(i,j,m,n)$ of the four high positions one has $[k_i,k_j]=\operatorname{sgn}(i,j,m,n)(z_m-z_n)$ by balance. Thus permuting the four wave labels permutes these coordinates with an extra sign, canceled in $H$ by the sign of $D$. Interchanging the first two high slots changes the signs of both the response and $[v,w]$. Interchanging the last two changes only the sign of the response. Hence the polynomial in $z$ is symmetric in zero and one, alternating in two and three.

It vanishes also at $z_0=z_1$. Indeed the two high second-plane Hamiltonians then have a common annihilator and the preceding $e\wedge a$ test applies using a low ordinary position. For generic such $k$, $D$ can still be nonzero. Thus the polynomial is divisible by $(z_0-z_1)^2(z_2-z_3)$. Writing
$$
 U=z_0+z_1-z_2-z_3,\qquad V=(z_0-z_1)^2,\qquad W=(z_2-z_3)^2,
$$
the remaining symmetric polynomial is a linear combination of
$$
 U^4,\quad U^2V,\quad U^2W,\quad V^2,\quad VW,\quad W^2.
$$

## Five independent boundaries preserving the four-plane solution

Take the five seeds in [the replay](planar.py). For the first four rows $(i,j,k)$ use the volume coefficients of $F_i\wedge F_j\wedge p_k$, for the next three rows $(i,j,k,l)$ those of $F_i\wedge p_j\wedge p_k\wedge p_l$, and for the last row the determinant of its five momenta. Multiply and sum over all $11!$ permutations. The potential degree is $4\cdot3+3\cdot4+5=29$ with at least two powers in each position. The [tenfold product](../endpoint.md#fixed-positive-length) at seed weight $25$ gives a strict primitive candidate at weight $35$. Its five-momentum determinant persists through every constant-form action, so this correction vanishes for all polarizations on the four-plane and has zero puncture image.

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

For the six remaining operators take the ordered four-dimensional two-form basis $f_A$ with $A$ in lexicographic order, and use six exterior variables $\theta_A$. In every doubled row $(i,j,k)$ exactly one potential must change. Two of the rows use one action on a retained vector. The two others each use two actions on an ordinary form. Indeed a changed potential costs at least one action in the former case and two in the latter, exhausting all six actions.

Let $w$ in a doubled row be the vector satisfying $a(w)=\det(q_i,q_j,q_k,a)$ for every covector $a$. With $x=q_j-q_i$, let $y_A$ satisfy $a(y_A)=\det(f_A,x,a)$, using the volume coefficient of the indicated wedge. In this row form two exterior one-forms and an exterior two-form by
$$
 a_d=\sum_{\substack{1\le A\le6\\\text{two-form basis}}}
      \theta_A f_A(R_{jd}u_j-R_{id}u_i,w),\qquad
 b=\sum_{\substack{1\le A<B\le6\\\text{two-form basis pairs}}}
      \theta_A\theta_B\big(f_B(y_A,w)-f_A(y_B,w)\big).
$$
The first formula is contraction on the chosen vector. The second uses the antisymmetrized [two-action formula](lift.md#the-222-product-columns). The differences come from changing either potential of a doubled row. One common nonzero factor, including the two factors of $1/2$, is omitted in the rank test.

For each choice of two one-action rows $t<u$ with remaining rows $j,k$, take the top coefficient of
$$
 (a_{t0}a_{u1}-a_{t1}a_{u0})b_j b_k/C_{mn},
$$
where the denominator uses the fixed nonzero matrix entry above. Sum over the six choices, and multiply by the three single-row four-dimensional determinants and the five-momentum determinant. This includes the alternating signs from the retained vector slots, since exchanging the two one-action rows reverses their exterior product.

The six lists of triples in `HIGH` give determinant $42$ modulo $127$ on the six high monomials including $DV(z_2-z_3)$. The first five give determinant $72$ modulo $127$ on the five actual boundaries, with the common factor omitted. The [recorded run](planar.log) uses checked integer arithmetic and $24$ fusions per list. Run `python3 -IB planar.py | cmp - planar.log` with python-flint and Clang.

Consequently the projected quotient by the five displayed boundaries has dimension at most one. Given any scalar lift, subtract the unique combination of the five boundaries making the first five tests zero. On this adjusted residual just one value tests the entire family, at
$$
 (1,0,0),\quad(0,1,0),\quad(-1,0,1),\quad(0,-1,-1).
$$
The last row in the modular replay alone makes no claim of characteristic-zero vanishing. Whether the adjusted value vanishes or can be removed by a further correction remains open.
