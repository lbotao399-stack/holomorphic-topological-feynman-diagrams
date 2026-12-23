# Low planar degrees and the invertible linear normal family

Let $\mathfrak{ham}_2$ be the formal Hamiltonian fields on a plane, with translations included. Give a vector field of Taylor order $j$ weight $j-1$. For every integer $T\ge4$ one has
$$
   \boxed{H^n(\mathfrak{ham}_2,\mathfrak{sl}_2)_{2T}=0
                        \quad(0\le n\le6).}                        \tag{1}
$$
At the end we apply (1) to a family of invertible three-space pencils in the absolute obstruction problem. The application retains the full space of invertible traceless matrices and the moving frame. Higher normal Taylor terms require a further calculation.

## From translation cochains to four balanced momenta

Use the [relative planar chains](../../further-twist/coherence/planar.md#exterior-chains), omitting quadratic Hamiltonians. Filter the cochain complex by the number $m$ of positive slots, the Hamiltonians of polynomial degree at least three. The preserving differential is translation transport. For a positive slot its symbol is the third power of the homogeneous maximal ideal in two momentum coordinates. The tensor product in independent momenta has Koszul cohomology for the two total momenta only at two translations once $m\ge2$. Indeed each truncated slot has depth one and the sum sequence is regular for $m\ge2$, by the [momentum argument](../../curvature-coupling/fourth-order/STRONG.md#the-two-filtrations), with dimension two in place of five. With one slot only the cubic generators and their linear relations can contribute. With no slots the weight is nonpositive. Thus here $n=m+2$.

In the two-slot quotient, multiplication of the cubic ideals after eliminating the second momentum is injective above polynomial degree six by the [exchange relations](../../curvature-coupling/fourth-order/STRONG.md#localization-below-the-diagonal). The image has no invariant in positive degree. For $m\ge3$ the tensor of cubic ideals modulo total momentum embeds in unrestricted polynomials on balanced momenta. Indeed eliminating a nonzero momentum away from the common origin makes its own ideal unrestricted, leaving independent inclusions for the remaining slots. At the common origin the balanced tensor has depth at least $m-2>0$, excluding a kernel supported there.

Write $[ij]=\det(p_i,p_j)$ for momentum columns and write the cochain as an alternating polynomial. Each input vanishes to order at least three at zero momentum. The induced differential on such symbols is
$$
 (\partial H)(p_1,\ldots,p_{m+1})
   =\sum_{\substack{i<j\\\mathrm{input\ pairs}}}
       (-1)^{i+j}[ij]\,H(p_i+p_j,p_1,\ldots,\widehat p_i,\ldots,
                                                 \widehat p_j,\ldots,p_{m+1}).
 \tag{2}
$$
To verify (2), start with an invariant lift before balancing. Terms of degree one in an input are translation transport on the remaining product, so vanish after balancing. Terms of degree two in an input are the linear $\mathfrak{sl}_2$ action and vanish by invariance. If both fused inputs have degree at most two, the resulting Hamiltonian has degree at most two, which the lift discards. This gives precisely the projected bracket on the translation quotient.

On balancing, the Hamiltonian polynomial degree is $2(T+n)$. At three slots the only invariant is a multiple of $[12]^{T+5}$, allowed when $T+5$ is odd. It has a lift
$[12]^{T+1}[23]^2[31]^2$ with the same value after alternating with the normalized alternating projector. At the four momenta $(1,0),(0,1),(1,2),(-2,-3)$ the differential is
$$
               4\cdot2^{T+5}-3^{T+5}-5<0 .
$$
Thus degree five vanishes. The same boundary will account for every possible four-slot cocycle.

## The collinear-pair identity

Put $r=T+6\ge10$. On four balanced momenta take
$$
 u=[12],\qquad v=[13],\qquad C=[23].
$$
These generate the polynomial invariants freely, by the three-vector determinant presentation for $SL_2$. Write a closed alternating symbol as
$$
 F(u,v,C)=\sum_{\substack{3\le j\le r\\\mathrm{first\ input\ degrees}}}
                 C^{r-j}g_j(u,v)
$$
with $g_j$ homogeneous of degree $j$. The lower cutoff follows by scaling the first momentum, holding the second and third fixed. For $g_3$ the transpositions $(23)$ and $(34)$ give
$$
    g_3(v,u)=(-1)^r g_3(u,v),\qquad
    g_3(u,-u-v)=(-1)^r g_3(u,v).
$$
In fact $(34)$ replaces $(u,v,C)$ by $(u,-u-v,u-C)$. Thus $g_3$ is a symmetric or alternating cubic in $u,v,-u-v$. For even $r$ it is a multiple of $uv(u+v)$, and for odd $r$ it is a multiple of $(u-v)(2u+v)(u+2v)$.

Apply (2) to
$$
              a e,\quad b e,\quad p,\quad q,\quad -(a+b)e-p-q,
$$
where $u=[e,p],v=[e,q],C=[p,q]$. Put $F_b(C)=F(bu,bv,C)$. The six fusions between one of the first two and one of the last three momenta contribute
$$
 \begin{aligned}
 -D(a,b)+D(b,a),\qquad
 D(a,b)&=a\big[u(F_b(C+av)-F_b(C))\\
       &\hspace{45pt}+v(F_b(C-au)-F_b(C))\big].
 \end{aligned}
$$
The fusion of the first two gives zero. Each remaining fusion leaves the collinear pair intact. Its four-point symbol has the form $F(0,a c,b c)$ with $c$ independent of $a,b$, up to a permutation sign. The area multiplying it is affine in $a,b$. Thus these terms have degree at least $r$ in $a,b$.

Read the coefficient of $a^3 b^j$ for $3\le j\le r-4$. The result is
$$
 \binom{r-j}{2}\,uv(u+v)g_j(u,v)
     =\binom{r-3}{j-1}\big(uv^{j-1}+v(-u)^{j-1}\big) g_3(u,v).
 \tag{3}
$$
If $g_3=0$, (3) forces every such $g_j$ to vanish. Thus the degree in $C$ is at most three. Permuting the first three arguments gives the same bound on $u,v$, impossible for total degree $r\ge10$ unless $F=0$.

For odd $r$, cancel $uv$ in (3) and evaluate at $u=0$. The coefficient of $v^j$ in $g_j$ equals the coefficient of $v^3$ in $g_3$ times the strictly positive number
$$
                  \binom{r-3}{j-1}/\binom{r-j}{2}.
$$
But interchanging the first two momenta gives $F(-u,C,v)=-F(u,v,C)$. At $u=0$ the two coefficients with $j=4,r-4$ have opposite signs. Hence the $v^3$ coefficient of $g_3$ is zero and its alternating cubic vanishes. For even $r$, the symmetric cubic gives at most one free constant. The nonzero three-input boundary already supplies it. This proves exactness at four inputs and hence (1).

[planar-low.py](planar-low.py) checks the collinear signs on alternating polynomials and compares ranks of the full balanced consistency equations through $r=18$. Sampled ranks give lower bounds only. The proof of (1) uses the polynomial identity at arbitrary $r$.

## A supported test with the full planar algebra

On the normal three coordinates $y$ use volume $\nu_3$ and on the plane use $p,q$. In the split frame take
$$
   X=(\rho y+\tau,\ x(p,q)),\qquad
   F=\iota_{My+v}\nu_3+b\,dp\wedge dq,                          \tag{4}
$$
where $M$ is a traceless matrix with determinant one, $\rho$ an odd traceless matrix, $\tau$ an odd three-vector, $v$ an even three-vector, $b$ an even scalar and $x$ the full odd Hamiltonian field. The volume is $\nu_3\wedge dp\wedge dq$. Direct substitution in the [absolute equations](puncture.md#a-global-moving-frame-calculation) gives
$$
 \begin{aligned}
 D\rho&=\rho^2+bM,& D\tau&=\rho\tau+bv,\\
 DM&=\rho M-M\rho,& Dv&=\rho v-M\tau,\\
 Db&=0,& Dx&=-x\cdot\partial x.
 \end{aligned}
$$
The determinant constraint is preserved. It covers all invertible traceless matrices by choosing a cube root of the determinant and applying a determinant-one block change of coordinates. Indeed a change with normal determinant $c$ acts on $M$ by $c$ times conjugation. No diagonalization is required. Include a moving frame $g\in SL_5$ by transporting the tensors, adding $(dg)g^{-1}Z$ to $X$ in the ambient coordinate $Z$. Use right $K=SL_3\times SL_2$ basic cochains on the product, as in the [relative frame calculation](../odd/support.md#the-relative-puncture). The two linear slots transform as connections with the inhomogeneous minus sign. The frame terms give the chain identity by differentiation. The absolute support at $f=0$ pulls back to support on $v=b=0$, by the augmented localization complex. This is a restriction to the family, without assuming that the six omitted mixed constants form independent coordinates on it.

At weight $5T$, $T\ge4$, the **absolute supported cohomology of this family with its frame vanishes for $d\le T+12$**. Here is the computation. Write $B$ for the supported algebra of (4) before the frame and $B_{\rm bas}$ for its $K$-basic part. In this notation a supported algebra is a module over regular cochains. The three coordinates $v,Dv$ form supported pairs by invertibility of $M$. Their top residue contributes $-6$ to excess (principal weight minus ordinary degree), including the three support shifts. In horizontal coordinates the second differential is a rotation acting on $v$ and does not change the comparison, as in [the supported pair calculation](../odd/regular.md#removing-pairs). In fact on the preserving operator, sending $Dv$ to $v$ and $v$ to zero gives graded commutator equal to the signed pair count, even with the curvature acting on $v$. Its negative counts contract and zero count is precisely the top residue. The remaining basic cochains are the relative planar complex with invariant regular coefficients on $\det M=1$ and the all-negative Laurent row in $b$ shifted by one.

To retain the full frame, adjoin four exterior generators $\eta_{2i-1}$ for $2\le i\le5$ with differential the elementary characteristic polynomials $c_i$ of the block connection curvature. This computes the right-$K$ basic complex of $\Omega^\bullet(SL_5)\otimes B$. Indeed first take left invariants, which compute the same cohomology by the Cartan identity, connectedness and reductivity. Use the connection on $B$ from $\rho$ and the planar linear slot to express the horizontal complex as $K$ invariants on the horizontal coordinates of $B$ with the full Maurer–Cartan ghosts of $SL_5$ shifted by that connection. The shifted ghosts transform homogeneously. Filter by degree outside them. The preserving operator is their scalar Lie algebra differential and its cohomology is the exterior algebra on the four indicated degrees. The Chern transgressions from the flat Maurer–Cartan connection to the block connection give basic lifts of those generators. They restrict to the pure-gauge primitives in the preserving calculation, exactly as in [the two frame lifts](frame.md#lifting-both-frame-classes). This gives a filtered comparison of width at most twenty-four.

Put $p_2=c_2(\Phi)$ for the planar curvature $\Phi$ of the negative planar linear slot. Each entry contains an odd planar translation, so $p_2^2=0$. The normal curvature is $-bM$. With $c_i$ the coefficients of the block determinant the four differentials are therefore
$$
 \begin{aligned}
 D\eta_3&=p_2+b^2c_2(M),&D\eta_5&=-b^3\det M,\\
 D\eta_7&=p_2 b^2 c_2(M),&D\eta_9&=-p_2 b^3\det M .
 \end{aligned}
$$
Replace the last two generators by $\eta_7-p_2\eta_3,\eta_9-p_2\eta_5$, both closed. Multiplication by $-b^3\det M$ on all-negative powers is onto. Its kernel consists of the first three poles. Thus one can restrict to the subcomplex with $\eta_5$ present and with $b^{-1-\ell}$ for $0\le\ell\le2$. Indeed after quotienting by this subcomplex the $\eta_5$ differential is an isomorphism between its two rows, commuting up to sign with the other terms.

Use the coordinate scaling $S$ of weights two on $y$ and three on $p,q$, subtracting half the volume weight on forms. It fixes $M,b$, and the required total character is $6T$. In the normalized family the induced principal scaling by $s$ acts internally by the power $5/6$ of this scaling and on $g$ by right multiplication with
$$
          \operatorname{diag}(s^{-1/3}I_3,s^{1/2}I_2).
$$
Indeed in $gX(g^{-1}Z)$ this restores weight two on each ambient coordinate and minus two on its derivative, and the half-volume correction on forms is $s^{-5}$. This formula is algebraic on the sixth-root cover. The constant block conjugation acts trivially on the scalar frame classes, and the linear slots, curvature polynomials and block projections transform by the same conjugation. Excess, the principal weight minus the ordinary degree, assigns zero to $M$ and minus one to a frame form. Thus the required planar weight is $2T$ and no independent character of the determinant is counted.

A relative planar word of length $n$ has excess $4T-n$. The Laurent pole $b^{-1-\ell}$ contributes $1+2\ell$ after support shift. For the exterior frame degrees let $\epsilon_i\in\{0,1\}$ indicate occupation of degree $i$, where $i=3,7,9$. Thus
$$
       5T-d=-6+(1+2\ell)+4T-n-5-3\epsilon_3-7\epsilon_7-9\epsilon_9.
$$
At $d\le T+12$ it follows that
$$
            n+3\epsilon_3+7\epsilon_7+9\epsilon_9\le2+2\ell\le6 .
$$
Taking the planar differential first, (1) leaves no group. This proves the asserted vanishing.

This calculation makes no claim that restriction to (4) is injective on the full invertible piece. For example with traceless diagonal $M$, the resonant vectors
$(y^1y^2y^3)^j C y$, $j\ge1$, commute with $My$ for traceless diagonal $C$. The [horizontal quotient](../../curvature-coupling/fourth-order/pencils/#adjoint-calculation) can retain them when $C$ is independent of $M$. Such terms are outside (4).
