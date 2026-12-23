# The fourth interval order and the difference of the two currents

This calculation is conditional on having removed the pure-vector coefficient $A_0$ by the [power-seven change](../retained.md). Use the full joint flow on the lower wall and the bulk through determinant four, keeping the induced changes. Denote the resulting two-form coefficient by $A_2$, so this includes $-d_2Z$ if $A_0=d_0Z$. Use $g=1$ and set $t=1$ after separating orders.

## Omission on the two ends

For a bulk interaction $2n=m+w-1$ in the [interval grading](order.md). With the lower odd powers gone, the only odd powers through $n=4$ are $t^7A_2(X,F)$ and a pure vector term $t^9 C_0(X)$, both at $n=4$. Here $A_2$ is quadratic in the even closed two-form $F$. Write $A_2(X;F_1,F_2)$ for its symmetric bilinear polarization with diagonal $A_2(X,F)$. The equations on these two components are $d_0A_2=d_0C_0=0$. In particular the term at power nine from the first curvature coupling and power seven would have to use $A_0$ to reach zero forms.

Delete these two odd terms. The [wall tree formula](../../wall/heat.md#one-wall-and-the-local-consistency-identity) substitutes $t(D_i-G/2)$ for $F$ at endpoint $i$. Here $D_i=B_i(\partial A^{(i)}\wedge\partial A^{(i)})/2$ is that endpoint's gauge current, $G=\operatorname{tr}(\partial JX\wedge\partial JX)$, $JX$ the Jacobian of the vector, and $B_i$ the gauge kinetic form. A loop or any positive-order insertion raises determinant order. Thus the deleted terms give just the negative of their substituted values in the wall defect. Both ends give the same sign by [reflection after deletion](transfer.md#reflection). The bulk defect is still zero through determinant four. In the transfer with one defect the order-zero tree has only its marked vertex, by the same counting as at [determinant three](order.md#deleting-the-first-odd-pure-vector-term). In particular the two potentials of $A_2$ have both been evaluated on the wall, leaving no harmonic form at that vertex.

Write $P=D_1+D_2$ and $R=D_1-D_2$. Denote the lower source in the ten-dimensional order-four equation by $S_4$ and its transferred interaction by $U_4$. Before setting $t=1$ the two deleted terms each give power nine at the wall, hence power eight after division by $t$. At $t=1$ the resulting equation is
$$
 \begin{aligned}
 S_4+D U_4
 &=-2 C_0-A_2(X,D_1-G/2)-A_2(X,D_2-G/2)\\
 &=-2 C_0-\tfrac12 A_2(X,P-G)-\tfrac12 A_2(X,R),\qquad
 D=d_g+d_{\rm Lie}+(P-G)\partial_b .
 \end{aligned}                                                     \tag{1}
$$
Here $b$ is the odd harmonic two-form. The middle current term on the right is exact. In fact $D A_2(X;b,P-G)=A_2(X,P-G)$ by polarized transport closure, since there are eight vector slots.

## A cohomological test independent of pure gravity

Consider the exchange-invariant complex with positive gauge and vector jets and unrestricted closed $b$ jets. Use true length twelve for the defect. Filter by $h-r$, where $h$ counts vectors and $r$ counts $b$. The gauge differential preserves this index, transport and $P\partial_b$ raise it by one, and the gravitational substitution raises it by three.

On the preserving differential the [positive-jet gauge theorem](../../wall/current.md) replaces each $E_8$ factor by freely varying closed currents. Indeed the two factors are independent at a point and the products of the two positive complexes give the same calculation by tensor product. Apply the translation resolution with the other factor and $b$ as additional spectator slots. The vanishing of higher translation homology uses $5(4+h)>5+5h$. The possible total lengths eleven, twelve and thirteen stay within the gauge comparison through fourteen. Exchange projection is exact. The inclusion of free currents into actual jets therefore induces an isomorphism in cohomology of length twelve by the finite filtration.

In the free complex change coordinates to $P-G,R$. Their transport is that of closed forms. The graded commutator with $b\partial_{P-G}$ counts the $b$ and $P-G$ slots, including derivatives. This homotopy commutes with translations. The remaining differential is $d_0$ on vector and $R$ slots, with even powers of $R$ by exchange. Denote projection of the resulting class onto quadratic $R$ by $[\,\cdot\,]_{R^2}$. Equation (1) gives
$$
                          [S_4]_{R^2}=-\tfrac12[A_2(X,R)] .           \tag{2}
$$
This is a projection **after** passing to the gauge cohomology comparison. A discrepancy in a purely gravitational term drops out. The test retains all derivatives on the difference current. If (2) vanishes, identify $R$ with the original $F$ to obtain $A_2=d_0Z_2$. The power-seven flow with generator $-Z_2$ then removes this term. Its next change is at four forms, and the [three retained equations](../retained.md) have no remaining odd self-pair in any of their three counts. This implication assumes the separate $A_0$ step and requires the actual class in (2) to vanish.

## A direct test on waves

There is also a chain substitution that kills $P-G$ identically. Embed $\mathfrak{sl}_5$ in the first $E_8$ through $\mathfrak{so}_{16}$ using the defining five, its dual and six trivial directions in the orthogonal vector. Its index in the conventions of (1) is
$$
              B_1(\iota U,\iota V)=2\operatorname{tr}_5(UV).
$$
Indeed the orthogonal adjoint contributes $(16-2)\cdot2=28$ defining traces. The half-spinor restricts to four copies of the full exterior algebra of the five, contributing $4(1+3+3+1)=32$. The sum divided by thirty is two. The Cartan of the commuting $\mathfrak{so}_6$ supplies two orthogonal unit directions. Identify a copy of this Cartan in the second factor.

Take an odd scalar $u$ in these two directions and put
$$
 A^{(1)}=\iota(JX)+u,\qquad A^{(2)}=\mathrm i u,\qquad b=0,
 \qquad D_u=\tfrac12 B_1(\partial u\wedge\partial u).
$$
Indeed $d_0(JX)=(JX)^2-X\cdot\partial(JX)$ by differentiating the vector equation and using odd parity. With $d_0u=-X\cdot\partial u$ this intertwines both gauge equations. Orthogonality gives
$$
                 D_1=G+D_u,\qquad D_2=-D_u,\qquad P=G.
$$
Thus the term of fourth degree in $u$ on the right of (1) is $-2A_2(X,D_u)$. Give the first Cartan direction two waves and the second two more, with independent odd coefficients. The coefficient of their ordered product is
$$
                   -4 A_2(X;p_1\wedge p_2,p_3\wedge p_4).
$$
Each pair with momenta $L-v,v$ gives $L\wedge v$ with arbitrary potential $v$ at fixed total $L$. This is a faithful symbol test. Exactness after arbitrary scalar substitutions alone would need an additional argument about primitives. Equation (2) uses the full gauge comparison for that reason.

## Canonical form of the embedding

There is a linear canonical change underlying the last substitution. Write $L X=(\iota(JX),0)$ and define $L^*$ by holomorphic integration by parts against $B=B_1+B_2$ and the vector–potential pairing, with values modulo gradients. Then $L^*L=0$. Indeed
$$
    \int B(LX,LZ)\,\Omega
        =2\int (\partial_bX^a)(\partial_a Z^b)\,\Omega=0
$$
by divergence. In terms of the original harmonic potential $C$, set
$$
                 A=\alpha+LX,\qquad C=C'-L^*\alpha ,
$$
keeping $X$ fixed. The two cross terms in the polarized gauge pairing cancel the two corrections to the vector–potential pairing. The remaining correction vanishes by $L^*L=0$. This verifies the canonical transformation at $t=1$. It commutes with the translation-invariant heat operators by integration by parts.

The transformed cubic differential on $X,\alpha$ is
$$
 DX=-X\cdot\partial X,\qquad
 D\alpha=\alpha^2+[LX,\alpha]-X\cdot\partial\alpha.
$$
There is no pure vector cubic left. At $\alpha=C'=0$ the gauge contribution to $DC$ is $B(LX,\partial LX)/2=\operatorname{tr}(JX\,\partial JX)$, cancelling the gravitational Euler derivative. Also $D\alpha=0$ there, so $DC'=0$ modulo gradients. Thus the only cubic vertices in these variables are the ordinary $\partial C'XX$, the gauge cubic and gauge transport with the displayed linear action. The restricted test above is $C'=0$, $\alpha=(u,\mathrm i u)$ since $L^*(u,\mathrm i u)=0$. Any use of these new variables at higher order must apply the same substitution to every higher vertex.

## A limitation of the orthogonal comparison

The [order-three colour calculation](../type-i/comparison.md#which-colour-tests-suffice) compares the lower sources through two gauge flags. A pair of quartic tensors has different values already in a test using the difference current. Use the symmetric polarization $H$ of the first disk quartic and let $K_{xy}$ be the endomorphism corresponding to $H(x,y,-,-)$ via the metric $B$. The tensor $\operatorname{Tr}(K_{xy}K_{zw})$ closes two flags between each of two quartic vertices.

Write $M=B_1-B_2$ on the exceptional pair. Then $H(x)=\big(B(x,x)^2+3M(x,x)^2\big)/16$. Choose orthonormal commuting $u,v$ in one Cartan and set $x=(u,\mathrm i u)$, $y=(v,\mathrm i v)$. The plane is totally isotropic for $B$, with $M(x,x)=M(y,y)=2$ and $M(x,y)=0$. Writing $m=B^{-1}M$ and $x^\flat=B(x,-)$, one has on this plane
$$
 48 K_{xy}=x\otimes y^\flat+y\otimes x^\flat
      +3M(x,y)m+3mx\otimes (my)^\flat+3my\otimes (mx)^\flat .
$$
Consequently
$$
 \operatorname{Tr} K_{xx}^2=\frac{63}{8},\qquad
 \operatorname{Tr}(K_{xx}K_{yy})=\frac{47}{6},\qquad
 \operatorname{Tr} K_{xy}^2=\frac1{48}.
$$

On the orthogonal side $H(x)=\operatorname{tr}_{32} x^4$, so $K_{xx}(U)=(x^2U+xUx+Ux^2)/3$. If $x$ has eigenvalues $\lambda_i$ on the defining vector space, its skew-pair eigenvalues for this endomorphism are $(\lambda_i^2-\lambda_i\lambda_j+\lambda_j^2)/3$ for $i<j$. Summing squares gives
$$
 \operatorname{Tr} K_{xx}^2=\tfrac72 H(x)+\tfrac16 B(x,x)^2.
$$
For commuting $x,y$ the mixed difference $\operatorname{Tr}(K_{xx}K_{yy})-\operatorname{Tr} K_{xy}^2$ vanishes on every totally isotropic Cartan plane. Indeed the simultaneous eigenvalue polynomials have only a single-index fourth power sum and products of two traces of degree two after summation, since both first traces vanish. The former is fully symmetric in the four labels and cancels in this difference. The latter vanish by isotropy. On the exceptional plane the difference is $125/16$. Even the ratio $\operatorname{Tr} K_{xx}^2/H(x)$ on a null line with nonzero quartic is $21/2$ on the exceptional side and $7/2$ on the orthogonal side.

This excludes extending the graphwise colour equality by simply matching the two quartics on null Cartan tests. It gives no nonvanishing assertion for the sum of the heat contacts or for (2).

[Exact checks](four.py) · [Output](four.log)
