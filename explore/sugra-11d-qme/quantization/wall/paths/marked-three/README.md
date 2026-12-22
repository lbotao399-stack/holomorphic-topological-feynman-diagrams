# Three point ghosts on the rank-two support

Use the [point complex](../marked-scaling.md) of divergence-free fields fixing the origin, with $s$ copies of a single closed two-form $D$ and one exterior tensor $U$ of rank $p$ at the point. The Taylor orders on $D$ are arbitrary, and no derivative acts on $U$. The derivative count at vector degree $h$ is $40+h$, counting the two indices of each $D$ and the $p$ indices of $U$. Then
$$
                 H^3(d_X)=0\qquad
                      (s,p)=(6,2),\ (5,5).
$$
The second statement also treats a scalar after using the prescribed volume for the quintuple. We first use a point-support calculation and then give the consequence for the fourth trace.

## The invariant on the rank-two stratum

At rank four of $f=D(0)$ the [moving-frame contraction](../marked-scaling.md#point-assertion) works in every vector degree. Its bound $80+10v-10b>0$ uses just one exterior tensor. The codimension-three issue thus concerns the complement alone. The origin in the ten constant skew coordinates contributes only at support degree at least ten. On its complement the rank-two support is smooth of codimension three. In the absolute complex with all traceless linear fields and all positive nonlinear fields, but no translations, total cohomology in degree three with this support injects into the invariant sections of the third local cohomology sheaf. Indeed take the augmented Čech differential first. The terms are free over the constant coordinates before localization. There is only the degree-three local row on the smooth support, leaving no vector or additional Čech degree in total degree three. The vector differential on that row imposes infinitesimal covariance. Fields fixing the origin act by derivations preserving the rank locus. Special-linear invariants can be taken on the original polynomial computation by complete reducibility.

Write $T$ for such an invariant section, linear in $U$. In three local equations $n_i$ for the rank-two support its coefficients are finite sums of all-negative Laurent classes. The order $k$ of the class $\prod_i n_i^{-1-j_i}$ is $j_1+j_2+j_3$. Changes of equations preserve the filtration by order. The top coefficients transform by the inverse determinant and the symmetric power of the inverse change on the three equations. This follows by duality with degree-$k$ polynomials under the formal residue. Choose the maximal order of a nonzero section on a finite chart cover and denote its leading tensor by $T_k$. It suffices to test it on the dense open described next. The leading tensor is regular on the original rank-two charts. No determinant of a first-derivative matrix has been inverted in its definition.

Use horizontal variables $x=(x_1,x_2)$ and vertical variables $z=(z_1,z_2,z_3)$, with the prescribed volume. On the rank-two stratum let $K=\ker f$ and $\iota_V\Omega=D\wedge D/2$. Test where $B=(dV)_0|_K$ is invertible. Its trace is zero. As in the [full-chart calculation](../../../../curvature-coupling/fourth-order/affine/CHART.md#covariance-and-the-normalized-surface), the locus of rank two in the spatial variables is now a smooth graph with nonzero induced area and tangent complementary to $K$. Flatten the graph through the origin and normalize its area to $dx_1\wedge dx_2$ by a coordinate change fixing the origin and preserving volume. Such changes preserve the tensor identity. Linear changes follow by algebraic covariance, and the nonlinear ones use the finite jet action, or differentiation along their formal flows. The calculation here is **pointwise**. There is no horizontal divergence quotient and the horizontal test momenta are independent.

## First variation order

Take the first nonzero Taylor coefficient of $T_k$ on normalized forms about
$$
                  D_B=dx_1\wedge dx_2+\iota_{Bz}\nu_3,
               \qquad \nu_3=dz_1\wedge dz_2\wedge dz_3 ,
$$
over generic traceless $B$. Denote the number of variation slots by $m$, possibly zero. These variations detect the tensor by the independent jet coordinates of the [normalized graph](../../../../curvature-coupling/fourth-order/affine/CHART.md#covariance-and-the-normalized-surface). All smaller Taylor orders vanish as tensors, so for $m>0$ this coefficient kills infinitesimal orbit directions in each slot. Differentiating covariance in $m-1$ slots leaves no term acting on $U$ or on the pole symbol, since such a term acts on a lower coefficient.

The [orbit calculation](../../../../curvature-coupling/fourth-order/affine/CHART.md#the-first-nonzero-variation) now applies with independent horizontal arguments. To recall it briefly, a horizontal potential of positive vertical order $a$ is removed by the horizontal Hamiltonian identification with $dx_1\wedge dx_2$. Correct divergence with the vertical Euler field divided by $a+3$. Its contraction with the vertical part of $D_B$ has vertical order $a+2$. Replacing a vertical potential by its Euler primitive affects only higher horizontal-potential orders. Thus one can use variations $d\eta$ with $d_z\eta=\iota_Y\nu_3$ and vertical divergence-free $Y$ of positive order. Brackets with $Bz$ are orbit directions, including the change of the vertical primitive by a vertical exact term since a horizontal Hamiltonian supplies that correction. These vector fields vanish along the graph.

For diagonal $B$ with generic eigenvalues $\lambda_i$ summing to zero the remaining modes are
$$
          Y=u^r\sum_{i=1}^3 E_i z_i\partial_{z_i},
            \qquad u=z_1z_2z_3,\qquad
            E_1+E_2+E_3=0,\qquad r\ge0.
$$
Here the index labels the three eigenaxes. The two independent directions are obtained by using potentials $u^{r+1}dz_i/z_i$, which are polynomial, with arbitrary horizontal coefficients. Put $R$ equal to the sum of the mode indices. A zero-mode slot with no horizontal derivative cannot contribute for $m>0$. Indeed a constant such variation differentiates the preceding Taylor tensor with respect to $B$, and that tensor vanishes for all generic $B$. For any fixed tuple the projection onto the displayed modes along all other diagonal monomials is independent of the eigenvalues. The factorization of the leading variation through that projection therefore holds also at distinct nonzero resonant eigenvalues by regularity. This uses regularity of the tensor itself, independently of any primitive of an orbit direction.

## Weights of the normal poles

At the normalized background use the three vertical entries of the two-form as normal equations, corrected by the mixed terms of the Schur complement off the normalized slice. At the point of the background the corrections have zero linear part. Let $a$ count the vertical indices of $U$ in a component. For $p=2$ use $a=0,1,2$, in that order. For $p=5$ use $a=3$. In an eigenbasis the three normal coordinates are the coefficients on $dz_j\wedge dz_l$ with the missing index $i$. Under determinant-one diagonal changes of the vertical coordinates, the coefficient of a pole with exponents $-1-j_i$ paired with a marked component of vertical index set $I$ can survive only if
$$
                j_i+\mathbf1_{i\in I}=n
                \quad\text{for every eigenaxis},\qquad
                k=3n-a .
$$
The other inputs in the displayed modes have weight zero under these changes. In particular a fixed marked component uses a single pole monomial.

Let $M$ be the degree in background eigenvalues plus $m$, and $A$ the total horizontal derivative degree of the variation slots. Dilate the vertical coordinates, then separately dilate the horizontal coordinates and divide the form by the horizontal area factor. The determinant exponent is eight. Each vertical mode has vertical degree $3r+3$, and each normal pole contributes the inverse scaling of its equation. This gives
$$
 \begin{aligned}
     3(M+R)-2(k+3)+a &=24,\\
     A-2M+2(k+3)+p-a&=16-2s,\\
     A&=30-2s-p+a-2n-2R .
 \end{aligned}
$$
For the mixed component $p=2,a=1$ it suffices by horizontal linear covariance to take the horizontal mark along $dx_1$. The two horizontal degrees, after including the marks, agree. Thus $A_2$, the derivative degree in $x_2$, is
$$
\begin{array}{cc|c|c|c}
p&a&A&A_2& n+R\ \text{at most}\\\hline
2&0&16-2n-2R&8-n-R&8\\
2&1&17-2n-2R&9-n-R&8\\
2&2&18-2n-2R&9-n-R&9\\
5&3&18-2n-2R&9-n-R&9
\end{array}
$$

## A regular companion probe

At fixed $a$ work downwards in $R$. Use the [companion forms](../../extension.md#companion-coefficients) in coordinates $(p_0,q_0,z_1,z_2,z_3)$, writing $p_0,q_0$ for the planar coordinates here:
$$
 \begin{aligned}
 D&=dp_0\wedge(dz_1+c\,dq_0)+d(\varphi\,dq_0+\psi\,dz_3),\\
 \varphi&=z_1z_2+bz_2^2/2-z_3^2/2+
               \sum_r b_r(p_0,q_0)z_2^{3r+2},\\
 \psi&=-z_2^2/2+\sum_r g_r(p_0,q_0)z_2^{3r+2}.
 \end{aligned}
$$
The sums range over the finitely many test modes. With $b_r,g_r$ zero and $c\ne0$, use
$$
 x_1=cp_0+z_1z_2+bz_2^2/2-z_3^2/2,\quad
 x_2=q_0+z_1/c,\qquad Z=(z_1/c,z_2,z_3).
$$
The volume is unchanged and $BZ=(-Z_2,Z_3,cZ_1+bZ_2)$. The two variations at mode $r$ give, up to the common nonzero multiple $3r+2$, the vertical fields $Z_2^{3r+1}e_3,Z_2^{3r+1}e_1$ with coefficients evaluated at $(x_1/c,x_2)$. To see the order of the errors, the potential of each variation has vertical coefficient of degree $3r+2$. Every correction to its planar argument raises the vertical order, since $p_0-x_1/c$ has vertical order two and $q_0-x_2$ order one. Taking the vertical exterior derivative lowers the order by one on both the main term and the corrections. The horizontal potential of order $3r+2$ left from $dq_0=dx_2-dZ_1$ contributes a vertical potential of order $3r+4$ or higher after removal. Replacing a potential by its Euler primitive again contributes only higher horizontal-potential orders. Thus every correction that survives toric projection has strictly larger mode index. In a multilinear test it can only increase $R$. Their diagonal projections span both directions by the eigenvectors $(-1/\lambda_i,1,\lambda_i)$. In particular the $b_r$ direction agrees up to a nonzero multiple with varying $b$, and kills the derivative of $\operatorname{tr}B^3=-3c$.

In the original coordinates $f=dp_0\wedge(dz_1+c\,dq_0)$ has a unit entry for every $b,c$. Use the frame
$$
           \partial_{q_0}-c\partial_{z_1},\quad
           \partial_{z_2},\quad \partial_{z_3}
$$
on $K$, so its dual entries may be taken to be $\gamma_1=dq_0,\gamma_2=dz_2,\gamma_3=dz_3$. Use the three vertical entries relative to this frame for the normal linearization. Test the pole symbol with all $k$ powers on the first normal equation, the $23$ entry. Its test covector in the $Z$ coordinates is the first coordinate covector up to sign. This has a nonzero component on every eigenvector. Only the order-$k$ symbol of the point distribution enters this test of its linear normal covector. In the variation of order $m$, terms differentiating the change of normal frame, the coordinates on the normalized graph, or the tensor test itself would multiply a Taylor tensor of smaller order, zero by minimality of $m$. Since there is only one pole monomial for each eigenaxis component of $U$, testing this covector with every relevant marked component detects the full leading tensor. Indeed the monomial is nonzero there, after which the change of exterior basis is invertible.

For $p=2$ use the following marks:
$$
 \begin{array}{c|c|c}
 a&U&\text{weight }w_U\\\hline
 0&dp_0\wedge(dz_1+c\,dq_0)&5\\
 1&dp_0\wedge\gamma_i&-1,1,3\\
 2&\gamma_i\wedge\gamma_j\quad (i<j)&0,2,4
 \end{array}
$$
The component of $dq_0=dx_2-dZ_1$ with fewer vertical entries has already vanished. At $p=5$ take the volume with $w_U=8$.

These weights refer to the coordinate weights $(0,-1,5,1,3)$ with the form divided by the fifth power of the parameter. Then $b,c$ have weights $-4,-6$, and $b_r,g_r$ have weights $3r-4,3r$ before the derivatives in $q_0$. The three normal equations have weights $-1,-3,-5$. In particular the tested Laurent monomial has weight $9+k$. The tensor is regular at $b=c=0$ on the original coordinate chart. This holds without any change of variables to $Z$ at those parameters. Hence with $l$ slots of type $b_r$, the remaining coefficient is a polynomial in $b,c$ of degree
$$
                 N=9+k+w_U+3R-4l-A_2-(64-5s)
                       \qquad (\deg b=4,\ \deg c=6).
$$
Here the total determinant weight is $8(0-1+5+1+3)=64$. For $p=5$ the result is $4(n+R-l)-34\le2$, congruent to two modulo four. It is impossible. For $p=2$ put $j=n+R-l$. The possibilities are
$$
\begin{array}{c|c|c}
 a&N& \text{necessary bound}\\\hline
0&4j-28&j\ge7\\
1&4j-36,\ 4j-34,\ 4j-32&j\ge8\\
2&4j-36,\ 4j-34,\ 4j-32&j\ge8 .
\end{array}
$$
Every surviving coefficient is a multiple of $1$ or $b$.

## The resonance on leading variations

Specialize the eigenvalues to $(2,1,-3)$, hence $(b,c)=(7,6)$. The eigenvectors and all changes above are regular and both possible monomials are nonzero. The vertical divergence-free quadratic $Q=z_2^2\partial_{z_1}$ in the eigenframe commutes with $Bz$, fixes $D_B$ and has zero first jet at the origin. Thus on the leading tensor it has no action on the normal symbol or on $U$ at that point.

For a slot of mode $r\ge2$, the [resonance bracket](../../extension.md#a-single-resonance-suffices) surjects onto both directions. Indeed with $\alpha=(-1,2,0)$ and $\beta=r(1,1,1)-\alpha$ bracket $Q$ with
$$
              z^\beta\sum_{i=1}^3 v_i z_i\partial_{z_i},
                    \qquad(\beta+\mathbf1)\cdot v=0 .
$$
The answer has mode $r$ with direction $(r+1)v-(\alpha\cdot v)e_1$. Its kernel on the indicated plane is zero. The initial slot has zero toric projection, so every other varied slot contributes zero. The horizontal coefficients can be arbitrary, since $Q$ is independent of them and the choice of a vertical primitive is immaterial. At $r=1$ use $v=e_2$, which gives a polynomial field and the direction $2(e_2-e_1)$. This direction is independent of the $b_1$ direction by evaluation on the derivative of $\operatorname{tr}B^3$.

Proceed in decreasing $l$ within each fixed mode tuple. If $R>l$, either a mode is at least two, or some mode-one slot uses $g_1$. In the latter case the $b_1$ test for the same slot already vanishes by the induction on $l$. The resonance gives the other vanishing direction. The regularity and the monomial bound then give identical vanishing. It remains to test only
$$
 \begin{array}{c|cc}
 a& n & R \\ \hline
 0&7,8 & 0\le R\le 8-n\\
 1&8 & 0\\
 2&8,9 &0\le R\le9-n .
 \end{array}
$$

## The same shear on the entire Laurent section

At these last poles, leading-symbol covariance alone loses an equation. We use the complete invariant Laurent section $T$, including all its lower pole orders.

At the resonant diagonal $B$ take a family $D_B+\sum_j t_j d\eta_j$ of the remaining test modes in the eigenframe. The sum runs over the $m$ labelled variations. Each $\eta_j$ is a horizontal function times $u^{r_j+1}dz_i/z_i$ or a linear combination. Its vertical order is at least two. The rank-two graph is still $z=0$, and its normal derivative stays invertible over the formal parameter ring. Evaluate $T$ on the jets of this family **at the moving spatial point** $(0,z)$. This pulls the section back to an exterior-tensor-valued Laurent distribution supported at $z=0$. Indeed the three equations at this moving point form a coordinate system in $z$ with invertible linear part, so the induced map is defined on the augmented Čech complex or equivalently by formal change of variables on the all-negative Laurent classes.

Take the coefficient of $t_1\cdots t_m$. In order $k$ it consists precisely of the tested leading variation after the linear normal substitution at the background, since all lower Taylor coefficients of $T_k$ vanish. Terms of pole order below $k$ stay below $k$ under the substitution, even after parameter differentiation, because every substituted normal equation vanishes at $z=0$ for all parameters. The linear normal substitution is diagonal with nonzero entries $\lambda_i$. Consequently its leading monomials have the same exponents $j_i=n-\mathbf1_{i\in I}$ as before, with the same set of vertical indices of the tensor.

Apply the finite shear
$$
               \varphi_t(z)=(z_1+t z_2^2,z_2,z_3).
$$
The distribution just obtained transforms by ambient pullback, including the ordinary action on its contravariant exterior tensor, dual to the marked covariant $U$. In fact at each moving point one applies the origin-fixing jet transformation
$$
            y\longmapsto\varphi_t(z+y)-\varphi_t(z)
$$
in the vertical coordinates, with the horizontal coordinates unchanged. It has determinant one and fixes the origin. Thus point covariance compares the jets of the pulled-back field there with the original jets at $\varphi_t(z)$. This equality extends to the Laurent classes since the coordinate changes preserve their support and the same substitutions are being made on the defining normal equations. One may also differentiate this identity formally in $t$ using the positive Taylor terms of $Q$ at the moving point and the ordinary displacement term $Q(z)\cdot\partial_z$. This accounts for derivatives of the defining equations, not just their values on the graph.

The background is fixed by the shear. Each pulled-back potential is a polynomial in $t$ of degree at most $r_j+1$, since the combined count of $z_1$ and $dz_1$ in it is $r_j+1$. Therefore the coefficient of $t_1\cdots t_m$ in the distribution for the transformed family has degree at most $R+m$ in $t$. This uses multilinearity of the Taylor coefficient of the **whole** pulled-back section, including the dependence of its normal coordinates on the family.

Identify normal Laurent monomials with polynomials by
$$
            z_i^{-1-j}\longmapsto (-1)^j\xi_i^j/j! .
$$
Differentiation acts by $\xi_i$ and multiplication by $z_i$ by $-\partial_{\xi_i}$. The generator of the shear on a contravariant exterior tensor is
$$
           \xi_1\partial_{\xi_2}^2+2N_{12}\partial_{\xi_2},
$$
where $N_{12}$ replaces a vertical vector $e_2$ by $e_1$ on the exterior slots. This is the action of $Q\cdot\partial$ minus the Jacobian action on each upper slot. It lowers pole order by one exactly, and the second term is strictly triangular in the exterior basis. Hence its $d$th power detects every vector of leading monomials whose $\xi_2$ degrees are at least $2d$. Indeed in triangular order the diagonal operator is $\xi_1^d\partial_{\xi_2}^{2d}$, injective on these powers. Lower Laurent orders cannot affect the component of order $k-d$.

Use $d=R+m+1$. When $R=0$, every slot needs a horizontal derivative, so $m\le A\le2$ in the remaining table. When $R=1$, $A=0$ and $m=1$. Thus $d\le3$ and $j_2\ge n-1\ge6$. The polynomial degree bound forces the $d$th power to vanish, while the diagonal test is injective. This eliminates the entire leading variation at the resonant eigenvalues. The companion tests again have only one possible monomial, nonzero at the resonance. So all of them vanish identically. This contradicts the first nonzero Taylor coefficient, eliminating $T_k$ and proving the assertion.

Run `python3 -IB weights.py | cmp - weights.log` for the weight and operator checks.

## Descent of the fourth trace

Apply the result to the [single-triple equation](../oriented.md#the-two-tangent-operators) on six copies of $D$:
$$
              \nabla\omega=\partial\alpha,\qquad
              P=\int\alpha\wedge C_4 .
$$
Here $\alpha$ is a one-form of vector degree four, $\omega$ a two-form of degree three and $\nabla=d_X+\mathcal L_X$ the point differential on form coefficients. It commutes with the exterior derivative $\partial$ in coefficient-first order. In particular $\partial\omega$ is a closed point cochain in vector degree three. Its three-form value is paired against a rank-two exterior tensor by the volume. The degree-three assertion and then the [lower-degree calculation](../marked-scaling.md#point-assertion) give
$$
       \partial\omega=\nabla\eta_3,\qquad
       \partial\eta_3=\nabla\eta_4,\qquad
       \partial\eta_4=\nabla\eta_5
$$
for forms of the indicated spatial degrees and vector degrees two, one and zero. Indeed each exterior derivative is $\nabla$-closed by the preceding equation. For any spatial degree $j$ the complementary test rank is $5-j$, so increasing $j$ by one and taking one additional derivative preserve the prescribed weight.

The integral of $\eta_5$ is invariant under volume-preserving transport. Vary one of its six two-form arguments by $\partial Y$ for a one-form potential $Y$ and integrate by parts off $Y$. The remaining point coefficient is natural under volume-preserving coordinate changes. On the rank-four open put $D$ constant by [Darboux coordinates](../../projection.md#six-current-pairs-and-four-distinguished-scalar-arguments). The remaining five constant forms supply just ten covariant indices, whereas the coefficient after moving the derivative from $Y$ has weight $40-2+1=39$. Thus it vanishes on that open and hence polynomially. Polarizing and using the [integrated gradient injection](../../current.md#integration-and-gradient-shifts) gives $\int\eta_5=0$ on free closed currents.

Consequently $\eta_5=\partial\chi_4$ for a point four-form. In spatial degrees less than five the exterior complex here is exact. Indeed using the fixed volume it is the positive translation Koszul complex with the six two-form modules and the positive vector slots as spectators. The same translation bound gives exactness, including the required permutation symmetries. Thus successively
$$
 \eta_4-\nabla\chi_4=\partial\chi_3,\qquad
 \eta_3-\nabla\chi_3=\partial\chi_2,\qquad
 \omega-\nabla\chi_2=\partial\lambda,\qquad
 \alpha-\nabla\lambda=\partial\chi_0 .
$$
In particular $P$ is a transport boundary with primitive $\int\lambda\wedge C_4$ because $C_4$ is closed. With the same left-gradient convention its two-spinor substitution contributes the $\partial\lambda$ part of the triple. The remaining $\nabla\chi_2$ part is a point transport boundary on the marked path. Equivalently one can check the signs directly in the coefficient complex with differential $(\lambda,\chi_2)\mapsto(\nabla\lambda,\partial\lambda-\nabla\chi_2)$, using $-\chi_2$ for the second primitive. The metric-current completion restores the part varying the two-form factors. The unsourced quintuple at three vectors and five currents is a point transport boundary by the second case proved above.
