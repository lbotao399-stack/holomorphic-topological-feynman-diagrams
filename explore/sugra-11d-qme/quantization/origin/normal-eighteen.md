# A normal representative for the order-eighteen coefficient

The [last generic test at order eighteen](generic-eighteen.md) has one nonlinear vector ghost, normal index three and plane degree eleven at weight sixty. Its leading normal tensor is attained in the full three-variable [normal algebra](scalar-residue.md), including the multiples of the linear field. For $\mathfrak s$ the divergence-free formal fields in three variables, $X$ the exterior field and $Y$ the even field from its parity-reversed copy $\Pi\mathfrak s$, we construct a nonzero class in
$$
 H^{34}_{v=0}(\mathfrak s\ltimes\Pi\mathfrak s)_{9,27},
 \qquad v=Y(0),
$$
where the subscripts count Taylor weight and signed $Y$ degree. This leaves open whether the planar class exists, whether the product extends to the ambient mixed jets, and whether an actual perturbative residual has this coefficient.

Use the [commuting fields](toric.md) with $t=y^1y^2y^3$,
$$
 U=\sum_{\substack{j\ge1\\\mathrm{toric\ modes}}}t^j C_jy,\qquad Y=My+\sum_{\substack{j\ge1\\\mathrm{toric\ modes}}}t^j B_jy .
$$
All displayed matrices are diagonal traceless on this test. On the diagonal plane write $\omega(M,B)=\lambda_1 B^2{}_2-\lambda_2 B^1{}_1$, with $\lambda_i$ the eigenvalues of $M$. Define
$$
 \Delta=\prod_{i<j}(\lambda_j-\lambda_i),\qquad
 P_3=\prod_{i\ne j}(2\lambda_i-\lambda_j).
$$
The class has shift residue
$$
 \begin{aligned}
 (\det M)^3\Delta^3P_3\big[&
 \omega(M,C_1)\omega(M,B_2)-\omega(M,C_2)\omega(M,B_1)\\
 &+\omega(C_1,B_1)\omega(M,B_1)\big].
 \end{aligned}                                                       \tag{1}
$$
The first two terms give precisely the leading line. Indeed $h=1,R=3,m=2,s=4$ in the [degree test](generic-fourteen.md#a-uniform-degree-test) gives $q=-3$ and degree $15$ after removing $(\det M)^3$. The triple collision factor on each pair and the six cubic lines exhaust it. The [plane constant](toric.md#two-insertions-on-the-normal-vectors) forces opposite coefficients for the two placements of the ghost. Expression (1) is unchanged by determinant-one lifts of permutations, since the sign on $t^3$ cancels the sign on $\Delta^3$. Replacing $C_j$ by $B_j$ gives zero. Inserting $tY$ in the ghost gives cancellation between the second and third terms. In the index-one Euler variation the changes of $B_1,B_2,C_2$ are $M,3B_1/2,C_1/2$, respectively, so the three coefficients of $\omega(M,C_1)\omega(M,B_1)$ add to $3/2-1/2-1=0$.

## Positive fields

Take $M$ arbitrary traceless and let $U,Y-My$ now range over all divergence-free fields of order at least two. The polynomials in these jets and $M$ at Taylor weight nine, invariant under $SL_3$ and of exterior degree $j$ in $U$, form $C^j$. Use
$$
 dU=-[U,U]/2,\qquad dY=-[U,Y],\qquad dM=0 .
$$
The total even degree counts $M$ with $Y-My$. We seek a cocycle $\gamma\in C^1$ of even degree thirty restricting to $\det M$ times (1). Then, writing $\tau=X(0)$ for the three exterior translations, a representative on all normal fields is
$$
             \frac{\tau^1\tau^2\tau^3}{v^1v^2v^3}\,\gamma.           \tag{2}
$$
Here the positive fields in $\gamma$ are the corresponding homogeneous components of $X,Y$. Terms with a further translation vanish, factors $v^i$ kill the simple pole, and the linear changes of frame cancel by invariance and the two zero traces. Thus (2) is closed. Its degree is $3+4+30-3=34$, including the support shift. In the [commuting substitution](toric.md) use $X=\tau+U(y+s)$ and $Y(y+s)$ for the normal shift $s$. Since $U(0)=0$ and the pole is simple, the [shift residue](companion.md#restriction-and-residue) divides the commuting restriction by $\det M$. This chain map detects nonvanishing since (1) is nonzero and the commuting variables have zero differential.

Write $S=\mathbb C[b,c]$, where $b=\operatorname{tr}(M^2)/2$ and $c=\det M$ have degrees two and three. Each $C^j$ is finite free graded over $S$. In fact the nonlinear coefficient space is finite at Taylor weight nine. On the traceless matrices $b,c$ form a regular sequence, since the nilpotent cone has codimension two. This complete intersection is reduced. The orbit of $N_0=e_{12}+e_{23}$ is dense by Jordan form, and the differentials of $b,c$ there pair with the independent matrices $N_0,N_0^2$. Exactness of invariants preserves regularity and identifies the quotient by $b,c$ with equivariant polynomials on the cone. Evaluation at $N_0$ is injective on this quotient, which is therefore finite-dimensional. Lifting a homogeneous basis generates by induction on degree and gives a free basis by the regular-sequence Hilbert series.

## Local spectra away from the origin

Restrict cocycles to diagonal $M$ and commuting fields. Boundaries restrict to zero. On a generic ordered spectrum this induces an isomorphism on cohomology after taking the diagonal torus invariants. Indeed, filter by nonlinear length. The linear differential pairs the two copies of every mode on which $[My,-]$ is invertible. The remaining diagonal modes commute. The same comparison works locally at a special spectrum, retaining all modes commuting with its semisimple part. These form a subalgebra, and on the omitted modes the linear map is still invertible locally. The filtration is finite. For distinct roots one may order them by an étale cover and diagonalize, leaving the diagonal torus. For a repeated root choose the simple eigenvalue and a frame for its complementary block as in [the double-root chart](doubles.md#a-chart-through-the-double-root). The omitted pairs remain invertible throughout the nilpotent block fibre, since adding a commuting nilpotent leaves the nonzero eigenvalues unchanged. The block group is reductive. Thus restriction to the retained modes is a cohomology comparison also there.

Up to scale and permutation the extra spectral relations give
$$
 H=\operatorname{diag}(N-\ell,-N,\ell),\qquad
 M=H+zD,\qquad D=\operatorname{diag}(1,0,-1),
$$
with $1\le\ell\le N/2$ coprime to $N$, or $(N,\ell)=(1,1)$ for the determinant line. Indeed any additional relation and trace zero fix a rational projective spectrum. We divided by the unit $-\lambda_2/N$, scaling the full even field with $M$. The chosen spectra include the double root at $N=2$. There $zD$ stands for a diagonal restriction of a general traceless two-dimensional block.

Put $P=y^1$, $Q=y^3$, $K=((N-\ell)i+\ell j)/N$. For nonnegative labels $i,j$ with integral $K$ use the fields
$$
 \begin{aligned}
 H_{ij}&=(y^2)^{K-1}(iP^{i-1}Q^j\partial_3-jP^iQ^{j-1}\partial_1),
                  &&K\ge1,\\
 R_{ij}&=(y^2)^K P^iQ^j Hy .
 \end{aligned}
$$
Keep Taylor weights $i+j+K-3$ and $i+j+K$, respectively, from one to nine. A vanishing coefficient omits its term. These fields span the centralizer of $Hy$ in the required orders. The second component is divisible by $y^2$ by its negative eigenvalue. Subtract a unique radial multiple of $Hy$ to remove it, then use the [two-variable Hamiltonian lift](resonances.md#a-normal-lie-algebra-on-a-spectral-chart). Both types have $D$ charge $i-j$. The bracket on two labels $(i,j),(i',j')$ has factor $ij'-ji'$ and output $(i+i'-1,j+j'-1)$. It is Hamiltonian for two Hamiltonians, radial for one radial input and zero for two radial inputs.

Charge zero at Taylor weight nine gives
$$
       \sum_{\mathrm{Hamiltonian\ entries}}(i+j-2)+\sum_{\mathrm{radial\ entries}}(i+j)=6 .
$$
For $N\ge6$ the two opposite charges needed for a nondiagonal word would cost at least $2(N-2)>6$. The terms in this sum are positive for the retained fields when $N\ge6$. Thus only $N=1,2,3,4,5$ require tests.

## Closed local lifts

Let $o$ be the order at $z=0$ of $(\det M)^4\Delta^3P_3$. It equals $4,3,1,0$ for $N=1,2,3,\ge4$ respectively. Divide the desired numerator by the unit $(\det M)^4\Delta^3P_3/z^o$ and the constant $\omega(D,H)^2$. At the double root this unit is even in $z$. The toric inputs satisfy
$$
 H_{j+1,j+1}=-(j+1)t^jDy,\qquad R_{jj}=t^jHy .
$$
With $p$ radial entries, the length-two target has power $z^{o+p}$ and the length-three target $z^{o+p-1}$ whenever nonzero. No other lengths occur and $p\le2$.

For each $p=0,1,2$ take unknown polarized coefficients $\gamma(X;w)$ symmetric in the even list $w$, with $X$ the single exterior input. The coefficient at length $m$ is multiplied by $z^{L-m}$, $L=o+2+p$, and set to zero for $m>L$. The bracket preserves radial count. On exterior inputs $X,Z$ and even list $w$ the closure equation after removing the common power is
$$
 \begin{aligned}
 0={}&-\gamma([X,Z];w)+(i_X-j_X)\gamma(Z;X,w)
                       -(i_Z-j_Z)\gamma(X;Z,w)\\
    &-\sum_{d\in\mathrm{positions}(w)}\gamma(Z;[X,w_d],w_{\widehat d})
     +\sum_{d\in\mathrm{positions}(w)}\gamma(X;[Z,w_d],w_{\widehat d}) .
 \end{aligned}
$$
The indices $i_X,j_X$ are the labels of $X$, and $w_{\widehat d}$ deletes position $d$. Include all output lengths through $L+1$ and all toric values, with both permutations of the two even inputs of the cubic term.

At $N=2$ a charge-zero coefficient with exponent $e=L-m$ must change by $(-1)^e$ under $(P,Q)\mapsto(-Q,P)$ and vanish on the image of $(Q\partial_P)^{e+1}$ from charge $2(e+1)$. These tests suffice for polynomial extension to the traceless block. On each copy of $\operatorname{Sym}^{2u}$ the second test leaves $u\le e$, and the first requires $u\equiv e$ modulo two. The degree-$u$ equivariant given by the $u$th power of the binary quadratic, times the block quadratic invariant to degree $(e-u)/2$, extends exactly this zero-weight component. The central subgroup fixes all retained modes. Closure on the whole block follows by density.

The [exact calculation](normal-eighteen.py) solves every system by integer elimination followed by rational substitution in every original row. Each entry gives variables and rank including the prescribed toric values.
$$
\begin{array}{c|rrr}
 (N,\ell)&p=0&p=1&p=2\\\hline
 (1,1)&319/224&867/626&930/683\\
 (2,1)&22/21&37/33&21/18\\
 (3,1)&23/18&40/29&15/11\\
 (4,1)&7/6&14/11&4/4\\
 (5,1),(5,2)&5/4&7/7&4/4
\end{array}
$$
The other radial counts have zero target and can be set to zero. Returning the units gives local lifts at every point of the punctured spectral plane. Ordering distinct roots or selecting the simple root tests membership in the image after a faithfully flat local extension. The target is permutation invariant, so membership descends.

## The obstruction at the nilpotent cone

Let $Z^j,B^j$ be the cocycles and boundaries of $C^j$ and let $K_1$ be the kernel of commuting restriction in $Z^1$. On $V=\operatorname{Spec}S\setminus\{0\}$ use the associated sheaves. The generic comparison shows $K_1/B^1$ is a finite graded torsion module. Its support away from the origin is affine. Indeed it lies over finitely many projective spectral points, so a suitable $b^3+\eta c^2$ is nonzero there and vanishes at the origin. Localizing at that element gives the entire punctured support, also with thickenings. Hence $H^1(V,K_1/B^1)=0$.

It suffices to show $H^1(V,B^1)_{30}=0$. Then $H^1(V,K_1)_{30}=0$ and the local lifts glue to a cocycle on $V$. The two-open cover $D(b),D(c)$ gives
$$
 H^1(V,Z^0)_{30}\longrightarrow H^1(V,C^0)_{30}
           \longrightarrow H^1(V,B^1)_{30}\longrightarrow0.
$$
For a free generator of degree $d$ the middle space uses $b^{-i}c^{-j}$ with $i,j\ge1$ and $2i+3j=d-30$.

At $M=N_0$, scale $Y$ by $\rho$ and change coordinates by $\operatorname{diag}(\rho^{-1},1,\rho)$ to restore $N_0$. A field of order $m$ scales by exponents at most $m+2$. Thus for $a$ nonlinear entries a generator has $d\le9+3a\le36$ by injective evaluation on the cone. Only $d=35$ contributes, with denominator $bc$, since $2i+3j=6$ has no solution with both indices positive. This requires nine quadratic entries. The only possible inputs have eight copies of $A=(y^1)^2\partial_3$ and one of
$$
                 B=(y^1)^2\partial_2,\qquad E=y^1y^2\partial_3.
$$
The infinitesimal centralizer $N_0$ sends $A$ to $B-2E$ under the frame action. Consequently the coefficient of $A^8B$ determines the entire degree-thirty-five evaluation. The middle space has dimension at most one.

Use the polynomial $I$ of [the first scalar](scalar-residue.md#the-first-nonlinear-scalar) at $T=19$, with symmetric polynomial one. Its cube is in $Z^0$ of even degree sixty and Taylor weight nine. Evaluate $I$ on the companion matrix and quadratic input
$$
      M=\begin{pmatrix}0&1&0\\0&0&1\\c&b&0\end{pmatrix},
          \qquad Y_2=xA+yB ,
$$
with higher inputs zero. The exact coefficients are
$$
 [x^3]I=-864b^4+10152bc^2,\qquad
 [x^2y]I=864b^3c-14112c^3 .
$$
Indeed the same rescaling sends $(b,c,x,y)$ to $(\rho^2 b,\rho^3 c,\rho^4 x,\rho^3 y)$, so the displayed monomials exhaust the possibilities. The [replay](normal-eighteen.log) checks three distinct $c^2/b^3$. Before volume normalization the eigenvectors are $(1,\lambda_i,\lambda_i^2)$, and the transformed quadratic component is $(x+\lambda_i y)(\sum_{j\in\{1,2,3\}\ \mathrm{eigenvectors}} y^j)^2/(3\lambda_i^2-b)$. The cubic expression in quadratic inputs acquires $1/\Delta$ when normalizing the eigenframe.

It follows that
$$
     [b^{11}cx^8y] I^3=3\cdot864^3=1934917632 .
$$
The Čech representative $I^3/(b^{12}c^2)$ has degree thirty and maps to a nonzero class in the middle space. Indeed coefficient extraction at the companion matrix sends it at $x^8y$ to $1934917632/(bc)$ modulo $S[b^{-1}]+S[c^{-1}]$. Thus the first arrow is onto. The resulting cocycle on $V$ extends uniquely to all of $\operatorname{Spec}S$ since $C^1$ is free and $S[b^{-1}]\cap S[c^{-1}]=S$. Its differential vanishes by density. This proves (2) and (1).

The construction and exact calculation are due to `mt_scale_review`. Run `python3 -IB normal-eighteen.py | cmp - normal-eighteen.log` in this directory.
