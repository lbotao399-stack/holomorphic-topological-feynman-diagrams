# A four-dimensional skew matrix in the positive-vector tests

Use the [endpoint filtration](../endpoint.md). Let $E$ denote the five first-jet directions and $H$ the three-dimensional traceless colour space with its trace pairing. Remove the determinant cube supplied by the fifteen singleton product. Ignore the spectator marks for the moment. Write $\lambda$ for a spatial type in the cohomology of the diagonal differential
$$
 \partial_0 U_j=\chi^i D_{ij},\qquad
 l_v=\langle\chi^i,(2s_i+\operatorname{ad}U_i)v\rangle=0,\qquad v\in H.
$$
Here the polynomial variables are $s\in E$, $U\in E\otimes H$, $D\in\Lambda^2 E$ in the sense of generator spaces. The $\chi$ are exterior variables in $E^\vee\otimes H$. The differential is zero on $D,s,\chi$. Let $m$ be the exterior degree and $d$ the degree in $D$. The following alternatives bound the possible rows.
$$
\begin{array}{c|l}
 m & \text{necessary condition}\\ \hline
 0,1,2 & \lambda_2\le d\\
 3,4   & \lambda_2\le d\ \text{or}\ \lambda_3\le d-1 .
\end{array}                                                        \tag{1}
$$
The bound applies before imposing the remaining colour or mark symmetries. The case $m=5$ used below needs one additional check.

## Passing to a four-plane

Filter by the highest degree in $s$. The leading relations are $\chi^i s_i=0$ componentwise. To see that these generate the associated relations at the source and target through $m=4$, use three auxiliary commuting variables $z$ dual to the relations. The leading Koszul differential $\delta_0$ sends $z$ to $\chi^i s_i$. On $s\ne0$ it is ordinary polynomial de Rham on the corresponding three variables. A positive auxiliary-degree cycle in exterior degree $j\le4$ has a polynomial primitive. Indeed resolve by successive smaller exterior degrees, taking the homogeneous component in $s$ of degree $b\ge0$ at the cycle. The successive terms on the projective space $\mathbb P(E^\vee)$ have twists $b-1,\ldots,b-j$, all at least $-4$, so have no higher cohomology. The exactness on global sections follows. In particular leading cancellations among the relations in exterior degrees at most five are removed by subtracting the full Koszul differential of these primitives, then descending in $s$-degree.

For fixed degree $b$ in $s$, let $T\subset E$ be the tautological four-plane on this projective space and $L=E/T=\mathcal O(1)$. The leading exterior quotient in degree $j$ is the space of sections of
$$
             \mathcal O(b)\otimes\Lambda^j(T^\vee\otimes H).
$$
For $j\le4$ this follows from the same resolution ending with twist $b-j$, and the higher cohomology vanishes. Thus the global diagonal cohomology through $m=4$ injects into hypercohomology there. In checking the outgoing equation one may project to the sheaf quotient even in degree five, since this only relaxes that equation.

Filter the $U$ variables by the number in $L\otimes H$ using $0\to T\to E\to L\to0$. Differentiating one of these lowers the number, so the associated differential acts only on $T\otimes H$. A further filtration on $D$ gives $\Lambda^2 T$ and $T\otimes L$. The former variables form a skew matrix $A$ on four directions. The differential is
$$
                          \partial U=\chi A
$$
on the $T$ variables. Write $a$ for the degree in $A$ in the original term. Besides powers of $L$ and colour factors the only other spatial factor is $\operatorname{Sym}^{d-a}T$.

## Cohomology of the skew matrix

Fix $T$. The number $r$ of remaining $U$ variables plus the exterior degree is preserved. If $r=0$ the polynomial space on $A$ in degree $a$ has width at most $a$. Suppose $r>0$. Compute on the punctured affine six-space of skew matrices. Restriction into hypercohomology is injective through degree five. Indeed the cochain terms are free over the six matrix coordinates, and cohomology supported at the origin starts in degree six.

The sheaf complex is exact on invertible $A$, being polynomial de Rham in positive total degree. Its cohomology sheaves in the punctured space are supported on rank two with its reduced structure. On a chart with a nonzero entry of $A$, split off a nondegenerate pair. This leaves a two-dimensional skew block equal to an invertible skew matrix times a local equation $f$ of the Pfaffian divisor. The first pair contracts by the polynomial Euler homotopy. In positive total degree the other pair has differential $f$ times an exact de Rham differential. Its cohomology in degree $j$ is therefore the kernel of the latter differential reduced modulo $f$, and $j\ge1$. In particular this cohomology injects into the cohomology of the restriction to the divisor.

Write $J$ for the rank-two kernel of a rank-two form and $Q=T/J$. On the divisor, the fibre cohomology in degree $j$ is
$$
     \operatorname{Sym}^{r-j}(J\otimes H)
       \otimes\Lambda^j(J^\vee\otimes H).
$$
The injection is natural by restriction. The image is a subbundle determined by the residual de Rham kernel. The choice of a nonzero alternating form on $J$ changes that differential only by a scalar. Thus the bundle splits into representations of $\mathrm{GL}(J)$, with no additional character of the quotient pair. Equivalently the unipotent part of the stabilizer acts trivially already on the ambient fibre displayed above.

The rank-two locus is the complement of zero in the line $\det Q^\vee$ over the Grassmannian of two-planes in $T$. Its map to the Grassmannian is affine. A homogeneous coefficient of degree $\alpha$ in $A$ therefore supplies $(\det Q)^\alpha$, also for negative $\alpha$. For a rational two-row weight $(v_1,v_2)$ on $J$ the Borel–Weil–Bott calculation sorts
$$
                    (\alpha+3,\alpha+2,v_1+1,v_2).
$$
Equal entries give zero. The first two entries are consecutive, so every entry overtaking one must overtake both. The possibilities for cohomological degree $p$ and resulting four-row weight are
$$
\begin{array}{c|c}
 p& \text{weight}\\ \hline
 0&(\alpha,\alpha,v_1,v_2)\\
 2&(v_1-2,\alpha+1,\alpha+1,v_2)\\
 4&(v_1-2,v_2-2,\alpha+2,\alpha+2).
\end{array}                                                        \tag{2}
$$
If $b'$ denotes cohomological degree on the outer projective space, then $m=j+p+b'$ and $\alpha=a-p-b'$ because the diagonal differential raises the matrix degree and exterior degree simultaneously.

## Returning to five directions

Tensor the four-row type with $\operatorname{Sym}^{d-a}T$. For $p=0$ its first row is at most $d$, also in the $r=0$ case. For $p=2$ its second row is at most $d-1$ and for $p=4$ its third row is at most $d-2$. On the outer projective space the remaining operation is Borel–Weil–Bott with one extra line weight preceding these four rows. If the four-row weight is $\rho$, the result has row $i+1$ at most $\rho_i$. Indeed an overtaking entry moves left and drops by one, while the line weight in its final position is bounded above by the last entry that overtook it. The inequality also holds for the entries that did not move. Since $p\le m-1$ for $r>0$, this proves (1).

## The exceptional exterior degree five

At $(m,d)=(5,7)$ the colour-invariant component of type
$$
                             (8,8,7,7,7)
$$
is zero. In (2), degree zero would require $\lambda_2\le7$, degree two $\lambda_3\le6$ and degree four $\lambda_4\le5$. There are two extra points at exterior degree five in passing to that test.

First the leading quotient in degree five can have a kernel on passing to the sheaf quotient. Second a cancellation in the leading relations of degree six can require a primitive of a cycle of auxiliary degree one and exterior degree five. Both discrepancies can only come from
$$
       H^4(\mathbb P(E^\vee),\mathcal O(b-5))
                 \otimes\operatorname{Sym}^{5+k}H
$$
with $k=0,1$ respectively, from the leftmost term of the resolution. This requires $b=0$ and contributes $(\det E)^{-1}\otimes\operatorname{Sym}^{5+k}H$. For $k=0$ the other factors are $\operatorname{Sym}^7(\Lambda^2 E)$ and the $U$ variables. The latter supply at most three horizontal strips. Thus the fifth row is at most $7-1=6$. Incoming exterior degrees have acyclic cochain sheaves as before.

For $k=1$ the possible leading syzygy would occur in the coefficients of an outgoing relation, hence with eight powers of $D$. After moving the inverse determinant to the required type, we need $(9,9,8,8,8)$ in the product of $\operatorname{Sym}^8(\Lambda^2 E)$ with the $U$ variables. Removing three horizontal strips requires second row at least eight. This forces $(8,8)$ on the $D$ factor. The remaining skew shape consists of three rows of length eight and a disjoint column of height two. By Cauchy on the three-dimensional colour space $H$, the colour representation of the $U$ factor is therefore $(\det H)^8\otimes\Lambda^2 H$, which is the traceless representation for $\mathrm{SL}_2$. It cannot pair to an invariant with $\operatorname{Sym}^6 H$, since symmetric degree six of spin one contains only spins $6,4,2,0$. This excludes the syzygy in the specified component. Equivariant lifts can be used throughout, by complete reducibility. The exterior-five assertion follows.

## Four and three vectors at determinant order ten

For the no-cycle point complex in gauge degree $q$, apply the [endpoint reduction](../endpoint.md) at head excess $\ell\ge17$ and path excess $e=q-\ell$. Then $m\le15+e-\ell$, and the $d$ doubletons together with all other marked paths of length at least two count at most $e$. The powers of the odd singleton $\Theta$ supply at most one more exterior strip. Restore the three determinants. In spatial type $\mu$ the bounds are therefore
$$
  q=21:\quad m\le2,\quad \mu_2\le3+4+1=8,
  \qquad
  q=22:\quad m\le3,\quad \mu_3\le3+5+1=9 .
$$
The estimates apply to the associated graded by marks, so also to the complete no-cycle quotient.

Include the [cycle filtration](../README.md#the-open-paths) before integration. Through gauge degree twenty-two only one closed cycle can occur in cohomology, of length two. The other factor is in degree nineteen or twenty. At degree twenty use directly the [degree-twenty row argument](../twenty.md), which tests only the joining maps preserving zero cycles and gives the same upper bounds for the no-cycle quotient. In degree nineteen the [first module calculation](../nineteen.md) also uses just that joining map. The two-form adds one vertical and one horizontal strip. Thus at $q=21$ the cycle part has $\mu_3\le5+1=6$. At $q=22$ it has $\mu_4\le6+1=7$.

Use now the [insertion test](../vectors/README.md#five-vectors) in total degree twenty-five. After integrating off one vector potential and inserting a second vector of Taylor order at most two, there are $h-2$ unrestricted horizontal strips and one of size at most two. Before their removal the target has all five rows of length at least ten. Removing first the unrestricted strips requires the following point bounds.
$$
\begin{array}{c|c|c}
 q & h & \text{necessary rows}\\ \hline
 21&4&\mu_2\ge10,\quad\mu_3\ge8\\
 22&3&\mu_3\ge10,\quad\mu_4\ge8 .
\end{array}
$$
Neither the no-cycle nor the cycle terms can satisfy these bounds. Contraction by quadratic and lower fields thus vanishes on a closed integrated cochain, hence so does contraction by every polynomial field by Cartan's identity and generation. This gives transport cohomology zero in both entries.
