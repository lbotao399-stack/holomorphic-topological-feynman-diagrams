# Spatial row bounds at gauge degree twenty

Use the pointwise trace kernel $K$ and the endpoint and cap conventions of the [path resolution](README.md). For five first-jet directions $E$, every derivative partition $\mu$ of
$$
                          H^{20}(K,d_g)
$$
satisfies $\mu_2\le7$ and $\mu_3\le6$. Thus the determinant-nine, three-vector term in total degree twenty-three is absent on the integrated gauge page.

We prove the bound before integration. Only paths occur in this degree, since a closed cycle costs at least two and the paths require excess at least two. The proof uses just the excess-two, three and four terms and two successive linear-strand differentials on the first gauge page.

## The unprojected operation

Use the transposed endpoint space with two even head and two odd tail labels, as in the [determinant calculation](determinant.md). In the no-cycle quotient let $\Delta$ join two paths by the odd mixed contraction with components $J(e_\alpha,t_r)=\delta_{\alpha r}$ and $J(t_r,e_\alpha)=-\delta_{\alpha r}$ on the head and tail bases. All other components vanish. Equivalently take the skew deleted pair in the cap and contract these two mixed components with the identity. Use products of exterior jet words when joining. A cap on one path would close it, so gives zero in this quotient.

Two identities will be used before projecting to the required endpoint types.
$$
               \Delta^2=0,\qquad \Delta L_W+L_W\Delta=0 .
$$
Here $L_W$ replaces head labels by tail labels using a symmetric two-by-two matrix $W$. In the first identity the two deleted pairs use four distinct endpoint positions. The two orders give the same concatenation of oriented words by associativity, with the endpoint transposition sign unchanged because the two pairs have even size. If they close a component it vanishes in both orders. The two contractions have odd parity after the mixed test, so the orders cancel. The second identity is equivariance under a replacement preserving the form $J$. Explicitly on two head labels the two terms of the variation of $J$ are $-W_{\beta\alpha}+W_{\alpha\beta}=0$, and all other inputs give zero.

Write $\pi$ for projection to the mixed-highest subspace, the simultaneous kernel of the replacements $R_{\alpha r}$ of a tail by a head. Retain the diagonal determinant character of power seventeen. As in the [projector calculation](determinant.md), for every mixed-highest source $f$,
$$
             \pi\Delta f=0\quad\Longrightarrow\quad
             \Delta f\in\sum_{W=W^{\mathsf T}}\operatorname{im} L_W .
$$
Indeed $R_{\alpha r}\Delta f$ is the cap deleting two tails, symmetric in $\alpha,r$ and killed by every mixed raising operator. The correction uses only the three symmetric lowering operators. Conversely $\pi$ kills the image of every lowering operator by the adjoint relation on tensor powers.

For each of the two adjacent arrows, the rank of $\pi\Delta$ is a lower bound for the rank of the actual joining differential on the given spatial type. This is the edge-rescaling argument for two-row partitions in the determinant calculation. The rescalings for the two arrows need not agree. To prove vanishing on a spatial type it suffices to show
$$
  \ker(\pi\Delta\text{ out of excess three})
       \ \subseteq
  \operatorname{im}(\pi\Delta\text{ from excess two}).
$$
Indeed the two lower bounds then exhaust the middle dimension, and the true arrows compose to zero. All subsequent operations take place in a fixed spatial type $\mu$ with $\mu_2\ge8$ or $\mu_3\ge7$. Choices of primitives or lifts may be made in that type and in the diagonal character, by complete reducibility for the ordinary linear groups in each finite degree.

## The four distributions of the extra letters

Use the singleton and double variables of the [degree-nineteen calculation](nineteen.md). Thus $\Xi$ is the product of all fifteen odd head-head singletons $X_{\alpha\beta,i}$. The mixed singleton variables are the five matrices $B_i=s_i I+U_i$, with $U_i$ traceless. The head-head doubles are the commuting entries of the generic skew five-by-five matrix $D$. We count a missing factor in $\Xi$ by its left exterior derivative, called a hole. The head excess condition gives precisely the following distributions at excess three.

| Holes | Head-head doubles | Other path besides the singletons $X,B$ |
|---:|---:|---|
| 1 | 3 | none |
| 0 | 3 | one tail-tail singleton |
| 0 | 2 | one mixed double |
| 0 | 1 | one head-head triple |

Indeed three extra letters give either three doubles, a double and a triple, or one path of length four. At least two nonsingleton head-head paths are necessary. If all three doubles are head-head, the extra unit of head excess is removed by a hole or by one tail-tail singleton. This also proves that the excess-four target has at most two holes.

Identify symmetric two-by-two matrices with traceless matrices by right multiplication by $\epsilon$, the alternating matrix with $\epsilon_{12}=1$. In the hole labels use an orthonormal basis for the trace pairing on traceless matrices. Write $\chi^{i\alpha}$ for the corresponding exterior variables encoding removal of a singleton in direction $i$, with $\alpha$ a label in this three-dimensional basis. The component of $\Delta$ increasing the number of holes by one by joining $X$ and $B$ is, up to a common nonzero scalar,
$$
             d=\sum_{\substack{\alpha=1,2,3\\\mathrm{trace\ pairing}}}\chi^{i\alpha} D_{ij}\frac{\partial}{\partial U_j^\alpha}.
$$
The labels $i,j$ contract over the five first-jet directions. The hole and the derivative each carry one dual spatial index. In fact for $G_{u\beta}=\partial/\partial B_{u\beta,j}$ the symmetric matrix in the earlier cap is $\epsilon G-G^{\mathsf T}\epsilon$. Right multiplication by $\epsilon$ gives $2G^{\mathsf T}-\operatorname{tr}(G)I$, twice the traceless gradient for the trace pairing.

The part of $L_W$ increasing the number of holes is exterior multiplication by the one-form
$$
    l_v=\big\langle\chi^i,(2s_i I+\operatorname{ad}U_i)v\big\rangle,
                      \qquad v=W\epsilon .
$$
Indeed $(B_iW+W B_i^{\mathsf T})\epsilon=2s_i v+[U_i,v]$. Here $I$ in the operator on traceless matrices denotes its identity. Each $l_v$ is $d$-closed. The coefficient of the product of two exterior variables in $d l_v$ is symmetric in their combined labels by skewness of $D$ and invariance of the trace pairing.

Take a mixed-highest source $f$ with $\pi\Delta f=0$. Let $A$ be its one-hole part, suppressing the overall $\Xi$ in the exterior derivative notation. The two-hole component of the vanishing condition gives
$$
                     dA\in\sum_v l_v\wedge C^1,
$$
where $C^p$ denotes polynomials in $D,s,U$ with exterior degree $p$ in the holes. The next calculation will show that
$$
                     A=dF+\sum_v l_v F_v                         \tag{1}
$$
on every spatial type under consideration. The $D$-degree of $F$ is two. Thus $\Xi F$ is a genuine excess-two source. It is mixed-highest by saturation and has the required diagonal weight after projection.

## A polynomial lift of the one-hole equation

For a fixed basis of traceless matrices write $l_\alpha$ for the three forms just defined. Introduce three commuting auxiliary variables $z_\alpha$ and set
$$
                  \delta=\sum_{\substack{\alpha=1,2,3\\\mathrm{trace\ pairing}}} l_\alpha\wedge\partial_{z_\alpha}.
$$
The differential $d+\delta$ squares to zero. We use the following elementary extension fact. On a polynomial affine space minus a closed set of codimension at least three, regular functions extend and the first cohomology of the structure sheaf vanishes. This follows from the vanishing of local cohomology of a polynomial ring in degrees below the codimension, since it is Cohen–Macaulay. The same holds with polynomial variables adjoined and in each graded summand.

The $l_\alpha$ are independent off a locus of codimension at least eight. For a fixed projective nonzero $v$, each of the five equations $(2s_iI+\operatorname{ad}U_i)v=0$ imposes at least two independent conditions, since the centralizer of a nonzero traceless two-by-two matrix inside the traceless algebra is one-dimensional. The projective choice of $v$ costs two dimensions. On the independent locus extend the $l_\alpha$ locally to a basis of the hole space. The differential $\delta$ is then ordinary polynomial de Rham in the three $z$ variables with spectator exterior slots. In exterior degrees one and two its cycles of positive $z$-degree are boundaries globally. In degree one the local primitives are unique because the kernel in degree zero has no positive $z$-degree. In degree two the differences of local primitives come from unique degree-zero primitives of positive $z$-degree. Their Čech one-cocycle splits by the extension fact. All resulting primitives extend polynomially.

Write $t$ for the degree in $B$ of $A$. The two-hole condition supplies $A_1$ with $\delta A_1=-dA$. Inductively $dA_k$ is $\delta$-closed and the preceding argument supplies $A_{k+1}$ with $\delta A_{k+1}=-dA_k$. Thus $A=A_0$ lifts to a closed one-form
$$
           \mathcal A=\sum_{k\ge0} A_k,\quad
           (\deg_z,\deg_D,\deg_B)A_k=(k,3+k,t-2k)
$$
for $d+\delta$. The sum is finite. To prove (1) it suffices to make $\mathcal A$ a boundary and take $z$-degree zero.

## Cohomology of the leading term

Let $P^i$ be the five signed four-by-four Pfaffians of $D$ as in the degree-nineteen calculation. Over the rank-four open of $D$, use
$$
                Y=P^i U_i,\qquad p=2P^i s_i .
$$
The complement has codimension three, being the cone of decomposable alternating two-tensors in ten dimensions. There $d$ is locally the ordinary polynomial de Rham differential in twelve independent coordinates transverse to the three components of $Y$, with three extra exterior generators. On $d$-closed forms its degree-zero cohomology consists of polynomials in $D,s,Y$, and a one-form $T$ maps to the traceless vector
$$
                    b^\alpha=P^i T_i^\alpha .
$$
This one-form test is injective on polynomial cohomology. In fact locally the Pfaffian contraction detects precisely the three extra exterior generators. A form in the kernel has local primitives whose differences are polynomials in $s,Y$ with regular coefficients on the rank-four open. These are global variables there, since any nonzero component of $P$ permits elimination of one of the $U_i$. The extension fact splits the differences and gives a polynomial primitive. It also shows that $b$ for any closed $T$ is polynomial in $D,s,Y$.

Take the highest nonzero $z$-degree $k$ of $\mathcal A$, so $d A_k=0$, and apply this test to $T=A_k$. At degree $j$ in $Y$, $b$ has $D$-degree $5+k-2j$. Including $\Xi$, the spatial type of this term occurs in
$$
 (\det E)^{2+j}\otimes
 \operatorname{Sym}^{5+k-2j}(\Lambda^2 E)
 \otimes \operatorname{Sym}^{t-2k-j} E .
$$
Indeed $\Xi$ contributes determinant power three, each hole is dual in its spatial direction, replacing the dual one-direction index by the four-direction Pfaffian takes out one determinant, and $Y$ itself contributes one. The last factor consists of the scalar variables $s_i$. The $z$ and traceless labels carry no spatial index. Before that last symmetric power the width is at most $7+k-j$. A single horizontal strip cannot raise the second row beyond that width. Hence $\mu_2\ge7$ forces
$$
                            j\le k.                             \tag{2}
$$
At $k=0$ the test $b$ is zero. Indeed it is then independent of $Y,z$ and the remaining $D,s$ carry only trivial representations of the diagonal $\mathrm{SL}_2$. The traceless algebra has no invariant vector.

Suppose $k\ge1$. The degree $k-1$ equation contracts in both exterior labels to
$$
        (M\partial_z)\wedge b=0,\qquad M=p I+\operatorname{ad}Y.
$$
The $d$ term drops out because $P^{\mathsf T}D=0$. We show that $b=M\partial_z u$ for a polynomial $u$ in $D,s,Y,z$.

Over the fraction field the assertion follows by applying the inverse matrix and integrating a homogeneous closed one-form in $z$. To see regularity, the determinant is
$$
               \det M=p\big(p^2-2\operatorname{tr}(Y^2)\big).
$$
The two factors are coprime and reduced in the polynomial ring in $D,s,Y$. Indeed $p$ is primitive linear in $s$ by the Pfaffian gcd, and the other factor is an irreducible quadratic over the field of $D,s$ since its quadratic part in $Y$ has rank three. Its coefficients are primitive as well. Each divisor has generic matrix rank two. We first remove the second divisor from the denominator of $M^{-1}b$, then treat $p=0$ separately.

On either divisor pair $b$ with a left null vector $v$. The equation implies $M\partial_z\langle v,b\rangle=0$. Hence the homogeneous polynomial $\langle v,b\rangle$ is a scalar times the $k$th power of the linear form on $z$ supplied by a right null vector.

On the second divisor take $p\ne0$ and generic $Y$. Choose traceless root vectors $v,w$ with $[Y,v]=p v$ and $[Y,w]=-p w$. By the trace pairing these are left and right null vectors. Conjugate the triple by $\exp(u v)$ with scalar parameter $u$. Then $Y$ varies linearly, $v$ stays fixed and $w$ becomes $w+u[v,w]+u^2[v,[v,w]]/2$ with nonzero quadratic term. Its components are coprime by the fixed coefficient of $w$. The scalar multiplying the $k$th power is therefore polynomial in the parameter. The degree is at least $2k$ unless zero, whereas the left side has degree at most $k$ by (2). Thus $b$ is killed by a left null vector at the generic point of this divisor. By the adjugate formula $pM^{-1}b$ is polynomial.

Take the polynomial primitive $u_0$ of $pM^{-1}b$ in $z$, homogeneous of degree $k+1$, so $p b=M\partial_z u_0$. Modulo $p$ this implies $[Y,\partial_z u_0]=0$. Hence $u_0$ modulo $p$ is a scalar times $\langle Y,z\rangle^{k+1}$. This scalar is polynomial in $Y$ over the fraction field of the base divisor in $D,s$, since the coefficients of the power have no common divisor. Pairing the equation with $Y$ and cancelling $p$ gives
$$
                \langle Y,b\rangle=\langle Y,\partial_z u_0\rangle .
$$
Modulo $p$ the right side would have $Y$ degree at least $k+2$ if the scalar were nonzero, whereas the left side has degree at most $k+1$. Consequently $u_0$ is divisible by $p$. The positive-$k$ test works coefficientwise with additional spectator labels whenever $\deg_Y b\le k$.

Thus $M^{-1}b$ is polynomial and closed in $z$. Take its polynomial primitive $u$ of degree $k+1$ by contraction with the Euler field and division by $k+1$. Since $u$ depends only on $D,s,Y,z$, it is $d$-closed. Subtract $(d+\delta)u$ from $\mathcal A$. It has no term above $k$ and cancels the Pfaffian contraction at $k$. The remaining term at $k$ is $d$-exact by injectivity of the test. Subtract the full boundary of its primitive and continue downward. All primitives can be taken homogeneous in the indicated degrees. This proves (1).

## The three remaining distributions

Subtract a suitable multiple of $\Delta(\Xi F)$ and the corresponding symmetric lowerings from the original source, using (1) to remove its one-hole part. By the two unprojected identities its new image under $\Delta$ is still a sum of symmetric lowerings. The source need no longer be mixed-highest. It retains its spatial type and diagonal character.

In a representation of this image by lowerings, the lowering coefficients have head excess eighteen. At path excess four they have at most one hole. Since the source now has no holes, the two-hole component of the image is zero. Thus the one-hole part of the lowering coefficients gives a $\delta$-closed one-form of auxiliary degree one. By the degree-one exactness proved above it comes from a scalar of auxiliary degree two. Subtract the **full** lowered expression of this scalar from the coefficients. This leaves their image unchanged since the odd lowerings anticommute and the auxiliary pair is symmetric. The lowering coefficients now have no holes.

In succession test the distributions with a tail-tail singleton, then a mixed double, then a head-head triple. In each test keep the image with a single hole, the same distinguished path and one more head-head double. Besides $X$ with $B$, the only possible mergers removing a head-head singleton are $X$ with a tail-tail singleton giving a mixed double and $X$ with a mixed double giving a head-head triple. These can enter only from an earlier distribution. Therefore at the current step the coefficient equation has the form
$$
        D_{ij}\,\partial_{U_j} f_*=
                   (2s_i I+\operatorname{ad} U_i)W_*
$$
up to a common nonzero scalar, coefficientwise in the distinguished path. Contracting with $P^i$ gives $M W_*=0$. The matrix is generically invertible, so $W_*=0$. It follows that $f_*$ is polynomial in $D,s,Y$ by the same degree-zero calculation.

If the original $D$-degree is $m=3,2,1$, respectively, the width before the final symmetric power on the $s_i$ is at most $3+1+(m-2j)+j=4+m-j$, with $j$ the degree in $Y$. The distinguished path contributes at most one by its exterior jet indices. This width is at most seven, so $\mu_2\le7$. The only case reaching seven has $m=3$ and $j=0$, with the distinguished path a tail-tail singleton. Its spatial factor before the final symmetric strip is
$$
         (\det E)^3\otimes\operatorname{Sym}^3(\Lambda^2 E)\otimes E .
$$
The middle factor has width at most three. Adding one box cannot produce a second row of length four, since that would require adding boxes to both of the first two rows. Thus the second row including the twist is at most six. The last horizontal strip gives $\mu_3\le6$ in all cases. This excludes the fixed spatial type. Projecting the subtractions back to the mixed-highest space gives the required inclusion of kernel in image, proving both bounds.

Finally take three integrated vector slots. By [translation freeness](README.md) we may use spatial types from the pointwise module before the translation quotient. Each vector contributes one exterior four-strip and one symmetric derivative strip. In the target rectangle $(12^5)$, removing the three horizontal strips first leaves the first two rows of length twelve. Removing the three exterior strips next leaves each of these rows of length at least nine, incompatible with the bound.
