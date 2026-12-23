# First curvature transition at a pure cube

Consider the overlap left by [the double-root calculation](mixed-simple.md) on $d\ne0$. Fix $d=1,c=0$ by the torus and shear. The noncube condition becomes $(a,b)\ne(0,0)$. We calculate the first transition of the scalar coefficient of $e_5$ on this punctured plane. The two weights of the inputs are $T=7,9$, of scalar degrees $13,15$ after removing $e_5$.

The linear action of the [curvature vertex](../../curvature-coupling/README.md#closing-the-vertex-under-the-cubic-differential) on the two-variable slice is the first Moyal correction. Its leading transition on polynomials, **including arbitrary products** at the two weights, is zero modulo the first differential of the passive Laurent factors, on classes surviving that differential. This is one filtered step. Higher transitions, the second variation and the passage from $d\ne0$ to the union of the mixed charts remain separate.

## The binary gauge action

Use $q=((x^1)^2+(x^2)^2)/2$, $R=q+Z$, $Z=zy+H(y,t)$ and $F=dz\wedge dR$. Denote the binary bracket by
$$
               \{Z,W\}=Z_yW_t-Z_tW_y .
$$
For the linear scalar calculation take $H=P_3=ay^3+by^2t+t^3$. A homogeneous variation at higher weight is represented by a binary potential $H_n$ of degree $n\ge4$.

Here are the reductions giving this description. A linear form variation in the kernel of wedging with $F$ has horizontal part $d_hR\wedge d_h u$, by division through exterior degree two as in the [weighted calculation](adjacent.md#the-lowest-weighted-form). Remove it by a divergence-free field with prescribed $z$ component. The remaining closed variation has a potential with the common $dz$ factor. Successively remove its terms divisible by $x^1,x^2,z$ using respectively the corresponding $x$ components of a field and its $y$ component. Adjust divergence by integration in $t$. These operations use the derivatives of $q+zy$, and their errors from $P_3$ are of higher ordinary Taylor order at fixed weight. They therefore terminate. The constant and quadratic variations with supports are kept separately as in [the three-pole calculation](mixed-two.md#keeping-all-jets-and-the-three-passive-poles).

Suppose that a divergence-free field $X$ gives the binary variation $K$,
$$
                  \mathcal L_X F=dz\wedge dK .
$$
Planar division and the averaging argument for [the double root](mixed-simple.md#exactness-on-vectors) give
$$
 Xz=G_R(z,R),\quad XR=-G_z(z,R)+K,\quad
 K=\partial_z G(z,Z)+\{Z,W\}.                              \tag{1}
$$
The last $\partial_z$ holds $y,t$ fixed. In fact average over $O_2$ and at fixed $z,R$ write the $y,t$ components as a Hamiltonian field. Restriction of its Hamiltonian to $R=Z$ gives $W(z,y,t)$. Conversely choose $Xy=W_t$, $Xt=-W_y$ independent of $q$. Equation (1) makes $Xq$ divisible by $q$, giving a polynomial radial $x$ field with components $x^i(Xq)/(2q)$. Divergence vanishes since $\partial_z(Xz)+\partial_q(Xq)=0$ at fixed $y,t$.

Give $z$ weight two, $y,t$ weight one in (1). For output degree $n$ use $G=z^pR^r$ with $2p+3r=n+2$, including $r=0$. The term $G=R$ gives the $z$ translation and $G=zR$ is at degree three. At $n\ge4$ take all the indicated monomials. Write $W=\sum_j z^j W_j$. At each positive power $z^j$, use $\partial_t W_{j-1}$ to cancel the coefficient. Take zero integration constants for these particular solutions.

At $G=0$ the other columns come from
$$
 W=\sum_{s=0}^q
  \frac{q!\,l!}{(l+s+1)!\,(q-s)!}\,z^s y^{l+s+1} H^{q-s},
 \qquad 3q+l=n-2,\quad q,l\ge0 .                           \tag{2}
$$
Here $q$ in the summation formula is an integer index. The output is $-y^lH^q H_t$, by cancellation between consecutive powers. These choices exhaust the homogeneous solutions: a highest coefficient of $W$ must be a power of $y$. At $z^q$ a power $y^j$ with $j\le q$ is removed by subtracting $z^{q-j} Z^j$ with zero bracket. Otherwise use (2) and descend in $q$. Thus (1) gives the full matrix of binary gauge directions.

The columns are independent on the punctured plane. A zero output in (1) would give a preserving vector, hence $G$ constant by [exactness on vectors](mixed-simple.md#exactness-on-vectors). For (2) the remaining outputs are independent since $y,H$ are algebraically independent and $H_t\ne0$. This calculation also works to first order in a quadratic perturbation of $H$ by the same recursion. In particular it gives the first changes of the linear scalar functions annihilating the columns.

## Curvature and the Moyal correction

In the polarized vertex with two vectors and three potentials take the potential $-R\,dz$ and vary the first vector. Up to the common scalar and sign of the insertion, the resulting covector $\alpha$ is given by
$$
 \alpha_z= B^{ijkl}(X^m)_{ij} R_{klm},
 \qquad \alpha_m=- B^{ijkl}(X^z)_{ij} R_{klm},\qquad
 B^{ijkl}=\varepsilon^{ikrs}\varepsilon^{jluv}R_{ru}R_{sv}.   \tag{3}
$$
The indices in (3) are horizontal, derivatives use flat coordinates, and $\varepsilon$ is the inverse horizontal coordinate volume. Indeed conservation lets both determinants omit the varied momentum. The remaining four momenta in each determinant are horizontal because the final covector is $dz$. The marked field strength gives $dz\wedge dR$. All three markings agree by polarization. On the common-factor family the five-potential vertex gives zero after one potential variation, since four remaining $dz$ factors exceed the three determinants. The four-vector vertex has no linear action at zero vector.

Let $M$ be the determinant of the binary Hessian of $Z$, and let $N$ be the evaluation of its adjugate on two copies of the binary gradient. The corresponding four-variable quantities for $R$ are $M,2qM+N$. Put
$$
 L=6G_{RR}M+2G_{RRR}(2qM+N)
$$
with the derivatives evaluated at $(z,R)$. Differentiating the determinant and its adjugate in (3) gives
$$
 \alpha_h+d_hL=L_q\,d_hR,\qquad
 \alpha_z=2\left(Z_{yyy}W_{ttt}-3Z_{yyt}W_{tty}
                  +3Z_{ytt}W_{tyy}-Z_{ttt}W_{yyy}\right).
$$
For the first identity the two terms in $(X^z)_{ij}$ use $G_{RR}R_{ij}$ and $G_{RRR}R_iR_j$. Their contractions with $B^{ijkl}R_{klm}$ are respectively $6M_m$ and $2((2qM+N)_m-2M R_m)$ before multiplying by the derivatives of $G$. In the second identity only the two $x$ directions remain for the last two Hessians in (3).

To see the constraint from divergence, add $\alpha+dL$ to the one-form variation. Compensate its horizontal part by the change $-L_q$ to $Xz$. Change $Xq$ by $\partial_zL+\alpha_z$ and the new binary variation. Their sum must vanish at $q=0$. Divergence is preserved since $\alpha_z$ and the binary variation are independent of $q$. Consequently, up to the same overall sign, the first correction to the right side of (1) is
$$
 \partial_z\left(6M G_{RR}(z,Z)+2N G_{RRR}(z,Z)\right)
       +2\left(Z_{yyy}W_{ttt}-3Z_{yyt}W_{tty}
                  +3Z_{ytt}W_{tyy}-Z_{ttt}W_{yyy}\right).      \tag{4}
$$
When taking its binary constant coefficient, again correct $W$ to remove all positive $z$ powers.

For comparison the Weyl product with bidifferential exponent $\tau(\partial_y\otimes\partial_t-\partial_t\otimes\partial_y)$ has commutator divided by $2\tau$ equal through $\tau^2$ to the bracket plus $\tau^2/6$ times the parenthesis in (4). Star substitution in $G$ at that order adds $\tau^2(MG_{RR}/2+NG_{RRR}/6)$. This follows by multiplying one more factor of $Z$, since the second bidifferential on $Z,G(Z)$ is $2MG_R+NG_{RR}$. Thus (4) is twelve times the coefficient of $\tau^2$ of this joint action. No identification at the next order is required here.

## Transition matrices over the punctured plane

Use coefficients $g_{n,i}$ of $y^i t^{n-i}$ in $H_n$. The supplementary weight $\delta$ gives $a,b,g_{n,i}$ weights $3,2,i$. It is obtained by varying the spatial weights $(3,3,2,2,4)$ by $(0,0,1,0,-1)$ while keeping the leading terms $q,zy,t^3$ homogeneous. The form shift per ordinary degree changes from $3$ with derivative $-1$. The linear scalar functions are the rows in the kernel of the transpose of (1). On the punctured plane take their homogeneous polynomial basis, denoted by $\phi_{n,i}$, with $i$ now indexing this basis.

The [rational calculation](singular-transition.py) constructs these rows and checks that they give a basis everywhere required. For a column of type $z^pR^r$ the shift is $1-p$, and for (2) it is $l$. An entry in row $j$ has weight $j$ minus this shift. The number of kernel generators is $n+1$ minus the number of columns. Their weights sum to $\sum_{j=0}^n j$ minus the sum of the column shifts. They are independent at $a=0,b=1$. Indeed the determinant of these generators divided by the complementary maximal minors of (1) gives a regular function on the punctured plane, by full column rank. Such a function extends to a polynomial. Its weight is zero by the checked sum and its value is nonzero at this point. It is therefore constant and nonzero. This also verifies the polynomial description for arbitrary products.

Keep a quadratic term $\alpha y^2+\beta yt$ in $H$, after pairing the $t^2$ coefficient by $t$ translation. The passive coordinate is $h=2b\alpha-3a\beta$, since $y$ translation has image $(3a,2b)$. On the $b$ chart take $\alpha=h/(2b)$, on the $a$ chart take $\beta=-h/(3a)$, with the other coefficient zero. Going from the first chart to the second translates $y$ by $-h/(6ab)$ to first order. Let $D_h$ denote the coefficient of $h$ in the first Čech transition of the scalar functions. Let $D_J$ denote the transition of (4) alone.

For a row $x$ of degree $n$, the target matrix of (1) has degree $n+1$ for $D_h$ and $n+4$ for $D_J$. On each chart solve for a row correction annihilating the perturbed gauge columns. Thus if $A$ is the target matrix and $B$ the variation into degree $n$, the row $v$ solves $vA=-xB$. For $D_h$ take the corresponding quadratic changes in each chart. For $D_J$ take (4) on both. The transition is the $b$ solution minus the $a$ solution, **plus** the row
$$
                    \frac{1}{6ab}\,x(\partial_y H_{n+1})
$$
for $D_h$ only. Express the difference in the target kernel basis and keep the terms with both powers of $a,b$ negative. This computes the Čech group since the quotient by the two affine localizations keeps precisely these monomials. The script checks the row equations and the kernel expansions over the rationals. The shifts in $(n,\delta)$ are $(1,-4)$ for $D_h$ and $(4,2)$ for $D_J$.

## The passive transition

Write $f$ for the constant $dz\wedge dt$ coefficient. In passing from the $b$ chart to the $a$ chart the shift $y\mapsto y-h/(6ab)$ has a second effect:
$$
                  f_a=f_b+\frac{h^2}{36 a^2 b}.                  \tag{5}
$$
Indeed the coefficient of $t$ increases by $b(h/(6ab))^2$ from $by^2t$. A change in the coefficient of $y$ is absorbed by translating $z$. These are exact transformations on the family of cubic, quadratic and linear potentials.

For the first filtered step take degree two on $h$, three on $f$, the rotation curvature $\gamma$, the higher deviations and the remaining vector letters, and zero on $a,b$. Count poles with negative sign. This is finite at fixed effective weight on the two charts as in the [three-pole comparison](mixed-two.md#keeping-all-jets-and-the-three-passive-poles), working over their parameter rings. Each of the two local calculations keeps the linear scalar functions, polynomial products and passive Laurent factors at the preserving step. At increment one the only possible nonlinear substitution is a term in $h^2$ in a degree-three coordinate. In the classical vector differential a pure $h^2$ term vanishes since the quadratic potential still has a common $dz$ factor. In the change of charts (5) is the entire such term. Indeed the pure quadratic family just used has no higher jets or rotation curvature, and the affine translations preserve the volume. The paired residues are unchanged under their simultaneous coordinate and differential transformations. Thus the first transition on the scalar page, up to the orientation sign, is
$$
                         \frac{h^2}{36a^2b}\partial_f .           \tag{6}
$$

For a direct description of the full change (5), fix $m=2r+s$ on $f^{-r}h^{-s}$, $r,s\ge1$, and put $N=\lfloor(m-3)/2\rfloor$. Represent each word with $j=r-1$ by
$$
 f^{-j-1}h^{-m+2j+2}\longleftrightarrow
          \binom Nj U^{N-j}V^j,\qquad 0\le j\le N .
$$
This is an identification of vector spaces. The binomial series of (5) is exactly
$$
 U_a=U_b-\frac{V}{36a^2 b},\qquad V_a=V_b=V .
$$
The global sections $X=bU_b$ and $Y=a^2U_a$ give a basis with determinant $-1/36$. Multiplication by $h$ is the identity from even $m$ to $m-1$. At odd $m$ it is $(b\partial_X+a^2\partial_Y)/N$, zero at $N=0$. This follows by differentiating the binomial basis in $U$ and dropping $j=N$. These statements concern (5) alone. In particular multiplication by $h$ cannot be inverted on its Laurent modules by an arbitrary choice of representatives.

## Leading cancellation for all products

At the preserving step of the first curvature variation the positive jets give (4). The insertion vanishes on all common-factor fields with zero vector by the determinant count above, and on a constant form perturbation by the [Euler derivative identity](../../curvature-coupling/fourth-order/README.md#the-ten-constant-two-form-actions). In particular the linear rotation-curvature variation, represented by $dy\wedge dt$, requires no additional form equation. Use the varied curvature as coordinate as in the [deformed comparison](mixed-two.md#the-absolute-obstruction). A term on $f$ would give a Čech class of a linear scalar function of degree five and weight two, since the shifts are $(4,2)$. Its generator weights $4,4,5$ do not allow two strictly negative powers of weights three and two. The passive $h$ has smaller filtration degree than the vector letters, so its variation does not enter this step.

In the [absolute scalar comparison](mixed-two.md#the-absolute-obstruction) retain $e_3$ and powers $\gamma^{-u}$, $u=1,2$, by surjectivity of the curvature square. There are five translation residues, three passive shifts and $e_3$, accounting for ordinary degree $10+3+3=16$ in addition to $e_5$. At input degree $T+11$ put $d'=T-10$. For $f^{-r}h^{-s}\gamma^{-u}p$ let $w$ sum $n-3$ over the generators in $p$ and let $v=\delta(p)$. The weight equations are
$$
 w=\frac{7T-3d'}{2}-2r-s-3u,\qquad
 v=d'+4s+2u .
$$
Indeed the effective weights of $f,h,\gamma$ are $-4,-2,-6$, and their $\delta$ weights are $0,4,2$. A generator of degree $n$ then satisfies $n\le30$ and $v\le 5+4(30-n)$ for $T=7,9$. At $n=28,29,30$ the smallest generator weights are $18,19,20$, exceeding this upper bound. Thus $n\le27$ suffices.

The [exact replay](singular-transition.log) gives two facts.
* Every term of $D_J$ on a generator through degree $27$ has both exponents equal to $-1$, hence is a multiple of $1/(ab)$.
* Every generator of degree $n\le30$ and weight $v$ satisfies $3(n-3)\le5v$. Consequently $3w\le5v$ for every polynomial word.

Apply the first fact by the product rule. If $s>2$, surviving (6) requires each coefficient in the generator basis to belong to $(a^2,b)$. Indeed differentiation of $f^{-r}$ has nonzero coefficient $-r$, and multiplication by $1/(a^2b)$ kills precisely this ideal in the Čech quotient. Distinct Laurent exponents give distinct outputs. These coefficients kill $D_J$ in the quotient.

For $s=1,2$ and $r\ge2$, every output is already in the image of (6), since
$$
 \frac{h^2}{36a^2b}\partial_f
       \left(\frac{-36a}{r-1}f^{-r+1}h^{-s-2}\right)
                       =\frac{1}{ab} f^{-r}h^{-s} .
$$
The case $r=1,s\le2$ is empty by the second fact. Indeed
$$
          3w-5v= T+89-23s-19u>0
$$
at these values. This proves the leading cancellation. All the operations may be taken before finite frame invariants by averaging.

Independently, for the transition linear in the Hessian the replay verifies an identity on the generator module through degree $27$. There is a polynomial linear substitution $B$ of shift $(3,6)$ such that
$$
                      D_J=D_hB-BD_h .
$$
The allowed substitutions send a generator of weight $v$ to one at degree $n+3$ of weight $w$ times $a^i b^j$, $3i+2j=v+6-w$. The rational system has 688 contributing unknowns and 264 equations, of rank 203 both before and after appending $D_J$. The two operators and $B$ extend by the product rule. This identity does not remove the additional terms obtained by keeping the full transition (5), or any later classical or curvature variation.

Run `python3 -IB singular-transition.py | cmp - singular-transition.log` with Python FLINT.
