# Transverse rank two with a mixed coefficient

In the [supported first page](README.md#the-filtration), the locus of transverse rank two and map rank three contributes at most $71\,941$ dimensions in degree seventeen. By $b+j=0,1,2,3$ the bounds are $46\,055,23\,015,2\,804,67$. No larger $b+j$ contributes. This count includes the stabilizer brackets and the action of one shear. The [induced bracket calculation](BRACKETS.md) lowers this bound to $4\,149$.

## The orbit

Choose coordinates $x=(x^1,x^2),y,t,z$ and write
$$
 s=((x^1)^2+(x^2)^2)/2,\qquad R=s+zy,\qquad A=dz\wedge dR.
$$
Here $s$ denotes the quadratic polynomial. Completing the square on the rank-two part and using the mixed functional as $y$ gives this form. Rescaling the unused $t$ adjusts the determinant. In the horizontal variables $L=(x,y,t)$ the entries of $d_LR$ are $(x^1,x^2,z,0)$. Their wedge Koszul complex is exact in degrees below three, by the three regular entries. The [linear tangent calculation](RANK3.md#degrees-and-frames) therefore still gives $4+14=18$ independent parameters and twenty-two regular normal equations. The orbit has dimension fifteen. Its normal directions in this component add $y^2/2,yt,t^2/2$ to $R$, by taking the transverse quadratic form on the radical of the original rank-two part.

The following two rows give weights on $x,y,t,z$ and the required total from the [compensated rule](README.md#the-local-calculation).
$$
 \begin{array}{c|rrrr|r}
 &x&y&t&z&\text{total}\\ \hline
 X&1&2&0&0&10\\
 Z&0&-1&2&1&5
 \end{array}
$$
They fix $A$. In $SL_5$ the stabilizer has a one-dimensional torus, rotations of $x$, the simultaneous reflection of $x^1,t$, and the seven shears
$$
 A_i=z\partial_{x^i}-x^i\partial_y,\qquad C_i=x^i\partial_t,
 \qquad B=z\partial_y,\qquad E=z\partial_t,\qquad S=y\partial_t .
$$
Indeed the common line fixes $dz$ up to scale. The transverse quadratic fixes the $x$ coordinates up to a scaled orthogonal transformation and a multiple of $z$. Its mixed term then fixes $y$ up to the compensating $x$ term and a multiple of $z$. The remaining coordinate $t$ is arbitrary subject to determinant one. The only nonzero brackets up to antisymmetry are
$$
 [A_i,C_j]=\delta_{ij}E,\qquad [S,A_i]=C_i,\qquad [S,B]=-E ,
$$
where $\delta_{ij}$ is the displayed Euclidean form on the two $x$ coordinates.

To keep the shear action on linear homology, grade the complex by the number $q$ of positive letters other than $A$. Its differential has three parts $d_K,d_A,d_P$ changing $q$ by $-1,0,1$, respectively. These are the normal Koszul term, the linear term including translation transport, and the remaining positive brackets. For the summand $C_q$ let $Z_q$ and $B_q$ be its $d_K$ cycles and boundaries. Use the subcomplexes
$$
 G^q=Z_q\oplus\bigoplus_{i>q} C_i .
$$
The quotient $G^q/G^{q+1}$ maps onto $Z_q/B_q$ with differential induced by $d_A$. Its kernel is acyclic since $d_K:C_{q+1}/Z_{q+1}\to B_q$ is an isomorphism. In any kernel cycle subtract the differential of the unique preimage of its $B_q$ component. The residual cycle has zero $B_q$ component and hence vanishes. The comparison is equivariant. The regular normal equations give the exterior algebra of their linear relations at the smooth locus, equivalently quadratic vector tests modulo $[A,F_1]$. The remaining normal support is in degree three. Filter by total pole order to obtain the linear differential at the orbit, then take linear homology before stabilizer cohomology.

## Linear homology

For a divergence-free vector $X'=a\partial_z+Y$ with $Y$ horizontal, preservation of $A$ gives
$$
 a=h(z,R),\qquad X'R=-\int_0^R\partial_z h(z,w)\,dw+g(z).
$$
The first equality follows after inverting $z$ and changing $y$ to $R$. Setting $y=0$ excludes poles in $z$. For a monomial $a=z^p R^q$ of order at least two first set $g=0$. Put
$$
 L_0=\tfrac12(x^1\partial_{x^1}+x^2\partial_{x^2})+y\partial_y.
$$
For $q\ge1$ the $x,y$ part $Y'$ of $Y$ can be taken as
$$
 Y'=-\left(\frac{p}{q+1}z^{p-1}R^q+yz^p R^{q-1}\right)L_0 .
$$
The first summand is zero at $p=0$. For $q=0$ take $Y'=-p z^{p-1}L_0-z^{p-1}y\partial_y$. In both cases use $Y^t=-t(\partial_z a+\operatorname{div}Y')$ with the derivative at fixed $x,y,t$. Denote this cycle by $H_{p,q}$. At $a=0$ the term $g$ is divisible by $z$ and gives $V_p=z^p\partial_y$ in the required orders.

At $a=g=0$ the $x,y$ component is a syzygy of $x^1,x^2,z$. It is a Koszul combination of the pairwise syzygies, hence removable by $[A,d\eta]$. Indeed prescribe the three components of $d\eta$ with one $t$ and one $x,y$ index by integrating the three corresponding coefficients of $\eta$ in $t$, setting $\eta_t=0$. The remaining vector is $P(x,y,z)\partial_t$ by divergence. Its exact subspace is the span of the images on $P$ of the $x$ rotation and $x^i\partial_y-z\partial_{x^i}$. For this assertion restrict the $x,y$ part of any closed two-form to $t=0$ and use its polynomial primitive there. Conversely each such primitive works independently of $t$. Modulo the rotation only $s,y,z$ remain. Averaging the coefficient pair of the other two derivatives over $O_2$ gives $x g(s,y,z)$ and the relations
$$
 2s\partial_y g-z(2g+2s\partial_s g)=0,\qquad
 z s^q y^l=\frac{l}{q+1}s^{q+1}y^{l-1}.
$$
Here the expression on the right vanishes for $l=0$. The relations apply with additional powers of $z$. The leading monomials with positive $z$ power are distinct, giving the basis $T_{q,l}=s^q y^l\partial_t$.

For odd cycles the horizontal two-form is removable as in [the horizontal calculation](README.md#the-nondegenerate-common-factor) by degree-two Koszul exactness and polynomial Euler contraction. What remains is $dz\wedge d_L P$. The functions removed are the ideal $(x^1,x^2,z)$ up to constants in the horizontal variables. Indeed the vector images give $X'R+\int_0^R\partial_z h(z,w)\,dw$, belonging to this ideal in positive orders, and already the arbitrary $x,y$ components of $Y$ with $a=0$ realize the whole ideal by correcting divergence in $t$. Write $B_{l,m}$ for $P=y^l t^m$.

## The shear action

On vector and form tests $S$ kills $T$, sends $V_p$ to $-z^p\partial_t$ which is exact, and sends $B_{l,m}$ to $mB_{l+1,m-1}$. For $H_{p,q}$ with $q\ge1$ the commutator has only a $t$ component
$$
 [S,H_{p,q}]^t=
 \frac{2p}{q+1}z^{p-1} y R^q+3z^p y^2 R^{q-1}.
$$
For $q=0$ this component is $2(p+1)z^{p-1}y$. The radial relation sends these expressions to zero at $p>2$ and to a strictly positive multiple of $s^{q+p-1}y^{2-p}$ at $p\le2$. Hence each $H_{p,q}$ with $p\le2$ pairs with one $T_{q+p-1,2-p}$ and these exhaust $T_{q,l}$ with $l\le2$.

Use auxiliary weights $w$ for which $S$ raises cochain weights by two. A pair has weights $-1,1$ and a single trivial letter has weight zero. The binary powers have their usual strings. These choices extend to an auxiliary $\mathfrak{sl}_2$ on each of the indicated strings, hence on their tensor, exterior and symmetric powers. The letter excess $e$ below includes $3$ for each surviving translation dual and $2$ for each constant-form dual. The last column records the simultaneous reflection of $x^1,t$ on scalar letters. The first three rows and translation duals are exterior. Other rows are symmetric.

| Letter | Range | $e$ | $X$ | $Z$ | $w$ | Sign |
|---|---|---:|---:|---:|---:|---:|
| $V_p$ | $p\ge2$ | $2p-3$ | $-2$ | $p+1$ | $0$ | $1$ |
| $H_{p,q}$ | $p+2q\ge2$ | $2p+4q-3$ | $2q$ | $p-1$ | $[p\le2]$ | $1$ |
| $T_{q,l}$ | $2q+l\ge2$ | $4q+2l-3$ | $2(q+l)$ | $-l-2$ | $-[l\le2]$ | $-1$ |
| $B_{l,m}$ | $l+m\ge3$ | $2(l+m)-4$ | $2l-2$ | $2m-l$ | $m-l$ | $(-1)^m$ |
| $y,t$ translation duals | | $3$ | $2,0$ | $-1,2$ | $-1,1$ | $1,-1$ |
| $xx,yt,zt$ form duals | | $2$ | $0,0,2$ | $1,0,-2$ | $0$ | $-1$ |
| $xy,xt$ form duals | | $2$ | $-1,1$ | $2,-1$ | $1,-1$ | doublets |

Indices in the table are nonnegative integers and brackets around conditions take values zero or one. For the two doublets the reflection acts by its ordinary representation and its determinant twist respectively.

Assign filtration weights $1,1,2,2,0$ to shear cochains of types $A_i,C_i,B,E,S$ respectively. Filtering by at least this weight retains all brackets and only the $S$ action on coefficients. First take cohomology of the ideal spanned by $A_i,C_i,B,E$ and then of the quotient spanned by $S$. On that ideal the only differential up to sign is
$$
 d E^*=A_1^*\wedge C_1^*+A_2^*\wedge C_2^* .
$$
This is a nondegenerate alternating form. In exterior degree $u+p$ on the $A,C$ doublets the answer without $E^*$ is the quotient by this form, vanishing above degree two. With $E^*$ use the kernel of wedging with this form, vanishing below degree two. In degree two each removes the line of the form, which has reflection sign $-1$. The factor $B^*$ is independent. Put $v,s'$ equal to the numbers of $B^*,E^*$ and $a=u+p+v+s'$. The $S$ action sends $C^*$ to $A^*$ up to sign. It sends $E^*$ to $B^*$ only at $u+p=2$ on cohomology. Thus the additional weights are
$$
 (X,Z,w)=(-u+p-2v,\ u-2p+2v-s',\ u-p+(v-s')[u+p=2]).
$$
The reflection acts on $A,C$ by the ordinary and twisted doublets and on $B,E$ by $1,-1$. The replay takes charge zero for the rotations, then averages the dimension and reflection trace. The doublet trace on symmetric powers is one in even orders and zero in odd orders, unchanged by a determinant twist. The trace on the exterior square is $-1$.

## The pole count

Write $d=0,1$ for the required quotient shear degree. The table must have total excess $13+3+a+d=16+a+d\le23$. To compute the rank subtraction let $i=0,1$ count $S^*$ temporarily at fixed required excess. This cochain adds $(2,-3)$ to the geometric weight and has sign $-1$. Let $\alpha,\beta$ be the weights before this addition and the poles, minus the targets $10,5$. Put
$$
 \alpha_0=\alpha+2i,\qquad \beta_0=\beta-3i.
$$
The three normal parameters have weights $(2,-2),(0,1),(-2,4)$. Their inverse powers $r_1,r_2,r_3\ge1$ solve the two weight equations precisely when $\alpha$ is even and
$$
 r_3=r_1-\alpha_0/2,\qquad
 r_2=\beta_0+2\alpha_0-2r_1,\qquad
 \max(1,1+\alpha_0/2)\le r_1\le
 \left\lfloor\frac{\beta_0+2\alpha_0-1}{2}\right\rfloor .
$$
Their sum is $\beta+3\alpha/2$. The pole space in this sum is the inverse determinant times a symmetric power of the dual binary quadratic representation. It adds $2(r_1-r_3)=\alpha_0$ to the auxiliary weight. The combined reflection of the poles and $S^*$ is $(-1)^{r_2+i}=(-1)^\beta$.

Let $w$ now include the poles but omit $S^*$. In quotient degree zero keep $i=0,w\ge0$ and subtract $i=1,w\ge2$. In degree one keep $i=1,w\le0$ and subtract $i=0,w\le-2$. This follows string by string because $S$ shifts $(X,Z,w)$ by $(-2,3,2)$ and reverses the reflection sign. Each nonterminal weight cancels against its adjacent weight. The two contributions are
$$
 (519274-451189)+(125108-121252)=71941 .
$$
Later differentials may decrease this bound.

~~~sh
python3 -IB two_mixed.py | cmp - two_mixed.log
~~~
