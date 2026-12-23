# Detection on the full normal algebra and the first scalar invariant

Let $\mathfrak s$ be the formal divergence-free fields in three variables, with Taylor weight $i-1$ at homogeneous order $i$. Use the normal equations
$$
 QX=-[X,X]/2,\qquad QY=-[X,Y],\qquad v=Y(0)
$$
of [the normal projection](scalar-normal.md). Count $Y$ letters by $r$, with signed powers in localizations. At any Taylor weight $w$ the group
$$
                H^{r+6}_{v=0}(\mathfrak s\ltimes\Pi\mathfrak s)_{w,r}       \tag{1}
$$
is detected injectively by the [shift residue](companion.md#restriction-and-residue) on arbitrary nonlinear $Y$ with generic diagonal linear matrix $M$. In particular, there is no extra scalar class in this **normal** group supported only at singular linear matrices. The full ambient problem also has mixed jets.

For $w=3$, $r=T-2$, $T=2k-3\ge11$, impose the radial vanishing on the first nonlinear coefficient that holds for an [ambient scalar restriction](companion.md#the-normal-euler-variation-and-the-translation-area). The resulting normal subspace of (1) is isomorphic to the homogeneous symmetric polynomials in the three trace-zero eigenvalues of degree $T-19$. In particular the degree threshold in the [scalar bound](scalar-multiplicity.md) at $R=1$ is attained in the normal problem. We give the classes explicitly. This does not assert extension to the full five-dimensional algebra or existence of a plane class of the required degree.

## Highest support pole

Use the all-negative Laurent row of the three coordinates $v$, shifted by three. Introduce polynomial labels $a_i$ for the derivatives $\partial/\partial v^i$ on the generator $1/(v^1v^2v^3)$. A monomial of degree $b$ in $a$ represents total pole order $3+b$. In (1) there are exactly three exterior vector letters since the degree is $r+6$. Writing $\tau=X(0)$, the number of translations is at most three. Every other letter has nonnegative Taylor weight, so $b\le w$. At fixed $b$ there are $r+3+b$ positive $Y$ jets. All spaces are finite in the indicated degrees, including the adjacent degrees. One may work with $SL_3$ invariants by the Cartan insertion of linear fields and reductivity.

The only part of $Q$ increasing $b$ is multiplication by
$$
             -\tau^j M^i{}_j a_i,\qquad M=\partial Y(0).
$$
Indeed $Qv=-M\tau+(\partial X)(0)v$. The three components of $M^{\mathsf t}a$ form a regular sequence in the polynomial ring of the traceless matrix and $a$. At $a\ne0$ the map $M\mapsto M^{\mathsf t}a$ is onto. At $a=0$ the codimension is three already. The quotient is reduced: it is a complete intersection, smooth for $a\ne0$ and at $a=0$ with $M$ invertible. These sets meet each irreducible component densely, since the first is a vector bundle over the punctured three-space and the second is open dense on the zero section.

Thus the highest pole part of a cocycle can be reduced by a boundary to
$$
             \tau^1\tau^2\tau^3\, I_b(M,Y_2,Y_3,\ldots;a)
                              \pmod{M^{\mathsf t}a},                \tag{2}
$$
where $Y_i$ is the order-$i$ homogeneous term. This is the top Koszul quotient at three translations. No positive vector slot remains at this degree. A zero class there allows subtraction of the full $Q$-boundary of the Koszul primitive at $b-1$, lowering the highest pole. At $b=0$ no Koszul boundary is possible. For $b>0$, a nonzero (2) is detected at $a\ne0$ and a generic rank-two $M$ with distinct roots, since $I_b$ vanishes at $a=0$. For $b=0$ one can use generic invertible $M$.

## Exact pole order at rank two

Substitute $X(y)=\tau$, $Y(y)=Y(y+s)$ with the right-hand field vanishing at zero before translation, and $Ds=-\tau$. The repeated letter denotes the substituted field on the left and the independent series on the right. For $\det M\ne0$ change variables from the shift $s$ to $v=Y(s)$. An $a^\beta$ component in (2), with coefficient $I_\beta$, contributes
$$
 (-1)^{|\beta|}\left.\partial_v^\beta
 \frac{I_\beta(\text{positive jets of }Y\text{ at }s(v))}
                    {\det\partial Y(s(v))}\right|_{v=0}.           \tag{3}
$$
This is the coefficient of the top de Rham residue by the ordinary power-series change of variables. Terms with a positive $X$ jet do not contribute.

Take $M=\operatorname{diag}(\lambda,\mu,-\mu-\lambda)$ with $\mu\ne0$, and set $s^1=\lambda t$, $s^i=\lambda^2 z^i$ for $i=2,3$, $v=\lambda^2 u$. At $\lambda=0$ the resulting equations for $u$ are
$$
    u^1=t+A t^2,\qquad u^2=\mu z^2+B t^2,\qquad
    u^3=-\mu z^3+C t^2,
$$
where $(A,B,C)$ is the coefficient of $(y^1)^2$ in $Y_2$. They have a regular formal inverse at the origin, also over the power-series ring in $\lambda$. The determinant in (3), divided by $\lambda$, reduces to $-\mu^2(1+2At)$. The numerator reduces to its value at $s=0$. Therefore the coefficient of $\lambda^{-2b-1}$ in the residue is exactly
$$
         -\frac{b!}{\mu^2}\binom{2b}{b} A^b
                 I_b(\operatorname{diag}(0,\mu,-\mu),Y_2,\ldots;e^1) .     \tag{4}
$$
Here $e^1$ is the first coordinate covector. Indeed $(1+2At)^{-1}=(1+4Au^1)^{-1/2}$, so only derivatives in $u^1$ can enter. Lower poles give strictly smaller orders. The leading polynomial is nonzero for $b>0$ by (2), equivariance and the freedom of the indicated quadratic coefficient subject to divergence. At $b=0$ the residue is simply $I_0/\det M$.

This proves injectivity in (1). Moreover any class whose residue on arbitrary nonlinear inputs has pole order at most two at a generic rank-two point has a representative
$$
             \frac{\tau^1\tau^2\tau^3}{v^1 v^2 v^3}\,
                                 I(M,Y_2,Y_3,\ldots).             \tag{5}
$$
Its polynomial $I$ is unique and invariant under formal volume-preserving coordinate changes fixing the origin. In fact the top Koszul kernel at $b=0$ has only the three translations, and the remaining closure equation is precisely invariance. Constant-form factors in positive jet variations kill the simple pole, translation transport repeats a translation, and the two linear volume actions have trace zero. Conversely every such invariant of the prescribed degrees gives (5).

## The first nonlinear scalar

At $w=3$ write $y=(y^1,y^2,y^3)$ and $t=y^1y^2y^3$ for this paragraph. For a generic diagonal $M$ the first nonlinear normal form consists of the term $t C y$ with $C$ diagonal traceless. Radial vanishing means zero when $C=M$. Write the scalar residue on this term as
$$
            \Phi(M)\,\omega(M,C),\qquad
            \omega(M,C)=\lambda_1 C^2{}_2-\lambda_2 C^1{}_1 ,
$$
where $\lambda_i$ are the eigenvalues of $M$. The function $\Phi$ is symmetric of degree $T-4$: the area and the product $t$ change by the same sign under determinant-one lifts of permutations. The [repeated-root and cubic multiplicities](scalar-multiplicity.md#eigenvalue-divisors) together with the [rank-two and two low-count tests](scalar-multiplicity.md#the-rank-two-limit-at-index-one) give
$$
 \Phi(M)=\det M\ \Delta^2
              \prod_{i\ne j}(2\lambda_i-\lambda_j)\ P(M),
 \qquad
 \Delta=\prod_{i<j}(\lambda_j-\lambda_i).                          \tag{6}
$$
Those tests use only the normal equations, regularity before restricting $M$, invariance and radial vanishing in this case. In particular the first vertical algebra excludes the signed counts zero and one, and the puncture obstruction uses $T-1\ne0$. Thus $P$ is symmetric polynomial of degree $T-19$. There is no other term on the commuting form at this weight.

Here is the converse and the extension to arbitrary nonlinear normal inputs. Use the spatial Lie bracket, writing $My$ for the linear field. On generic matrices solve
$$
      [My,Z_2]=Y_2,\qquad
      W_4=Y_4+[Z_2,Y_3]+\tfrac13[Z_2,[Z_2,Y_2]] .                \tag{7}
$$
In a determinant-one eigenframe let $C^i{}_i$ be the coefficient of $t y^i$ in $W_4^i$. Take the polynomial in (5) to be
$$
                        I=\det M\,\Phi(M)\,\omega(M,C).           \tag{8}
$$
Indeed conjugation by $\exp(\operatorname{ad}_{Z_2})$ removes $Y_2$. At order four the double and triple commutators with $Y_2,My$ give $1/2-1/6=1/3$. Removing the cubic term then has no effect in order four. The remaining degree-four changes are brackets with $My$, whose toric projection vanishes. Any transformation between two such normal forms has no quadratic or cubic generator for generic eigenvalues. This proves invariance under nonlinear changes, and the remaining freedom of diagonal frame and permutation preserves (8). These arguments also show that the original residue on arbitrary inputs is given by $\Phi\omega$ with (7), since the residue itself is invariant by [normal insertion](companion.md#the-normal-euler-variation-and-the-translation-area). At fixed Taylor weight the residue on generic normal forms is homogeneous of that weight by the shift substitution. Thus the first toric test detects the entire group subject to radial vanishing.

To see polynomiality of (8), it is rational before checking the divisors. The quadratic inverse is a rational matrix operation, and the eigenframe expression descends by the diagonal and permutation invariances. It suffices to check the following possible poles.

* At distinct roots the quadratic adjoint has eigenvalues $\lambda_i+\lambda_j-\lambda_l$. Along a determinant line its inverse has at most simple poles in a regular eigenframe. The two powers of the determinant in (8) suffice even for the double commutator.
* At a cubic line the only singular quadratic mode is $(y^i)^2\partial_j$ with $2\lambda_i=\lambda_j$. A double use has zero toric projection, since the other quadratic mode would need exponent minus output label equal to $(-3,3,1)$ in the order $i,j,l$ of the three axes. A quadratic vector has each such entry at least $-1$. Thus the one corresponding factor in (6) suffices.
* At a generic repeated root the quadratic adjoint is invertible, also on a Jordan block, since $(\mu,\mu,-2\mu)$ has no quadratic resonance for $\mu\ne0$. Use a cyclic frame $v_0,Mv_0,M^2v_0$ for a constant vector $v_0$. In this frame the eigenvector columns are $(\lambda_i^2-b,\lambda_i,1)$ with $b=\operatorname{tr}(M^2)/2$. Their determinant is $\Delta$ up to sign. In the original coordinates let their matrix be $U$. The transform $U^{-1}W_4(Uy)$ uses one inverse determinant, and normalizing the frame to determinant one divides each toric coefficient by another $\det U$. Both are cleared by $\Delta^2$, since the cyclic frame has invertible determinant on this chart. Cyclic matrices cover the generic repeated-root divisor: with a repeated nonzero root the semisimple orbit has dimension four and only one eigenvalue parameter, whereas the Jordan orbit has dimension six. Matrices with three equal roots are nilpotent of dimension at most six in the traceless space of dimension eight.

Thus (8) has no divisorial pole on the affine jet space and is polynomial. It has $T+1=r+3$ positive form factors and Taylor weight three. This constructs (5) for every (6). By injectivity there are no further classes under the radial condition. Equivalently the dimension is the number of pairs of nonnegative integers $i,j$ solving $2i+3j=T-19$, using the two generators $\operatorname{tr}(M^2)$ and $\det M$.

## A test on integrated interactions

For an ambient frame-free scalar at $R=1$, the normal and plane degrees are $T+4,8$ and the plane weight is $2(T-1)$. In the split restriction keep exactly three normal vector inputs, $T-2$ normal form inputs and six planar Hamiltonian vector inputs on integrated symbols. These counts result from removing the three normal and two plane translations. Normal and plane total momenta vanish separately. At $T\ge19$ the classes in (8) give a basis of possible normal coefficients of that planar class, after the following operation.

For the normal part put $D_iY=\partial_iX$, $D_iX=0$ and prolong to jets. In the [finite support lift](../zero-first/origin.md#the-connecting-map-on-representatives) of (5), clearing the three poles requires a factor of $v$ at every step. Only the term $(v\cdot\partial)X$ in the form variation can do this, since differentiating a pole increases its order first. Thus the ordinary coefficient at $\tau^1\tau^2\tau^3$ is
$$
                            -D_1D_2D_3 I .                       \tag{9}
$$
This sign puts the translation letters on the left before the degree orientation of integrated projection. The Čech indices are removed in decreasing order and the three odd operations pass the three translations. In particular on normal waves the three marked vector slots yield the determinant of their three momenta, by alternating their three derivatives.

The normal support-to-ordinary map is an isomorphism by the [puncture bound](scalar-normal.md#the-puncture), since $3+3(T-2)>0$. The normal top translation projection computes ordinary cohomology here: in the argument for [three translations](scalar-normal.md#ordinary-cochains), keep all normal form slots and truncate normal vectors at order one. Each slot module has depth at least one by the covector presentation modulo momentum, and the number of slots is at least $T-2$. The three total momenta are therefore regular by the same depth proof. The planar top projection likewise uses two total momenta, with the single-slot Hamiltonian ideal squared when linear fields are retained. The [relative calculation](planar-low.md#from-translation-cochains-to-four-balanced-momenta) gives all absolute classes in this degree: the possible partner in degree five and the curvature source in degree four vanish. Use a cycle of the absolute integrated plane complex, allowing linear slots on the cycle. Restriction on ordinary cochains commutes with both projections taken together by inserting the five translations in block order. Hence after testing on a planar cycle, comparison modulo normal boundaries with the independent classes (9) recovers the scalar coefficients. Only the normal profiles $Y_4$, $Y_3Y_2$, $Y_2^3$ besides powers of $M$ can occur before the three derivatives, by Taylor weight. Neither mixed-field insertions nor evaluation of a heat integral are needed to define this test. Determining the value for an actual bulk residual still requires its restricted symbol.

Run the [rational checks](scalar-residue.py) for (4), the six cubic lines and the infinitesimal action of all 74 positive vector generators through degree four, and compare with [the transcript](scalar-residue.log).
