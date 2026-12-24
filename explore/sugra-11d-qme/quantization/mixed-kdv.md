# A KdV equation on the three-square family

The [unit curvature vertex](../curvature-coupling/#closing-the-vertex-under-the-cubic-differential) $J$ gives an exact third derivative on a scalar family with the last constant and the mixed first jet both free. There are two statements.

* The classical differential $Q$ plus the curvature variation $\lambda V_J$ restricts to the family below, with arbitrary profiles of the three odd functions.
* Modulo products of two Taylor coefficients of the third odd function, **every higher term** of the [grounded operator](grounded-contact.md) restricts to zero, at each order at which the strict interaction is defined. This includes the two-loop term of order three. The assertion applies to the linearization on functions of jets.

The [unrestricted profile calculation](mixed-kdv-lift.md) below removes the quotient on the odd function and gives all-order lifts on the two-ghost subfamily. Neither argument assumes a solution at any subsequent order.

## Scalar restriction

Use $q=\tfrac12\sum_{\substack{1\le i\le3\\\text{Cartesian metric}}}(x^i)^2$, $E_x=x^i\partial_{x^i}$ in the three Cartesian coordinates and take $H=H(z,y)$ with $H(z,0)=0$. In the [scalar lift](odd/regular.md#the-scalar-differential) take $a=a(z)$ and $D(z,q)=\chi(z)+\theta(z)q$, with all three functions odd. A prime on such a function denotes $\partial_z$. The field and potential are
$$
\begin{aligned}
 R&=q+H,&\gamma&=-R\,dz,& F&=dz\wedge dR,\\
 X&=a\partial_z+
    \left(\chi+\tfrac12 a'y+\theta(q+\tfrac32H)\right)\partial_y
       -\tfrac12(a'+\theta H_y)E_x .
\end{aligned}
$$
In particular $\operatorname{div}X=a'+a'/2+3\theta H_y/2-3(a'+\theta H_y)/2=0$. Let $g$ be the cubic coupling, set to one on the calibrated branch. Write $H_i(z)=\partial_y^iH(z,0)$ for the unscaled derivatives and $\delta$ for the restricted operator. Then
$$
\begin{aligned}
 \delta a&=-aa',&
 \delta\theta&=-a\theta'+\tfrac32a'\theta,\\
 \delta\chi&=-a\chi'-\chi a'/2-\tfrac32\chi\theta H_1,\\
 \delta H&=-aH_z-a'H-\tfrac12a'yH_y-\chi(H_y-H_1)\\
 &\hspace{1cm}-\theta\left(\tfrac32 HH_y+3g\lambda(H_{yyy}-H_3)\right).
\end{aligned} \tag{1}
$$
The subtractions set the potential to zero at $y=0$. In the curvature direction the transport term $3HH_y/2$ and the dispersion term $3g\lambda H_{yyy}$ give the KdV equation, with the spatially constant term in $y$ removed. This is an infinitesimal action. The coefficient of $\theta$ is a vector field on potentials.

The cubic terms in (1) follow directly from $QF=-\mathcal L_XF$ and $QX=-X\cdot\partial X$, since $F\wedge F=0$. For example the $\theta$ coefficient of $XR$ is $-qH_y+(q+3H/2)H_y$. Reading $X^y$ at $y=0$ gives the two remaining odd coefficients. The additional term of $\delta H$ never changes $\delta X$ since its occurrences there are multiplied by $\theta$ without $z$ derivatives. In particular $\theta^2=0$ suffices for this identity even with unrestricted profiles.

## The Euler derivative of the first correction

To see which terms of $V_J$ survive, test one component at a point using the covector dual to an $X$ component or an upper test for an $F$ component. For the latter at most one upper index can be $z$ by antisymmetry. Let $r=1$ for an $X$ component and $r=0$ for an $F$ component. Among the four remaining fields let $A$ count vector terms containing $a,\chi$, let $B$ count terms containing $\theta$, and write $w=4-A-B$ for the form count. The required net covariant weight in each coordinate direction is
$$
               \ell=2+\frac{1+r-A-B}{2}.
$$
This is the determinant exponent derived below at order one.

Every form supplies a $dz$. Every remaining $a,\chi$ vector supplies at least one net $z$ derivative, counting an upper $z$ negatively. Indeed the varied $J$ has at least two derivatives per remaining vector by [the polarization](mixed-uniform.md#1-normalization-of-the-frame-family). The vertical coefficient $a$ needs two $z$ derivatives and the other components are at most linear in the transverse coordinates. The $B$ copies of $\theta$ require distinct $z$ derivatives by antisymmetry. Thus
$$
 0\ge 2\left(w+A+\binom B2-1+r-\ell\right)
      =(B-1)^2+A+r.
$$
Only the action on $F$ with a single $\theta$ vector and three potentials survives. In particular $V_JX=0$. The Euler derivatives are prolonged by total derivatives after this pointwise test.

For the surviving term the two unmarked potentials give the horizontal covector determinants on the four coordinates $(x^1,x^2,x^3,y)$. The signs from $\gamma=-R\,dz$ cancel. Use the oriented horizontal inverse volume $\epsilon$ and horizontal derivative indices $a,b,c,d,e,f,h,i$ in this formula only. For a spatial index $\mu$ the left Euler derivative in $X$ is
$$
 \frac{g}{2}\,
 \epsilon^{abcd}\epsilon^{efhi}
 (\partial_a\partial_e F_{\mu\nu})
 (\partial_b\partial_f X^\nu)
 (\partial_c\partial_h R)
 (\partial_d\partial_i R).
                                                        \tag{2}
$$
Indeed in the two determinants choose the four independent momenta of the two vectors and the two unmarked potentials. Integrating the two derivatives off the varied vector puts both on the marked field strength. Any derivative on another determinant slot vanishes by antisymmetry. The three choices of mark give $3/3!=1/2$ with the remaining potentials equal.

Only the two $y$ derivatives and the antisymmetric pair $z,y$ survive on the first factor of (2). The two remaining Hessians are the Cartesian metric on the three $x$ coordinates. Their contraction yields twice the inverse metric, canceling the half. Since $X^z$ has zero horizontal Hessian and the horizontal $x$ Laplacian of the $\theta$ part of $X^y$ is $3\theta$, (2) gives
$$
          V_J\gamma=3g\theta H_{yyy}\,dz\quad
                  \text{modulo exact one-forms}.
$$
The sign agrees with the left variation of $X^\mu X^\nu F_{\mu\nu}/2$, which is $-\iota_XF$. Taking $d$ gives (1).

## Higher orders with one KdV profile insertion

Take the quotient by all products $\theta^{(i)}\theta^{(j)}$ of derivatives in $z$. This ideal is preserved by (1). In each term entering the [grounded operator](grounded-contact.md#grounding-at-the-insertion) use $d$ root flags and let $r$ of them be vector flags. Now $B\le1$. At perturbative order $j$ the remaining external fields have form count
$$
             w=2j+d+1-A-B .
$$
The net covariant weight per coordinate including all root tests is
$$
             \ell=j+(w-d+r)/2=2j+(1+r-A-B)/2.
$$
Indeed on $N$ fields with $w'$ form slots written using potentials and $p$ derivatives the principal weight is $2p-2N-w'$. The excess of covectors over vectors is $p+2w'-N$. The increments are $10j$ in principal weight, $2j+1$ in field count and $w'-w'_{\rm in}=w-d+r$ in form count. Dividing the excess increment by five gives the stated result, since determinant one transformations preserve the operator. This is a weight count on the coefficient of the differentiated root flags with all untouched root factors suppressed. Extra derivatives at the root are evaluated on linear combinations of the other momenta. Each derivative index pairs with one such momentum and cannot add a free covector to these bounds.

Under scaling of the three $x$ directions together, every form and every $\theta$ vector contributes at most two net covectors. The other vectors have nonpositive weight. The $r$ root vector tests add at most $r$. Thus the surplus
$$
 L=2(w+B)+r-3\ell\ge0,\qquad
 2L=1+4d-4j-A+3B-r,\qquad
 \ell-r=L+4j-2d-2B
$$
is necessary. At $j\ge2$ one has $j\ge d$, since a tree has $d=1$ and at $2s>0$ loops $d\le2s+1$, $j\ge3s$. In particular $\ell>r$, so some external factor must supply positive net $y$ weight. Such a factor loses at least two $x$ covectors from the upper bound. The form comes from $q$ or $H$ separately. A $\theta$ vector supplying $y$ weight comes from $H\partial_y$ or $H_y E_x$, and $a,\chi$ terms have nonpositive net $y$ weight. Consequently $L\ge2$ and
$$
             A+r+4(j-d)+3(1-B)\le0.
$$
Only $B=1$, $A=r=0$, $j=d$ remain. This forces the classical two-loop contact with $j=d=3$.

## The trivalent root at two loops

The eleven other vertices have total internal valence $23$, so there is exactly one further trivalent vertex. All others are bivalent by the [bridge and cut-vertex vanishing](grounded-contact.md#grounding-at-the-insertion). The graph consists of three paths joining these two vertices. Thirteen edges consume thirteen vector flags. With one external vector the other vertices are seven $XXF$ and four potential cubics. A bivalent potential cubic has an external $F$ containing $dz$.

Along a path a bivalent potential cubic sends an incident potential to a horizontal vector, meaning one with zero $z$ component. It kills a multiple of $dz$. Both facts follow from the polarized variation $\eta\wedge d\zeta\wedge F$. A bivalent $XXF$ with external $F$ sends a horizontal vector to a multiple of $dz$. With external $X$ it preserves horizontal vectors in one direction and preserves multiples of $dz$ in the other, since $X^z=0$ here. These two statements follow by contracting $F(X,U)$ with momentum $p$ in the varied potential, giving the combination of $p(X)U$ and $p(U)X$. They hold at every edge current.

Two bivalent potential cubics on the same path therefore give zero. If the other trivalent end is $XXF$, there would be four such vertices on three paths. If the other end is a potential cubic, each path must contain one. At that end all three incident potentials would be multiples of $dz$, again zero. Thus every higher rooted term vanishes in the stated quotient. This uses the actual two-loop bound on root order.

## The Bianchi symbol and a surviving supported input

Set $a=0$ and take $H,\chi,\theta$ independent of $z$. Put $u_i=\partial_y^iH(0)$, $i\ge1$. At fixed lowest polynomial degree in the $u_i$, the classical and first curvature differentials are
$$
       -\chi\sum_{\substack{i\ge1\\\text{derivative jets}}}u_{i+1}\partial_{u_i},
       \qquad -3g\theta\sum_{\substack{i\ge1\\\text{derivative jets}}}u_{i+3}\partial_{u_i},
$$
where the index runs over the positive jets of $H$. On $l>0$ labelled factors send $u_i$ to $p^i$ in each slot. On this symbol the classical translation acts by the sum of the $l$ frequencies and the next term by the sum of their cubes. The former is injective. Modulo its image the latter is injective for $l\ge3$, since the quotient polynomial ring is a domain and $(1,1,-2,0,\ldots)$ gives $-6$ on the hyperplane. The common factor of the $l$ frequencies on the input module is stripped before taking the quotient. Symmetric projection is exact. At $l=1,2$ the cubic sum is zero on the hyperplane. This gives an injective first Bianchi test in exterior degree one on this associated piece for $g\ne0$ and $l\ge3$.

One cannot use that symbol as an unrestricted contraction on support. In the last Laurent quotient by regular powers of $u_1$, consider the closed classical input $\chi/u_1$. It cannot be a boundary, since acting by translation on a primitive with highest pole $p>0$ produces a nonzero $\chi$ term of pole $p+1$ with multiplier $p u_2$. Yet the first Bianchi equation is solvable. Define the derivation $B$ here by its value $B u_i=\partial_y^i(HH_y)(0)$, and put
$$
 P=\frac{u_4}{u_1^3}-\frac{5u_2u_3}{u_1^4}
                   +\frac{5u_2^3}{u_1^5}.
$$
Then
$$
 (B-u_1)u_1^{-1}=-2,\qquad (B-u_1)P=\frac{u_4}{u_1^2},\qquad
 \delta\left[\chi\left(u_1^{-1}+2g\lambda P\right)\right]=0
          \pmod{\lambda^2,\ \text{regular terms}}.
$$
Thus even a nonzero supported class of this restriction can survive the first Bianchi test. This example concerns the restricted scalar algebra only. No nonzero global obstruction follows.

Run `python3 -IB mixed-kdv.py | cmp - mixed-kdv.log` for the horizontal contraction, the degree bounds, the branch enumeration, the pole and the square of (1) through eight derivatives.
