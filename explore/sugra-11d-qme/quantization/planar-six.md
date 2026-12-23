# Relative planar cohomology in degrees at most six

For every positive integer $T$ one has
$$
 H^n(\mathfrak{ham}_2,\mathfrak{sl}_2)_{2T}=0,\qquad 0\le n\le6.
$$
Here the planar algebra includes translations, a Hamiltonian of polynomial degree $j$ has weight $j-2$, and the relative algebra is the quadratics. At odd weights there are no invariants by the central element of $SL_2$. The key calculation at $n=6$ uses a collinear pair among five conserving momenta. The theorem needs no finite weight cutoff.

## The symbol with four momenta

Use the [two-translation reduction](planar-chains.md#keeping-both-translations). The argument there applies at every positive weight. With zero or one positive slot there is no invariant, since one irreducible binary form of degree at least three cannot pair with the exterior powers of the two translations. With $h\ge2$ positive slots the two components of total momentum are a regular sequence. Thus one keeps precisely two translations and $h=n-2$ positive slots. The symbol has total polynomial degree $2T+2+2h$.

For $h\ge3$ evaluation on conserving momenta is injective after quotienting by total momentum. Indeed each slot module is the cube of the maximal ideal in its two polynomial variables. Replace one cube at a time by the full polynomial ring. On the cokernel the remaining $h-1$ slots give depth at least two at the origin. At every other point on total momentum zero where the cokernel is supported, some remaining slot is free in its two momentum coordinates. The two components are therefore a regular sequence on the cokernel. The Koszul sequence gives the required injection at every replacement.

For $h=2$ the degree $2T+6$ is greater than six and the same injection holds in that degree. To see the only possible exception, let $A$ be the polynomial ring in two variables and $\mathfrak m$ its maximal homogeneous ideal. The first replacement can have kernel only from
$$
 \operatorname{Tor}_1^A(A/\mathfrak m^3,\mathfrak m^3),
$$
since balancing the two blocks identifies the second momentum with the negative of the first. The presentation of $\mathfrak m^3$ has four cubic generators and three free quartic relations, the differences between adjacent generators multiplied by the appropriate coordinate. Hence this Tor group has degree at most $4+2=6$. The second replacement has no kernel since one block is free. At conservation the sole free momentum has no invariant of positive degree. This proves vanishing through degree four.

Write $[p,q]=\det(p,q)$ for the oriented planar determinant. The three-momentum symbol at $n=5$ can only be a multiple of $[p,q]^{T+4}$ after conservation. It alternates precisely for odd $T$. In that case it has a lift with each momentum in at least three determinants. For example alternate $[p,q]^2[q,r]^2[r,p]^T$ and divide by six.

For $n=6$ take four momenta $p,q,r,s$ with $s=-p-q-r$ and write
$$
 x=[p,q],\qquad y=[p,r],\qquad z=[q,r],\qquad d=T+5.
$$
An invariant symbol is a polynomial $g(x,y,z)$ homogeneous of degree $d$ by the invariant theorem for $SL_2$. These three variables are algebraically independent, as is seen by taking $p,q$ independent and solving for $r$. Since the first momentum has order at least three, write
$$
 g(x,y,z)=H(x,y) z^{d-3}+\text{terms of degree at least four in }x,y ,
$$
with $H$ a homogeneous cubic. Permuting $q,r,s$ permutes $x,y,-x-y$, and $z$ transforms by the sign modulo $(x,y)$. The symbol alternates, so $H$ is symmetric in this triple for even $d$ and alternating for odd $d$. In particular it is a multiple of $xy(x+y)$ for even $d$. For odd $d$ it is a multiple of the Vandermonde on the triple and is determined by $H(0,1)$.

## The five-momentum equation

Use the [positive bracket](planar-chains.md#conserving-waves) on the ordered five momenta
$$
 up,\quad (1-u)p,\quad q,\quad r,\quad s.
$$
A pair in positions $i<j$, counted from zero, gives the determinant times $(-1)^{i+j}$ with the fused momentum first. Set
$$
 B(u)=x\{g(ux,uy,z+(1-u)y)-g(ux,uy,z)\}
      +y\{g(ux,uy,z-(1-u)x)-g(ux,uy,z)\}.
$$
The six pairs meeting exactly one of the first two momenta give $(1-u)B(u)-uB(1-u)$. The pair of the first two has zero determinant. The three remaining pairs use $[q,r]=z$, $[q,s]=x-z$, $[r,s]=y+z$. Their coefficients at $u^3$ use only $H(0,1)$ since the two collinear momenta remain unfused. Writing $l=d-3$, closure at $u^3$ gives
$$
\begin{aligned}
 \tfrac12xy(x+y)g_{zz}(x,y,z)
  ={}&H(x,y)\left(x\big((z+y)^l-z^l\big)
                    +y\big((z-x)^l-z^l\big)\right)\\
   &+H(0,1)\big(-z(x+y)^d+(x-z)(-y)^d-(y+z)(-x)^d\big).
\end{aligned}                                                    \tag{1}
$$
Indeed the two first-order Taylor terms in $B(1-u)$ cancel identically. The second-order terms give the left side. For the pair $q,r$, after reordering, the remaining symbol is evaluated on $up,(1-u)p,q+r,s$ and has coefficient $H(0,1)(x+y)^d$ at $u^3$. The other two pairs give $H(0,1)(-y)^d$ and $H(0,1)(-x)^d$ in the same way.

If $H=0$, then $g_{zz}=0$. Permuting the independent momenta $p,q,r$ shows that $g$ has degree at most one in each of $x,y,z$. Since $d\ge6$, it is zero. In particular closure leaves at most one coefficient.

At even $d$ the three-momentum coboundary supplies that coefficient. Its conserving value, with $m=d-1$ odd, is
$$
 -x(z+y)^m+y(x-z)^m+(x+y)z^m
 -z(-x-y)^m+(x-z)y^m-(y+z)x^m .
$$
Its leading cubic is $-\binom m2 xy(x+y)$. Thus both the degree-five kernel and the degree-six cohomology vanish for this parity.

## Odd determinant degree

Suppose $d\ge9$ odd. Differentiate (1) in $x$ at $x=0$ and cancel $y^2$. This gives
$$
 \tfrac12g_{zz}(0,y,z)=H(0,1)
       \left(y\big((z+y)^l-z^l-l y z^{l-1}\big)
                         -d z y^{d-3}-y^{d-2}\right).
$$
The two coefficients of $g(0,y,z)$ at $y^4 z^{d-4}$ and $y^{d-4}z^4$ are respectively
$$
 \frac{2\binom l3}{(d-4)(d-5)}H(0,1),
 \qquad
 \frac{2\binom l{l-2}}{12}H(0,1).
$$
Exchanging $p,q$ makes $g(0,y,z)$ antisymmetric in $y,z$. The two positive multipliers therefore force $H(0,1)=0$ and hence $g=0$.

For $d=7$ consider the four entries $(z,-y,x,0)$ with their mean subtracted. They are the signed minors giving the linear relation on the momenta, taken modulo the relation from momentum conservation. Permuting the four momenta permutes the four entries and multiplies them by the sign of the permutation. This follows directly by checking adjacent transpositions. Since $d$ is odd, $g$ is symmetric in these mean-zero entries. Write $e_j$ for their elementary symmetric functions. At degree seven the only possible expression is
$$
 e_3(A e_2^2+B e_4)
$$
for constants $A,B$. At $x=y=-t$, $z=-4$ the entries are $(-3,1+t,1-t,1)$. Thus $e_2=-6-t^2$, $e_3=-8+2t^2$, $e_4=-3+3t^2$. The constant and quadratic coefficients must vanish by the positive-slot condition. They require $36A-3B=12A+3B=0$, giving $A=B=0$. This exhausts both parities.

The [arithmetic checks](planar-six.py) compare the $u^3$ identity with direct fusion and verify the three-momentum coboundary signs. The proof uses (1) at arbitrary degree.
