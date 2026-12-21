# Three probes with a marked parallel layer

Number the graphs from zero in [the fourth-order census](interval_four.py), before the rank test. At $h=4,L=3$ the two graphs 4 and 22 together shift the symmetric line projection to the bulk bracket by the following coefficient of $s^6 V^2$,
$$
 \begin{aligned}
 &\frac{574936872614776298822196978410107}{136310911351364931646061076480000000}
 -\frac{139700269191428168649221897831}{67012271479003901944041308160000}\pi^2\\
 &\hspace{15mm}+\frac{6012292765473653}{1999045830253215744}
      \left(\pi^2\log 2-\frac76\zeta(3)\right).
 \end{aligned}                                                       \tag{1}
$$
The last expression occurs in each [individual value](interval_angles.log). This is an identity of periods. It makes no claim of linear independence of these constants. In the [sum over all intervals](interval_all.md), the other intervals must supply the difference from the two-channel bulk and rational line result.

## The three-probe graph

Use the [ordered heat kernel](interval_four.md#folded-kernel-including-time-order). The ring corners $A,B,C$ carry probes in this order, with pendant lengths $f,l,h$ respectively. Here $h$ in an edge list is a length. The edges $B A,A C$ have lengths $b,c$. The edge $B C$ of effective resistance $T$ contains both ghost marks. Use its [two-path chart](interval_k4.md#the-two-placements-of-the-wilson-root) with left and right lead fractions $1-x-r,r$, path resistances $Tx/u,Tx/(1-u)$, and mark tails $m,n$. For $i=0$ both marks are on the second path, $1>m>n>0$. For $i=1$ the first mark is on the first path and the second on the second path, independently. These are graphs 4 and 22 with divisors $1+i$.

Fix $T=1$ except when differentiating it. Write
$$
 M=\begin{pmatrix}
 T+b+c&-b&-c\\
 -b&b+l+f&-f\\
 -c&-f&c+h+f
 \end{pmatrix},\quad
 U=\det M,\qquad D_0=\partial_T U.
$$
For the two planar sources $p=(1,0),q=(0,1)$ let $H=p+q$, $O=rH+x(mp+nq)$. The starting current on $B C$ is $Y$. The currents on $B A,A C$ are $Z=X-Y,W=V-Y$ where
$$
 \begin{pmatrix}Y\\ X\\ V\end{pmatrix}
 = -M^{-1}\begin{pmatrix}T O\\ 0\\ h H\end{pmatrix}.
$$
Thus the probe currents are $X-V,-X,V+H$. The first-path starting current is $J=u(Y+mp+nq)-imp$. For $K=Y-J$ the four layer areas are
$$
 [Y,J],\quad [Y+H,J+ip],\quad
 \begin{cases}[K,p],\ [K+p,q]&i=0,\\ [J,p],\ [K,q]&i=1.\end{cases}
$$
The other three are $A_A=[Z,W], A_B=[Y,Z], A_C=[Y+H,W]$.

For letter order $(k_1,k_2,k_3)$ let $a_1=[k_1,k_2],a_2=[k_2,k_3],a_3=[k_3,k_1]$. The order weight depends only on the middle probe $j$. Its value times $6U^2$ is
$$
 Q_j=U^2\big(2a_1a_2-a_3(a_1+a_2)\big).
$$
The three $Q_j$ sum to zero. Form the polynomials
$$
 P_j=\frac{1}{\pi}\int_{\rm shapes}
 \frac{du\,dx\,dr\,dm\,dn}{\sqrt{u(1-u)}}\sqrt{x}\,
 u(u-i)(m-n)\frac{(U A_B)(U A_C)}f Q_j\prod_{v\ \rm bulk}(U A_v).
                                                                       \tag{2}
$$
The outer three areas times $U$ are $-lh x(m-n), hf x(m-n),-lf x(m-n)$. The $Q_j$ each contain $x^2(m-n)^2$. Thus the remaining four layer factors use ordinary moments with weights $x^{15/2}(m-n)^8$ and the normalized arcsine law for $u$. The [calculation](interval_angles.py) checks all these polynomial divisions.

## Fourier reduction of the real rows

Let $k,y,z$ be scalar loop momenta on the real Fourier axis, with quadratic form $M$ in that order. Thus the three probe flows are $y-z,-y,z$. Write
$$
 D_A=\operatorname{PV}\frac1y\operatorname{PV}\frac1z,\quad
 D_B=\operatorname{PV}\frac1z\operatorname{PV}\frac1{z-y},\quad
 D_C=\operatorname{PV}\frac1y\operatorname{PV}\frac1{y-z}.
$$
Each pair uses independent linear coordinates. Under the Gaussian with density $\sqrt U\exp[-(k,y,z) M(k,y,z)^{\mathsf T}]/\pi^{3/2}$ denote its expectation by $E_j$. With $A_0=T+b+c$ put
$$
 s_A=f+bc/A_0,\quad s_B=l+bT/A_0,\quad s_C=h+cT/A_0,\qquad
 \Delta=U/A_0=s_A s_B+s_B s_C+s_C s_A .
$$
The Schur complement after integrating $k$ has diagonal $s_A+s_B,s_A+s_C$ and off-diagonal $-s_A$. Hence
$$
 E_j=2\sqrt\Delta\arctan(s_j/\sqrt\Delta).
$$
Indeed for a pair of unit Gaussians of correlation $v$ the principal-value moment is $\arcsin(v)/\sqrt{1-v^2}$. This follows by integrating $e^{-(a^2+b^2)/2}\sinh(vab)$ on the positive quadrant, or by first taking a damped sine transform. Equivalently the probability that $j$ is the middle time is $1/2-E_j/(2\pi\sqrt\Delta)$.

The required integral in $\eta^4$ units is
$$
 \frac1{48\pi(1+i)}\int_{T=1}\frac{db\,dc\,dl\,dh\,df}{U^{27/2}}
 \sum_{j\ \rm middle}P_j\,\partial_T E_j.                             \tag{3}
$$

Here is the determinant calculation. Use the [completed-square frame](interval_k4.md#real-and-holomorphic-rows) with independent layer loop $w$ and diagonal blocks $H_0=Tx/(u(1-u)),M$. The mixed entry of the transformed metric differential is $\pm H_0\,du$ in the $k$ direction. The real Wick product on distinct columns is the negative Fourier product. After integrating $w$, its variance is $1/(2H_0)$. The two real rows thus select $H_0\,du$ times
$$
 k^2(db+dc)-ky\,db-kz\,dc-\tfrac12 d\log H_0
$$
up to the overall orientation. Terms linear in $w$ vanish. The layer current Jacobian modulo $du$ is $u(u-i)dm\wedge dn$. Of the six core voltage rows the last two in each coordinate are the components of
$$
 Z\,db + X\,dl+(X-V)\,df,\qquad
 W\,dc+(V+H)\,dh-(X-V)\,df .
$$
Their common null line in the five lengths is simultaneous scaling. The minor omitting $df$ has magnitude $|A_B A_C|$, giving $A_B A_C/f$ after division by the radial entry. For the two remaining rows, along scaling $d\lambda$ of those five lengths the voltage differential is
$$
 dO-(Y+O)d\lambda.
$$
Now $dO^1\wedge dO^2=(m-n)dx\wedge dr$ at fixed $m,n$. Modulo these two voltage rows,
$$
 d\log H_0=\frac{Y^1-Y^2+O^1-O^2}{x(m-n)}d\lambda
 =(1-D_0/U)d\lambda.
$$
The real coefficient is consequently $(b+c)k^2-bky-ckz-(1-D_0/U)/2$. At fixed $y,z$ integrate by parts in $k$, using
$$
 \mathbb E[(T+b+c)k^2-bky-ckz\mid y,z]=1/2.
$$
At $T=1$ this gives $D_0/(2U)-k^2$, exactly the derivative of the normalized Gaussian in $T$. The comparison with [the signed determinant](interval_four.md#folded-kernel-including-time-order) gives the overall minus sign on this coefficient before the order transform. The [replay](interval_angles.log) compares the constant and the three quadratic coefficients at eight rational geometries. These determine the conditional polynomial for all $y,z$ there.

Each of the four original Fourier measures is $dk/(2\pi)$, giving $1/(16\pi^2\sqrt{H_0 U})$ after Gaussian normalization. Multiplication by $H_0$ from the real rows and $U^{-2}$ from changing the core currents to voltage rows gives $\sqrt{H_0}/(16\pi^2 U^{5/2})$. The seven areas, the two in the minor, and the two in $Q_j$ supply $U^{-11}$. Two positive gaps give a product of half-line Fourier transforms. Reverse orders cancel the imaginary parts and the three double deltas sum to zero by $\sum Q_j=0$. The two endpoint flows have reciprocal product $-D_j$. Both orders together give $-2D_j$ and the factor from $Q_j$ is $1/6$. With (2) this proves (3). These transforms can all be taken at fixed positive lengths against Schwartz Gaussians.

## The scale endpoint

A monomial $p(t)$ of (2) in the five lengths has total index $N=5+\deg p$ between 26 and 30. Since $E_j$ is homogeneous of degree one, integration by parts along common scaling at fixed ratios gives the bulk replacement
$$
 \frac{p(t)\partial_T E_j}{U^{27/2}}
 \longmapsto
 \frac{p(t)E_j}{2U^{29/2}}\big((2N-79)U+27D_0\big).              \tag{4}
$$
The other term is the lower boundary of $\lambda^N U(1,\lambda t)^{-27/2}E_j(1,\lambda t)$ with positive sign and the original monomial on the ratios. The upper boundary vanishes. At zero only $N=26$ survives, with
$$
 U\to D_0,\qquad (s_A,s_B,s_C)\to(f,b+l,c+h)
$$
after removing the leading scale powers. Its separate contributions in $s^6V^2$ units are
$$
 -\frac{872}{9662709931875},\qquad -\frac{2}{241625278125}.
$$
Both endpoints are taken on each ray before integrating ratios. Absolute convergence of (3) follows from the [folded estimate](interval_four.md#absolute-convergence-and-census). The checks below prove separate convergence of the outputs of (4) and the boundary.

## The static periods

Write $D=2q$ for an auxiliary dimension. Use normalized measure $d^D y/\pi^q$ for each loop and average the direction of the cut momentum $k$, $k^2=1$. The letters $k,y,z$ now denote vectors. The scalar arguments in the $D_j$ remain their distinguished components. Write $K[R]$ for the kite integral in $y,z$ with multiplier $R$ and denominator
$$
 (y^2)^l ((k-y)^2)^b (z^2)^h ((k-z)^2)^c ((y-z)^2)^f.            \tag{5}
$$
The five length names hereafter denote the corresponding Schwinger indices, $N=l+b+h+c+f$. For the bulk take $D=29$ and $a=3q-1-N$. A monomial from (4) uses
$$
 \prod_{n\ \rm indices}\Gamma(n)\ \frac{\Gamma(a)}{\Gamma(q)}\, K[D_j].
                                                                       \tag{6}
$$
Indeed the transverse Gaussian components supply the other $28$ copies of $U^{-1/2}$. Integrating the five lengths gives their gamma factors. The marked Gaussian $e^{-k^2}$ gives the displayed ratio by the common radial integral including the two reciprocal components. The [replay](interval_angles.py) checks this factor by both a decreasing product and a half-integer gamma ratio.

For each collected output the bound $|E_j|\le\pi\sqrt{U/A_0}$ gives the scalar majorant $U^{-14} A_0^{-1/2}$. If $J$ is a proper nonempty subset of the six lengths let $n_J$ be the least total power on it in $U$. With the extra index $a$ on $T$ the replay checks all 62 strict inequalities
$$
 \sum_{e\in J\ \rm lengths}\alpha_e>14 n_J+\tfrac12\mathbf1_{\{T,b,c\}\subset J}.
$$
Ordered sectors prove convergence. The meromorphic recursions below can be derived first by Gaussian integration against the fixed principal-value distributions and then by Mellin shifts of lengths. To see continuation directly, subdivide logarithmic sectors by comparisons of the finitely many monomials of $U,A_0,A_0s_j$, including comparisons of $(A_0s_j)^2$ with $A_0U$. On simplicial subcones each polynomial is its leading monomial times a positive analytic unit. One of $s_j/\sqrt\Delta$ and its reciprocal has nonnegative exponents after taking square roots. The arctangent is analytic there, using $\arctan t=\pi/2-\arctan(1/t)$ for the reciprocal. Taylor subtraction at the sector faces gives meromorphic continuation and vanishing scaleless terms.

The scale boundary uses $D=27$ and the one-loop version of (5). Combine the indices of $b,l$ into $L$ and $c,h$ into $H$. Normalize $y^2=1$ and keep $z$ with powers $H,f$ on $z^2,(y-z)^2$. Formula (6) uses the five original gamma factors divided by $\Gamma(27/2)$, with no radial gamma numerator because the scale has already been removed. Each of $L,H,f$ is below 13 and each pair sums above 13. These are the strict triangle bounds with the majorant $U^{-13}$.

## Integration by parts in the kite

The symmetric and antisymmetric multipliers are
$$
 R_0=2D_A-D_B-D_C,\qquad R_1=D_C-D_B .
$$
Their weights are $P_A/2,(P_C-P_B)/2$. Fourier transforms of the three principal-value products give
$$
 D_A+D_B+D_C=\pi^2\delta(y_0)\delta(z_0).
$$
Indeed after division by $\pi^2$ the transformed sum at frequencies $u,v$ is $-\operatorname{sgn}u\operatorname{sgn}v+\operatorname{sgn}(u+v)(\operatorname{sgn}u+\operatorname{sgn}v)=1$ almost everywhere. A squared pole means the distribution $-\partial_t\operatorname{PV}(1/t)$. Its angular average is $-(D-2)/y^2$ on $y_0$, by Gaussian integration by parts.

Let $I_j=K[R_j]$, $K=K[1]$ and indicate changed indices in the arguments. The divergence in $y$ along $y-z$ gives
$$
 \begin{aligned}
 (D-1-2f-l-b) I_j
 &=l\{I_j(l+1,f-1)-I_j(l+1,h-1)\}\\
 &\quad+b\{I_j(b+1,f-1)-I_j(b+1,c-1)\}
       +d_j(D-2)K(l+1),\qquad (d_0,d_1)=(3,-1).
 \end{aligned}                                                       \tag{7}
$$
In fact the differentiated static product contributes minus itself and $d_j$ times the squared pole on $y_0$. This lowers $f+h+c$. At $h=0$ use the reflected formula in $z$ along $z-y$, exchanging $(l,b)$ with $(h,c)$ and changing the sign of the antisymmetric source. This lowers $f+b$. The ordinary $K$ follows the [usual kite reduction](../../../../five-d-cs-costello/order-six/k4/period.md).

At $c=0$ the $z$ integral is independent of $k$. For unit $y$ denote its $D_A$ and double-delta results by $V(h,f)$ and $C(h,f)$, respectively. Writing $G_D$ for the unit-momentum bubble, the two answers are
$$
 G_D(l+h+f+1-q,b)
 \begin{pmatrix}3V(h,f)-C(h,f)\\ V(h,f)+2V(f,h)-C(h,f)\end{pmatrix}.
$$
Here $C(h,f)=\pi\Gamma(q)G_{D-1}(h,f)/\Gamma(q-1/2)$. The scale boundary similarly uses $V(H,f),V(f,L),V(f,H)$ for middle probes $A,B,C$. Their sum is checked against $C(H,f)$ on every entry.

At $f=0$, divergence in $y$ along $y$ gives, for $b>1$,
$$
 I_j= I_j(l-1)-
 \frac{(D-2l-b) I_j(b-1)+2j(D-2)K(b-1,f=1)}{b-1}.              \tag{8}
$$
This leaves a single missing index or $b=c=1$. For the latter, only $I_1$ needs a further recurrence. Put $F(l,h)=I_1(l,1,h,1,0)$. It is antisymmetric. At $l<h$ use $a=3q-3-l-h$ and
$$
 \begin{aligned}
 &(h-1)(D-1-2h-a)F(l,h)\\
 &\quad=l(D-3-2l-a)F(l+1,h-1)+(h-1-l)aF(l,h-1)\\
 &\qquad +la I_1(l+1,0,h-1,1,0)-(h-1)a I_1(l,1,h,0,0)\\
 &\qquad +(D-2)(l+h-1) K(l+1,1,h,1,0).
 \end{aligned}                                                       \tag{9}
$$
At $h=l+1$ the first term on the right is minus the left side. To derive (9), insert $2y\cdot z$ in $F$ and call the integral $P(l,h)$. Use the $y$ and $k$ divergences along $z$ on the projective integrand before fixing $k^2=1$, with $(k^2)^{-a}$ included. Eliminating the insertion at raised $b$ by the latter divergence and the raised $c$ by (8) gives
$$
 l P(l+1,h)=(D-1-2h-a)F(l,h)-a F(l,h-1)
       +a I_1(l,1,h,0,0)-(D-2)K(l+1,1,h,1,0).
$$
Eliminate this same $P(l+1,h)$ with the reflected formula at $(l+1,h-1)$. Both input sums are $l+h$.

## The remaining one-loop products

Take a unit external momentum with distinguished component $t$. Define $J(l,b;t), H(l,b;t)$ by the single $y$ integral on $y^2,(k-y)^2$ of powers $l,b$ with insertions $\operatorname{PV}(1/y_0),\pi\delta(y_0)$, respectively. These are odd and even under $t\mapsto-t$. Use $0<t<1$, $m=(D-3)/2$, and let brackets denote the normalized average with weight $(1-t^2)^m$. In particular
$$
 \mu(v)=\langle t^v\rangle=\frac{\Gamma(q)\Gamma((1+v)/2)}
 {\sqrt\pi\Gamma(q+v/2)},\qquad
 \mu_-(v)=\left\langle\frac{t^v}{1-t^2}\right\rangle
 =\frac{D-2+v}{D-3}\mu(v).
$$
At $f=0$ the symmetric answer is $\langle 3J(l,b)J(h,c)-H(l,b)H(h,c)\rangle$. For $h=f=0$ the antisymmetric answer is
$$
 \left\langle J(l,b)J(0,c)-H(l,b)H(0,c)+2J(l,a)J(0,c)\right\rangle,
 \qquad a=3q-1-l-b-c.
$$
Indeed use $R_1=D_A-\pi^2\delta(y_0)\delta(z_0)+2D_C$. In $D_C$ the single shifted denominator for $z$ gives $J(0,c)$ with external component $y_0-k_0$. Recut at $k-y$ and negate $y$. This gives the last product.

For $\lambda_b=D-1-2b$, transverse integration and the one-dimensional principal value give
$$
 J(0,b)=A_b t^{\lambda_b},\quad H(0,b)=B_b t^{\lambda_b},\qquad
 B_b=\frac{\sqrt\pi\Gamma(-\lambda_b/2)}{\Gamma(b)},\quad
 A_b=-B_b\tan(\pi\lambda_b/2).
$$
For $R=J,H$ set $e_J=1,e_H=0$. At $l=1$ differentiation in the exterior component, followed by the scaling identity below, gives
$$
 (1-t^2)\partial_t R(1,b)
 =(D-3)tR(1,b)+2b e_R G_D(1,b+1)-2btR(0,b+1).                 \tag{10}
$$
Consequently, writing $r_{J,b}=A_b,r_{H,b}=B_b$,
$$
 \langle t^v R(1,b)\rangle=
 \frac{2b}{v+1}\left[
 r_{R,b+1}\mu_-(v+2+\lambda_{b+1})
       -e_R G_D(1,b+1)\mu_-(v+1)\right].
$$
In particular $V(h,f)=\langle J(h,f)/t\rangle$. For $X=G_D(1,1)$ the $v=-1,b=1$ limit gives
$$
 V(1,1)=-(D-2)X\big(\psi(D-3)-\psi(1)\big).
$$
Here $\psi$ is the logarithmic derivative of $\Gamma$. The apparent pole cancels by the beta recurrence and the derivative uses duplication. The seeds $V(0,f)=A_f\mu(\lambda_f-1)$ and $V(h,0)=0$ suffice with (8) without its source and
$$
 hV(h+1,1)=-(D-3-h)V(h,1)+(D-2)G_D(h+1,1).
$$

For higher $l$ the two divergences in $y$ along $y$ and $y-k$ give
$$
 \begin{aligned}
 bR(l,b+1)&=b R(0,b+1)-
   \sum_{j=1}^{l} (D-1-2j-b) R(j,b),\\
 (D-1-l-2b)R(l,b)&=l\{R(l+1,b-1)-R(l+1,b)\}\\
 &\quad+2t e_R\{l G_D(l+1,b)+bG_D(l,b+1)\}-2bt^2 R(l,b+1).
 \end{aligned}
$$
For the last term integrate the derivative of the static insertion in $y_0$ by parts. Eliminate $R(l+1,b-1)$ by the first divergence before telescoping, with $l+1,b-1$ as indices. At $b=1$ it is scaleless.

It remains to determine
$$
 M_j=\left\langle t^{2j}\left(3J(1,1)^2-H(1,1)^2\right)\right\rangle .
$$
Differentiate $t^{2j-1}(1-t^2)^{m+1}$ times the squared combination for $j\ge1$ and use (10). This gives
$$
 \begin{aligned}
 (D-4-2j)M_j={}&-(2j-1)M_{j-1}\\
  &-4\left\langle
  3 G_D(1,2)t^{2j-1}J(1,1)-
  t^{2j+\lambda_2}(3 A_2 J(1,1)-B_2 H(1,1))
  \right\rangle .
 \end{aligned}
$$

## Finite part and the extra constant

Set $D=29+z$ in this section only. In the following functions $v=1-t^2$ and $B_v$ is the unnormalized incomplete beta integral. Integrating (10) from $t$ to one gives, for $F_m(v)=m v^{-m} B_v(m,m)$,
$$
 \frac{J(1,1)}X=-4^m F_m(v)+2m v^{-m} B_v(m,1/2),\qquad
 \frac{H(1,1)}X=4^m\cot(\pi z/2) F_m(v).
$$
For the first square only $z=0$ is required. At $m=13$ the second beta integral is twice $\int_t^1(1-u^2)^{12}du$. The [exact antiderivative](interval_master.py) cancels $(1-t)^{13}$ before integrating in $1+t$, giving
$$
 \left.\frac{\langle J(1,1)^2\rangle}{X^2}\right|_{z=0}
 =\frac{175307855262996523375354141175577776}{456903468260806360664021256875}
   +\frac{5616}{25}\log 2 .
$$

To compute the second square put $n(m)=\langle F_m(v)^2\rangle_m$, where the subscript gives the weight exponent. For $d=m-1$,
$$
 F_m(v)=\frac{m}{2(2m-1)v}
      \left(F_d(v)+(1-2t^2)t^{2d}\right).
$$
This follows by differentiating both incomplete beta integrals. Integrate $\partial_t[t v^d F_d(v)^2]$ and use $v\partial_t F_d=2dt F_d-2d t^{2d-1}$ to eliminate the raised inverse $v$ in the square. With $\mu_d$ referring to the weight $v^d$ this gives
$$
 \begin{aligned}
 n(m)=\frac{m+1/2}{m}\left(\frac m{2(2m-1)}\right)^2
 \left[
 \frac{2d-1}{2d}n(d)+
 \left(\frac{(10d+1)(3d+1/2)}{(2d+1)d}-4\frac{4d+1}{6d+3}\right)\mu_d(4d)
 \right].
 \end{aligned}
$$
The base is $m=1+z/2$. The mean of $F_m$ is $(4m+1)\mu_m(2m)$ by integrating $\partial_t[t v^m F_m]$. Since $F_1=1$, use the square of the first derivative of $F_m$ at one,
$$
 \begin{aligned}
 \left.\partial_m F_m\right|_{m=1}
   &=-1-\frac{t^2\log(t^2)}{1-t^2},\\
 n(1+z/2)
 &=2(4m+1)\mu_m(2m)-1+
 \frac{z^2}{4}\left[\frac13+12\left(\frac78\zeta(3)-1-\frac1{27}\right)\right]
 \pmod{z^3}.
 \end{aligned}
$$
In the last line the geometric series in $t^2$ integrates to the sum of inverse cubes over odd integers starting at five.

For completeness the [static recurrence](interval_static.py) uses seven analytic entries. Put
$$
 g=G_D(1,q-z)/X,\quad
 H_* = 2^{2z}\sqrt\pi\,\Gamma(1-z)/\Gamma(1/2-z),\quad
 L_* = \psi(D-3)-\psi(1),\quad C_* = \pi z\cot(\pi z/2),\quad
 Z_* = A_2^2\mu(2D-10)/X^2.
$$
The coefficient vector represents $z^2 I_j/X^2$ in the list
$$
 1,\quad zg,\quad zg H_*,\quad zg L_*,\quad zg C_*,\quad
 Z_*,\quad z^2 M_0/X^2.
$$
Here $zg$ is analytic by
$$
 g=-\frac{\Gamma(27+z)}
 {2\sin(\pi z/2)\Gamma(29/2-z/2)\Gamma(27/2+3z/2)} .
$$
All shifts in (7)–(10) are integer gamma shifts after duplication and reflection. In particular $B_b/A_b=-\cot(\pi z/2)$ on integer $b$. The difference $Z_*(\cot^2(\pi z/2)-1)$ is $g H_*/z$ times
$$
 -4^{14}m^2(q-1)
 \frac{(1/2+z)_{24}(1/2-z/2)_{14}}{(q-1+z)_{25}(1+z/2)_{13}},
$$
where $(s)_j=\Gamma(s+j)/\Gamma(s)$. For the crossed recut the starting ratio
$$
 \frac{A_1 A_{q+z}\mu(25-z)}{X^2 g H_*}
 =-4^{13}\frac{(q-1)(1/2-z/2)_{14}(1-z/2)_{12}}
 {(q-1+z)\Gamma(27)}
$$
is likewise rational. These two identities account for the shifted powers in the product calculation.

At every vanishing pivot the recursion takes an additional Taylor order and checks divisibility by $z$. To extract the finite value multiply all seven entries by $\pi^2 4^{-z}$, check both lower coefficients vanish, then multiply the quadratic coefficient by $X(0)^2/\pi^2$. The coefficient of $Z_*$ is checked to start at degree two, so only its constant is needed. The last entry after the common multiplication is
$$
 3 z^2\pi^2\left.\frac{\langle J(1,1)^2\rangle}{X^2}\right|_{z=0}
   -4^{26} C_*^2 n(13+z/2)\pmod{z^3}.
$$
The $\pi^2\log 2$ and $\zeta(3)$ terms of its quadratic coefficient have ratio $1:-7/6$. The zero and first coefficient tests are done separately for all 9,143 required static values. Applying (7) also in the reflected direction reproduces the seven coefficients through degree two in each case. The remaining factors are $1/(48\pi(1+i))$ from (3) and $1536^2$ for the conversion to $s^6 V^2$.

~~~sh
python3 -IB interval_angles.py | cmp - interval_angles.log
~~~

## Independent comparison before the scale reduction

The [separate finite quadrature](interval_angles_check.py) uses (3) directly. Set $b+l=R/u$, $c+h=R/v$, $f=R/w$ with positive conductance fractions $u+v+w=1$ unrelated to the already integrated layer share. Write $a=b/(b+l)$, $d=c/(c+h)$ and
$$
 \lambda=\frac{a(1-a)}u+\frac{d(1-d)}v+(a-d)^2,\qquad
 z=\frac{R\lambda}{1+R\lambda}.
$$
Then $D_0=R^2/(uvw)$, $U=D_0/(1-z)$ and $Y=-(1-z)(O+R(1-d)(d/v+a-d)H)$. The five-length volume in $a,d,u,v,R$ has Jacobian $R^4/(u^3v^3w^2)$. The script differentiates the arctangents before changing variables. For both graphs the relative differences between the exact result and the finite Gauss–Legendre sums are below $10^{-5}$ at $16^5$ nodes and $10^{-6}$ at $32^5$ nodes. These are checks on the finite sums. The exact evaluation above uses no quadrature or fitted constants.

~~~sh
python3 -IB interval_angles_check.py
~~~
