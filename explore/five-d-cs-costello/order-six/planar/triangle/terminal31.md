# Exact marked periods on an octahedron with a terminal star

Use the [marked recursion](marked.md), with the original
orientation and unlabelled disk convention. In the class with
outer block size three and inner block size one, take the
three placements where the inner star touches two corners.
These are precisely
$$
                  (13,3),\qquad (29,6),\qquad (36,6)
$$
in disk and mark order of [the fourth-order signs](marked_four.md).
The original density changes sign on each one. The complete
integrals on **each disk separately** are
$$
\boxed{\begin{aligned}
 D_4(1)\big|_{\text{one disk}}
    &=\frac{4541}{217728000}+\frac{377\pi^2}{594542592},\\
 D_4(S_2)\big|_{\text{one disk}}
    &=\frac{3657837869143}{883562878598400000}
                +\frac{1196487283\pi^2}{8161880702976000}.
\end{aligned}}                                                 \tag{1}
$$
Here $S_2$ sums squared relative areas over the nine triangles.
In particular their total contribution to $6 A_6$ is $3 A_2$
times the second line. Every monomial in the areas of total
degree at most two has a strictly positive period on each disk.
The other placements with one corner or no corners at the
terminal star are outside this calculation.

## A rational chart with rectangular ranges

Take disk 13. Denote exterior corners $0,1,2$ by $A,B,C$ in
that order. Use coordinates $A=(1,0), B=(0,1), C=(0,0)$, a
cyclic change of barycentric coordinates. Denote $3,4,5,6$ by
$R,Q,U,V$ respectively, with mark $R$. Its neighbors are
$A,B,Q$. The three others form a triangle, with exterior
neighbors $AB, AC, BC$ respectively. The three placements
are exchanged by cycling exterior corners. Reflection exchanging
$A,B$ and $U,V$ preserves this disk. The scalar signed density
is preserved by these symmetries. This follows also from
the [height orientation](marked_blocks.md#separating-all-scales),
since the two position rows per vertex give reflection sign
$(-1)^4=1$ and label permutations act equally on the height
and determinant rows.

Use the [deletion chart](root_scale.md#removing-the-marked-vertex)
at $R$. Normalize the deleted Green function $G$ by $G_{QQ}=1$
using common dilation. Take
$$
 a=G_{UQ},\quad b=G_{VQ},\qquad 0<a<b<1 ,
$$
the strict bounds following by the maximum principle with
$Q$ and the corners pinned. The choice of order accounts for
half of the answer by reflection, the equal case being null.
Use root spokes $y$ at $Q$ and $y(1-s)/s$ in total to $A,B$.
The total of all three spokes is $g=y/s$. Put
$$
 h=H_Q=\frac{y}{1+y},\quad p=H_U/h,
 \quad q=H_V/h,\quad
 a=\frac{(1-h)p}{1-hp},\quad b=\frac{(1-h)q}{1-hq},
 \qquad
 r=\frac{a(1-b)}{b(1-a)}=\frac{p(1-q)}{q(1-p)} .
$$
Here $h$ is the value of the harmonic function with $H_R=1$
and zero corner data. The size is fixed at four throughout.

Use independent parameters
$$
                 h,s,\lambda,u,v,z,w,x,t\in(0,1),
                 \qquad 0<p<q<1 .
$$
The positions encoding the splits of the exterior weights at
$Q,U,V,R$ are, respectively,
$$
      Z=(z,1-z),\qquad I=(u,0),\qquad J=(0,v),\qquad
      W=(w,1-w).
$$
For example at $U$ the fraction to $A$ is $u$, the rest
going to $C$. Use exterior weight totals on the deleted graph
$$
                  1-\lambda,\qquad \lambda x/a,\qquad
                                      \lambda(1-x)/b
$$
at $Q,U,V$. These are all possibilities since the weighted
sum with weights $1,a,b$ is one, by summing the equations
$N_0 G_{\cdot Q}=e_Q$. Define
$$
 \alpha=(1-x)rt,\qquad \beta=xt,\qquad
 \tau=1-\alpha-\beta .
$$
The three remaining deleted conductances are
$$
 d_{UV}=\frac{\lambda x(1-x)t}{b(1-a)\tau},\quad
 d_{QU}=\frac{\lambda x-d_{UV}(b-a)}{1-a},\quad
 d_{QV}=\frac{\lambda(1-x)+d_{UV}(b-a)}{1-b}.
$$
The last two formulas are the equations in rows $U,V$.
The first increases strictly from zero to $\lambda x/(b-a)$
as $t$ goes from zero to one, giving exactly the positive range.
Thus these variables really parametrize the ordered region.
The original lengths follow by multiplying both endpoints by
$1,1/(1-h),1/(1-hp),1/(1-hq)$ on $R,Q,U,V$, and by one on
the exterior. Use the indicated root spokes before multiplying.

Define the following intermediate positions
$$
 Y=(1-\lambda)Z+\lambda(xI+(1-x)J),\qquad
 U_0=(1-\alpha)I+\alpha J,\qquad
 V_0=\beta I+(1-\beta)J .
$$
The actual positions are
$$
 \begin{aligned}
 Y_R&=sY+(1-s)W, & Y_Q&=(1-h)Y+h Y_R,\\
 Y_U&=pY_Q+(1-p)U_0,& Y_V&=q Y_Q+(1-q)V_0 .
 \end{aligned}                                                 \tag{2}
$$
Indeed $Y$ is the deleted position at $Q$, by its Green row.
At $U,V$ the deleted positions are $aY+(1-a)U_0$ and
$bY+(1-b)V_0$ by substitution in the two harmonic equations.
The inverse deletion formula now gives (2).

## Curvature on the fixed-position fibre

Let $N$ be the nonroot minor of the original grounded matrix,
$S=N^{-1}$ and $H=(h,hp,hq)^{\mathsf T}$. Write
$$
  C_*=dS\,N\wedge dS .
$$
On the three-dimensional fixed-position fibre the
[marked determinant](marked_blocks.md#the-marked-determinant)
reduces to
$$
 \frac1{2\pi^2}\sqrt{\frac{\det N}{g}}
 \left(g^{-1}dH_1\wedge dH_2\wedge dH_3+
              \sum_{\rm cyc}dH_i\wedge(C_*)_{jk}\right).       \tag{3}
$$
Indeed the singles are $-N\,dH/g$ and the pairs are
$-N(C_*+g^{-1}dH\wedge dH^{\mathsf T})N$ by the
[nonroot reduction](root_scale.md#proof-of-the-exponent-bounds).
After stripping $\det N$ the coefficient of the volume from the
two pairing counts is $-4/g+6/g$. The outside determinant uses
$\det L=g\det N$.

Set $l=1-h$. Use the factorization
$$
 E=\begin{pmatrix}1&0&0\\p&1&0\\q&0&1\end{pmatrix},\qquad
 S=E\operatorname{diag}(l^2,l K/\lambda)E^{\mathsf T},
 \qquad
 K=\begin{pmatrix}
   p(1-p)(1-\alpha)/x & p(1-q)t\\
   p(1-q)t & q(1-q)(1-\beta)/(1-x)
 \end{pmatrix}.
$$
Here $\det K=pq(1-p)(1-q)\tau/[x(1-x)]$. These formulas
follow by multiplying against $N$, or by using the deleted
inverse with first column $(1,a,b)$ and then dividing its
rows and columns by the endpoint multipliers.
With $P=(p,q)^{\mathsf T}$ one has
$$
 E^{-1}dH=(dh,h\,dp,h\,dq)^{\mathsf T},\qquad
 E^{-1}dS E^{-\mathsf T}=
 \begin{pmatrix}
  -2l\,dh&l^2 dP^{\mathsf T}\\
  l^2dP&d(l K/\lambda)
 \end{pmatrix}.
$$
This frame has determinant one. In the new frame the upper
off-diagonal entry in the $2\times2$ block of the skew form,
taken in increasing index order, is
$l^2 dp\wedge dq+(l/\lambda)(dK K^{-1}\wedge dK)_{12}$.
The top-right row is
$$
 -l\,dh\wedge dP^{\mathsf T}
 +l^2dP^{\mathsf T}\wedge(K^{-1}dK-I_2\,d\log\lambda).
$$
Consequently the parenthesis in (3) is
$$
 \begin{aligned}
 &l(l-2h+hs)dh\wedge dp\wedge dq
  +\frac l\lambda dh\wedge(dK K^{-1}\wedge dK)_{12}\\
 &\hspace{24mm}-h l^2\, dp\wedge dq\wedge d\log(\det K/\lambda^2).
 \end{aligned}
$$

Use $h,p,q$ as the three fibre coordinates. The nonsingular
position Jacobian is given below. At fixed $p,q$ and all
positions, $U_0,V_0$ stay fixed, hence so do $u,v,x,t$.
Indeed the two rows $U_0,V_0$ determine $1/u,1/v$ by the
two equations $X_A/u+X_B/v=1$, since their determinant is
$uv\tau$. With
$$
              c=x(1-u)+(1-x)(1-v)
$$
the corner $C$ share of $Y$ is $\lambda c$. Differentiating
$Y_{Q,C}=l\lambda c+h Y_{R,C}$ gives
$\partial_h\log\lambda=(1-s)/l$. Thus the last term contributes
$2hl(1-s)$ to the coefficient in the fibre.

For the middle term put
$$
 X=\frac{K_{11}}{K_{12}}
   =\frac{Y_{U,A}-pY_{Q,A}}{Y_{V,A}-qY_{Q,A}},\qquad
 Z_* =\frac{K_{22}}{K_{12}}
   =\frac{Y_{V,B}-qY_{Q,B}}{Y_{U,B}-pY_{Q,B}} .
$$
The equalities follow directly from $\alpha,\beta,r$.
Scale terms drop out of the skew product, giving
$$
 \begin{aligned}
 (dK K^{-1}\wedge dK)_{12}
  &=-\frac{K_{12}}{XZ_*-1}dX\wedge dZ_*\\
  &=\frac{p\,Y_{Q,A}Y_{Q,B}}
   {(1-p)r x(1-x)tuv}\,dp\wedge dq .
 \end{aligned}
$$
In the last step the two derivatives carry $-dp+X\,dq$
and $-dq+Z_*dp$, respectively. The total scalar coefficient
in the parenthesis in (3) is therefore
$$
       l\left[l-hs+\frac{p\,Y_{Q,A}Y_{Q,B}}
             {(1-p)\lambda r x(1-x)tuv}\right].                \tag{4}
$$

### Full signed measure

At fixed $h,p,q$ the absolute Jacobian of the four positions
in the remaining eight variables is
$$
 l^2(1-p)^2(1-q)^2(1-s)\lambda(1-\lambda)c^2
                             uv\tau r t.
$$
Indeed use $Y_R,Y,U_0,V_0$ first. The pair $s,w$ gives
$(1-s)\lambda c$ at fixed $Y$, and $\lambda,z$ give
$(1-\lambda)c$ at fixed $x,u,v$. The determinant on
$u,v,\alpha,\beta$ has magnitude $uv\tau$, and $x,t$
give $r t$. The remaining factors follow from (2).

Define
$$
 F_0=\lambda^2(1-\lambda)c^2 r t uv x(1-x)(1-h-hs),
 \qquad
 F_1=\lambda(1-\lambda)c^2 Y_{Q,A}Y_{Q,B}.
$$
Multiplication with (3) and (4) gives the following density
against ordinary measure on the stated variables, on the
ordered half only:
$$
 \boxed{\displaystyle
 \frac{h^{-1/2}(1-h)^{3/2}s^{1/2}(1-s)}{2\pi^2}
 \frac{(1-p)^{3/2}(1-q)^{3/2}}{\sqrt{pq}}
 \frac{\sqrt\tau}{\sqrt{x(1-x)}}
 \left(F_0+\frac p{1-p}F_1\right).}                            \tag{5}
$$
The constant orientation sign is fixed by direct evaluation
in the original order. The chart is connected and its
Jacobians are nonzero. At
$(h,s,\lambda,u,v,z,w,x,t,p,q)=(20,40,80,70,60,50,40,30,20,30,80)/100$
both the original density transformed by the absolute log
Jacobian and (5), multiplied by $\pi^2$, equal
$$
             \frac{63472580217}{213623046875000}
                            \sqrt{\frac{1813}{22500}}.
$$
The [program](terminal31.py) checks this by the full rational
determinant in [link_star.py](link_star.md#replay-of-the-one--and-two-neighbor-cases)
and direct first derivatives of the twelve lengths, including
the common dilation column. It checks eight further points,
one of negative sign, by comparing signed squares.

At fixed other variables each area is affine in $h$ by (2),
since the varying rows all move parallel to $Y_R-Y$.
The endpoint values are nonnegative by positivity of the
original network for every interior $h$. Thus each monomial
of total degree at most two is a nonnegative combination of
$h^i(1-h)^j$ with $i+j\le2$. In (5), the corresponding beta
mean of $h$ is $(1/2+i)/(3+i+j)\le1/2$. Consequently even the
signed first term has positive integral in $h$ for every
nonzero such weight, since $s<1$. The second term is strictly
positive. This proves the sign assertion independently of
the final arithmetic.

## Integration down to one ratio

Double (5) for the two orders. Use $V=1$ or
$V=S_2=\sum_{(i,j,k)}[Y_j-Y_i,Y_k-Y_i]^2$, with the sum over
the disk triangles and bracket the planar determinant.
For $c_*=0,1$ integrate the polynomial $VF_{c_*}$ in
$h,s,\lambda,u,v,z,w$ using weights as in (5), and extract
a common $\pi$. Thus the moments of powers $j$ for $h,s$ are
respectively
$$
 \frac{3(2j-1)!!}{2^{j+2}(j+2)!},\qquad
 \frac4{(2j+3)(2j+5)}.
$$
The empty double factorial is one. Each other moment is
$1/(j+1)$. Treat $r$ as a separate variable in the polynomials.
This gives 4 and 5 terms for $V=1$, and 282 and 336 for $V=S_2$.
For example for $V=1$ the first polynomial becomes
$$
           r t\left(\frac{x}{3780}-\frac{x^2}{2268}
                    +\frac{x^3}{2835}-\frac{x^4}{5670}\right).
$$

Set $\delta=1-r$, so $p=rq/(1-\delta q)$. The positive
Jacobian $q(1-q)/(1-\delta q)^2$ converts the middle weight
of (5) to $(1-q)^4/[\sqrt r(1-\delta q)^3]$.
For each resulting monomial $x^d t^n p^i q^j r^k$ use
$$
 \begin{aligned}
 Q_{ijc_*}
 &=r^{i+c_*}\int_0^1
   \frac{q^{i+j+c_*}(1-q)^{4-c_*}}{(1-\delta q)^{3+i}}\,dq,\\
 J_{dn}
 &=\int_0^1\int_0^1\frac{x^d t^n\sqrt{1-(r+\delta x)t}}
                         {\sqrt{x(1-x)}}\,dt\,dx .
 \end{aligned}
$$
Its contribution is the integral of
$r^{k-1/2} Q_{ijc_*}J_{dn}/\pi$ from zero to one. These
operations are absolutely convergent at fixed $r$ and for
the original monomials on integrating $r$. Indeed the factors
in $x,t$ are bounded apart from the integrable arcsine
weight, while the original $p,q$ weights and their product
with $p/(1-p)$ are integrable on $0<p<q<1$.

For $Q$ substitute $D=1-\delta q$, giving
$$
 \frac{r^{i+c_*}}{\delta^{i+j+5}}
 \int_r^1 (1-D)^{i+j+c_*}(D-r)^{4-c_*}D^{-3-i}\,dD .
$$
Only a Laurent polynomial remains. For $J$ put $D=r+\delta x$.
The $t$ integral alone, without the $x$ weight, is
$$
 D^{-n-1}\sum_{j=0}^n(-1)^j\binom nj
                 \frac{1-(1-D)^{j+3/2}}{j+3/2}.
$$
For the first summand of the numerator expand
$x^d=(D-r)^d/\delta^d$ and integrate powers of $D$ against
$dx/\sqrt{x(1-x)}$. For nonnegative powers use the binomial
theorem and arcsine moments $\pi\binom{2j}j/4^j$.
At power $-m<0$, substitute $x=r y/(1-\delta y)$ to get
$r^{1/2-m}(1-\delta y)^{m-1}$ times the same arcsine
measure in $y$.

For the second summand use
$$
 \frac{x^d(1-D)^{j+3/2}}{\sqrt{x(1-x)}}=
       \delta^{1/2-d}(D-r)^d(1-D)^{j+1}x^{-1/2}.
$$
Integrate powers of $D$ against $dx/\sqrt x$, using ordinary
moments for nonnegative powers. For $-m<0$ the integral $B_m$
satisfies
$$
 B_1=\frac{2\arccos\sqrt r}{\sqrt{r\delta}},\qquad
 B_m=\frac{2+(2m-3)B_{m-1}}{2(m-1)r}\quad (m>1).
$$
These follow by $x=y^2$ and differentiating $y/D^{m-1}$.

## Evaluation at the endpoints

The [receipt](terminal31.json) includes the full last integrand.
A row $[a,b,j,K,P]$ contributes, before division by $\pi$,
$$
 r^{a/2}\delta^{b/2}\log^j r\ P(r)\,
 \begin{cases}
 \pi & K=\texttt{P},\\
 1 & K=\texttt{R},\\
 \arccos\sqrt r & K=\texttt{T}.
 \end{cases}
$$
Polynomial coefficients are in ascending order. In both
calculations $j=0,1$. Every even-$a$ row with $K=\texttt{P}$
has a matching $\texttt{T}$ row with coefficient $-2P$, and
vice versa, checked exactly. Thus their factor is
$\phi=2\arcsin\sqrt r$. There is no lower endpoint
divergence in these rows or in the odd-$a$ rows.

At the upper endpoint use the constant part of the integral
with $\delta$ as cutoff variable. Linearity gives the true
integral after summing, since the original integral converges.
Here is the complete reduction for an even-$a$ pair.
With $P_*=r^{a/2}P$, $m=-b/2$, we have $\deg P_*\le m-2$.
Take the primitive
$$
 F(r)=H(r)/\delta^{m-1},\qquad F'=P_*/\delta^m,
                   \qquad F(0)=0 .
$$
It is rational by the degree bound. If
$P_*(1-y)=\sum_i c_i y^i$, use
$$
 B(y)=\sum_i\frac{c_i y^i}{m-1-i},\qquad
 H(1-y)=B(y)-y^{m-1}B(1).
$$
Integrating by parts against $\phi\log^j r$ gives the
boundary term
$$
 \pi [y^{m-1}]H(1-y)\log^j(1-y),
$$
because $\phi-\pi$ has only half-odd powers of $\delta$.
Subtract the integral of
$F\log^j r/\sqrt{r\delta}$. At $j=1$ also subtract the
integral of $\phi(H/r)/\delta^{m-1}$, of the preceding
type with $j=0$ since $H(0)=0$.

All remaining integrals are beta integrals or first derivatives.
For positive half-odd $a$ and half-integer $b$, write
$B(a,b)$ for the constant part of the integral of
$r^{a-1}\delta^{b-1}$, and differentiate in $a$ for a log
factor. One has
$$
 \begin{aligned}
 B(1/2,1/2)&=\pi,& B_a(1/2,1/2)&=-2\pi\log 2,\\
 B(1/2,0)&=2\log 2,& B_a(1/2,0)&=-\pi^2/2.
 \end{aligned}
$$
The first row follows by the sine substitution and doubling
the log sine integral. For the second use $r=y^2$, giving
$\log((1+y)/(1-y))$ at the upper cutoff, and for the
derivative $-4\sum_{j\ge0}(2j+1)^{-2}$.
Increase $a$ by the usual beta ratio at $b=1/2$, and by
$B(a+1,0)=B(a,0)-1/a$ at zero. For $b<0$ use
$$
 b B(a,b)=(a+b)B(a,b+1)-
 \begin{cases}
  (-1)^{-b}\binom{a}{-b} & b\text{ integral},\\
  0 &\text{otherwise}.
 \end{cases}
$$
This is the constant boundary term on integrating
$d(r^a\delta^b)$. All these identities may be differentiated
in $a$, since the upper expansion of $r^a=(1-\delta)^a$
is analytic and convergence at zero is locally uniform with
the logarithm. The half-odd $b$ cases carry a common $\pi$
which cancels the outside divisor. The integer $b$ cases
already have this factor from their row. The coefficients
of $\log2$ cancel exactly in both answers, leaving (1).

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B terminal31.py | cmp - terminal31.json
~~~
