# Exact KdV restriction and supported classes

Take the [three-square family](mixed-kdv.md#scalar-restriction) with $H(z,0)=0$. Every strict prefix with the prescribed first correction induces **exactly** (1) there, for arbitrary profiles $a(z),\chi(z),\theta(z)$. No quotient on the derivatives of $\theta$ is needed. In particular the $y$-dependent part of the $\theta$ variation of $H$ is
$$
              -\tfrac32 HH_y-3g\lambda H_{yyy}
                    \pmod{\text{terms independent of }y}.
$$
This is a restriction of the operator on jets. The proof does not construct the ambient interaction beyond the solved prefix.

## The missing higher products

Use the [root tests](mixed-kdv.md#higher-orders-with-one-kdv-profile-insertion) at perturbative order $j\ge2$ with $d$ flags, of which $r$ are vector flags. Separate the vector count into $A$ copies of $a$, $C$ of $\chi$ and $B$ of $\theta$. The number of forms and the required net covariant weight per direction are
$$
 w=2j+d+1-A-B-C,\qquad \ell=2j+(1+r-A-B-C)/2 .
$$
Every external vector in the coefficient has at least one derivative by [the translation identity](grounded-contact.md#the-five-translations), also for trees by integration by parts. In particular the $a$ jets start at the first derivative. Their net $z$ weights are at least $0,1,\ldots,A-1$ in increasing order. For $a^{(i)}$ this weight is $i-1$ both in the vertical component and in the transverse dilation. For $\chi$ the weights start at one and for $\theta$ at zero. Identical odd jets never repeat. Each form supplies $dz$, and at most one such index can be absorbed at each of the $d-r$ form flags. Hence
$$
 \begin{aligned}
 0 &\ge 2\left(w-d+r+\binom A2+\binom{C+1}2+\binom B2-\ell\right)\\
   &=(A-1)^2+(B-1)^2+C^2+r-1.
 \end{aligned}
$$
The [previous calculation](mixed-kdv.md#the-trivalent-root-at-two-loops) covers $B\le1$. For $B\ge2$ the only possibility is
$$
                    B=2,\qquad A=1,\qquad C=r=0 .
$$
The $z$ inequality is then an equality. The sole $a$ jet is $a'$, entering as the linear traceless vector with diagonal $(-1/2,-1/2,-1/2,1/2,1)$ in the ordered coordinates $(x^1,x^2,x^3,y,z)$.

Count the three $x$ directions together. The surplus over the required weight is
$$
                  2(w+B)-3\ell=3+2(d-j).
$$
Since $\ell=2j-1>0$ and $r=0$, some external factor has positive net $y$ weight. It must come from $H$ or its derivatives in a form or a $\theta$ vector. It uses neither of the two allowed net $x$ covectors of that factor. The surplus is at least two, so $d\ge j$. For a tree $d=1$. For $2s>0$ loops one has $d\le2s+1$ and $j\ge3s$. Therefore $j=d=3$ and all vertices other than the root are classical.

The linear vector must be on a bivalent classical vertex. Delete this vertex and group all subdivisions of each resulting graph. The [linear-insertion identity](../curvature-coupling/fourth-order/subdivision.md) sums these terms to zero. In that proof the compensating source may be the distinguished insertion by [the rooted identity](mixed-uniform.md#1-normalization-of-the-frame-family). The derivative in the splitting parameter uses the unique power of the inserted momentum, leaving the same root currents at every placement. No relative condition on the unknown higher vertices is used. This finishes the unrestricted profile calculation.

## The two-ghost complex at a pole

Set $a=0$ and take $H,\chi,\theta$ independent of $z$. This is a subfamily of the restricted action. Keep the [unscaled jets](mixed-kdv.md#the-bianchi-symbol-and-a-surviving-supported-input) $u_i=\partial_y^i H(0)$ for $i\ge1$. The coefficient space is the Laurent quotient
$$
 \mathbb C[u_1,u_1^{-1},u_2,\ldots]/\mathbb C[u_1,u_2,\ldots],
$$
taken coefficientwise in the formal series. No multiplication of two classes of this quotient is needed. The derivations $T,D_3$ translate a jet by one and three indices respectively. Use $B$ for the derivation induced by $HH_y$, independently of the preceding field count. Thus
$$
 Tu_i=u_{i+1},\qquad D_3u_i=u_{i+3},\qquad
 Bu_i=\sum_{\substack{1\le k\le i\\\text{Leibniz terms}}}
                    \binom ik u_k u_{i+1-k}.
$$
They act on fractions by the quotient rule. The differential on a coefficient $f$ and on a cochain of degree one is
$$
 \begin{aligned}
 \delta f&=-\chi Tf-\tfrac32\theta(B+2g\lambda D_3)f,\\
 \delta(\chi f+\tfrac32\theta h)
 &=\tfrac32\chi\theta\left((B-u_1+2g\lambda D_3)f-Th\right).
 \end{aligned}
$$
Here $u_1$ in an operator is multiplication. Direct differentiation gives $(B-u_1)T=TB$ and $D_3T=TD_3$. On a nonzero principal part of highest pole $p$ the leading pole of $T$ has order $p+1$ with multiplier $-p u_2$. Thus $T$ is injective. In particular there is no degree-zero cohomology.

For a monomial let $d$ now count total signed polynomial degree, $j$ the sum of $i-1$ over the jet factors, and $l$ the number of factors other than $u_1$. The exponent of $u_1$ is $d-l<0$. Write $p_l(j)$ for the number of partitions of $j$ into exactly $l$ positive parts. Take $p_0(0)=1$ and zero for negative arguments. At fixed $(d,j)$ the dimension at length $l>d$ is $p_l(j)$. Give $f,h$ degrees $(d,j),(d+1,j-1)$ respectively. In the following table $H^1,H^2$ denote the cohomology at $\lambda=0$ in this complex, the degree-two coefficient having degrees $(d+1,j)$.

| Range | $\dim H^1$ | $\dim H^2$ |
|---|---:|---:|
| $d\le-2$, $l=1-d-j$ | $p_l(j)-p_l(j-1)$ | $p_l(j)-p_l(j-1)$ |
| $d=-1$ | $\mathbf1_{j=0}$ | $\mathbf1_{j=1}$ |
| $d\ge0$, $l=d+1$ | $p_l(j)-p_l(j-1)$ | $0$ |

To prove the table, compare $B$ on degrees $(d,j-1)$ with $B-u_1$ on $(d,j)$ by the injective vertical maps $T$ in the commutative square. In degree one projection to $f$ gives the kernel of $B-u_1$ modulo the two images of $T$. Degree two is its cokernel on those quotients. Both horizontal maps increase $d$ by one. On a length-$l$ monomial each has diagonal coefficient
$$
                         d+j+l-1
$$
times $u_1$, with all other terms increasing $l$ by one. Indeed $Bu_1=u_1^2$ and the part of $Bu_i$ divisible by $u_1$ for $i>1$ is $(i+1)u_1 u_i$.

For $d\le-2$ both horizontal maps are square. The kernel and cokernel of each project, after triangular elimination, onto its single possible zero diagonal at $l=1-d-j$. Between the cokernels $T$ acts there by its length-preserving part, differentiating only jets $u_i$ with $i\ge2$. This is injective on positive lengths by the coefficient of the highest differentiated jet. For $l=0$ there is no source in this range. Hence the vertical map on cokernels is injective. The kernel on the quotients is the difference of the two kernels, and the cokernel is the difference of the two cokernels, as displayed.

For $d\ge-1$ the length $d+1$ is absent in the target. At the remaining lengths the diagonal is invertible except for $d=-1,j=1,l=1$. Thus both maps are surjective away from that exception, with kernels of the missing dimensions. At $d=-1,j=1$ the sole horizontal source of $B-u_1$ is $u_2/u_1^2=-T(u_1^{-1})$. Its image is zero, and the class of $u_2/u_1$ remains in degree two. This proves the table. In every case a degree-one class has a representative $\chi f_0$ with $(B-u_1)f_0=0$ in the quotient.

## All orders in the curvature coefficient

For $f_0$ as above, solve successively for the coefficients $f_n$ of $(2g\lambda)^n$ by
$$
           (B-u_1)f_n=-D_3 f_{n-1},\qquad n\ge1 .
$$
At step $n$ the degrees of $f_n$ are $(d-n,j+3n)$. Every monomial on the right admits division by $u_1$ in its principal-part representative. Its diagonal divisor after that division is
$$
                         d+j-1+2n+l .
$$
For $d\ge-1$ this is positive since $j+3n>0$ requires $l\ge1$. For $d\le-2$ the initial kernel starts at length $1-d-j$. The operator $D_3$ never decreases length. The divisor is thus at least $2n$ at every subsequent step. Solve in increasing length, dividing by $u_1$ and the displayed integer in each leading term. Only finitely many lengths occur at fixed order. In particular for $f_0=1/u_1$ one gets
$$
 f_1=\frac{u_4}{u_1^3}-\frac{5u_2u_3}{u_1^4}+\frac{5u_2^3}{u_1^5},
 \qquad \text{pole order of } f_n\le 4n+1.
$$
All degree-two representatives lift unchanged. Consequently the supported cohomology is a formal power series module on its classical classes. Indeed, subtract the lifts of the lowest coefficient and its boundary and iterate. To check independence, a primitive of a relation with zero constant term is closed at order zero. Subtract a lift of that closed coefficient and divide the remaining relation by the parameter. This proves independence successively at each order.

For general $z$ profiles the same representative $\chi f$, with $f$ the series of $f_n$, obeys
$$
      \delta(\chi f)=-a\,\partial_z(\chi f)
                      -\frac{3d+j-1}{2}\,a'\chi f .
$$
Each $u_i$ has line weight $1+i/2$ in (1), and $\chi$ has line weight $-1/2$. The expression $3(d-n)+(j+3n)$ is independent of $n$. Thus the pole starting at $\chi/u_1$ transforms with line weight $-2$. This last calculation proves covariance. A lift to all ambient jets remains open.

The [integer checks](mixed-kdv-lift.py) compute both differentials independently by the Leibniz rule, verify the dimension table in 246 complexes and solve three lifts through power eight with exact rational coefficients. The [transcript](mixed-kdv-lift.log) gives all eleven terms of $f_2$.

~~~sh
python3 -IB mixed-kdv-lift.py | cmp - mixed-kdv-lift.log
~~~
