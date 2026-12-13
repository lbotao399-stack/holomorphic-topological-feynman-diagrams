# Exact opposite-minor faces at $x=0$ and $v=0$

Use the variables and tree polynomial $G$ of the [six-edge chart](swap.md),
with $Y=\partial_yG$ and $T=\partial_tG$. This calculation takes the
normal components of the [identity certificate](identity-field.json)
before multiplication by the outward sign or the overall constant.
The sum of the two faces is
$$
 \boxed{\frac{15\pi^4}{16}-4\pi^2-\frac{49}4\zeta(3)-\frac{81}2}.
$$

The [exact replay](xv.py) checks the two trace polynomials directly,
the resistance substitutions, the five inner primitives, the rational
identity for the outer primitive, and both of its endpoint values.
[Receipt](xv.json)

## The common face

Interchanging $x,v$ and $z,s$ simultaneously preserves $G,Q,Y,T$,
where $Q=x+y+v$. The sum is therefore the positive projective
integral on $x=0$ of
$$
 \frac{v^2t^2}{10G^3 Q\sqrt{YT}}
 [90svy-18svz+90sy^2+90vy^2-371vyz-78vz^2-45zy^2].
$$
Here positive refers to the integration region. The individual
monomials are absolutely integrable by the certificate's face tests.

Take the two parallel pairs with totals $Q=v+y$ and $M=z+t$.
Write $a=vy/Q,\ b=zt/M,\ \alpha=v/Q,\ \beta=z/M$. Then
$$
 v=\frac a{1-\alpha},\quad y=\frac a\alpha,\quad
 z=\frac b{1-\beta},\quad t=\frac b\beta,\qquad
 G=QM(s+a+b),\quad Y=M(s+v+b),\quad T=Q(s+z+a).
$$
Use projective scale $s+a+b=1$, leaving $a,b>0,\ a+b<1$.
The two absolute Jacobians are $Q^2/a$ and $M^2/b$. The scale
condition has derivative one in $s$. For a numerator monomial
$v^i y^j z^n t^2 s^d$ the remaining measure is
$$
 (1-a-b)^d
 a^{i+j-7/2}\frac{\alpha^{5/2-j}(1-\alpha)^{3-i}}
                    {\sqrt{1-(1-a)\alpha}}\,
 b^{n-1/2}\frac{\beta^{-1/2}(1-\beta)^{2-n}}
                    {\sqrt{1-(1-b)\beta}}\,
 da\,db\,d\alpha\,d\beta .
$$
The exponents $3-i$ and $2-n$ are nonnegative integers.

## Integrating both shares and one resistance

Let $P=\pi/2$ and $A=\arctan r$. Put $a=1/(1+r^2)$ with $r>0$.
For the inner variable use $b=u^2/(1+u^2)$, so $0<u<r$.
Define the finite polynomials
$$
 H_0(u,B)=B,\qquad
 H_j(u,B)=\frac{(2j-1)(1+u^2)H_{j-1}(u,B)-u}{2j}.
$$
For $B=P-\arctan u$ they give
$$
 \int_0^1\frac{\beta^{j-1/2}}{\sqrt{1-\beta/(1+u^2)}}d\beta
 =2\sqrt{1+u^2}\,H_j(u,B).
$$
Indeed use $\beta=(1+u^2)\sin^2\phi$ and integrate
$\sin^{2j}\phi$ by parts. The $\alpha$ moments have the same
formula at $1/r$ with angle $A$.

Thus the first-pair multiplier in $dr$ and the second-pair
multiplier in $du$, including a possible extra power $b^k$, are
$$
\begin{aligned}
 f_{ij}(r)&=\frac4{(1+r^2)^{i+j-2}}
 \sum_{m=0}^{3-i}(-1)^m\binom{3-i}m H_{3-j+m}(1/r,A),\\
 g_{nk}(u)&=\frac{4u^{2(n+k)}}{(1+u^2)^{n+k+1}}
 \sum_{m=0}^{2-n}(-1)^m\binom{2-n}m H_m(u,P-\arctan u).
\end{aligned}
$$
Write $K_{nk}(r)=\int_0^r g_{nk}(u)\,du$.
For $d=0$ use $f_{ij}K_{n0}$ and for $d=1$ use
$f_{ij}[r^2 K_{n0}/(1+r^2)-K_{n1}]$.
The five required pairs $(n,k)$ are
$(0,0),(0,1),(1,0),(1,1),(2,0)$. Their primitives are rational
polynomials in the angle through degree two. For example
$$
 K_{00}(r)=\left[\frac{-4B^2+B u^3-5B u-u^2}{2}\right]_{u=0}^{u=r}.
$$
All five are supplied explicitly in the replay and checked by
differentiating with $dB/du=-1/(1+u^2)$.

## The outer integral

Collect these products with the seven coefficients of the
common face. The resulting integrand in $dr$ is
$$
 \frac{d}{dr}U(r,A)
 +\frac{-36 A^3+72 P A^2+(332A-246P)/5+14 A(A-P)/r}
       {1+r^2}.
$$
Here $U$ is the cubic polynomial in $A$ given by the four
rational coefficients in the replay's reduction function. This
identity is checked after clearing denominators, taking
$dA/dr=1/(1+r^2)$. Its endpoints are $81/2$ at zero and zero
at infinity. For the first, substitute the Taylor series of
$\arctan r$ through degree five in the primitive. At infinity
put $r=1/u$, $A=P-\arctan u$.

The polynomial part integrates to $15P^4-16P^2$. For the last
term, reflection about $P/2$ gives
$$
 \int_0^P A(P-A)\cot A\,dA
 =\int_0^P A(P-A)\tan A\,dA
 =\frac78\zeta(3).
$$
Integration by parts against $-\log\cos A$ and the cosine series
of $\log(2\cos A)$ leaves $\sum_{j\ {\rm odd}}j^{-3}$. The
constant term vanishes and the integrated series is absolutely
convergent, as in the [exchange calculation](../exchanges.md).
Together the endpoint difference and the two remaining integrals
give the stated value.

~~~sh
python -B xv.py | cmp - xv.json
~~~
