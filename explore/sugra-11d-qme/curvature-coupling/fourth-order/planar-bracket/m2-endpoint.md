# Two parallel M2 endpoints distinguish a bulk zero from a commuting pair

Use the [line modes](comparison.md#which-algebra) $T(p)=t(\exp(p_x x+p_y y))$. In this calculation write $T(p,0),T(0,q)$ for the transverse and longitudinal modes with scalar frequencies $p,q$. Their area is $x=pq$. In [Gaiotto and Rapčák, (2.9), (2.20)–(2.24), (2.31)–(2.32)](https://arxiv.org/pdf/2012.04118v1#page=19), take $L_{2,0,0}$ ending from the right on $S_{0,0,1}$. Put $h=\epsilon_1\ne0$. Write $g=-\epsilon_2/h$ for the exponent of the two-point function in this calculation. Thus
$$
 \epsilon_3=(g-1)h,\qquad \sigma_2=h^2(1-g+g^2),\qquad
 \sigma_3=h^3g(1-g).
$$
The endpoint state is $\psi=(z_1-z_2)^g$. Act on the **right** with $\psi\circ\partial_i=-\partial_i\psi$, strip $\psi$, and set the centre $C=(z_1+z_2)/2$ to zero. At relative position $u=(z_1-z_2)/2$, let $C_j$ and $M_j$ be the coefficients of $(qu)^{2j}/(2j)!$ of the resulting commutator $[T(p,0),T(0,q)]$ and the single mode $T(p,q)$ respectively. These are coefficients of the regular factor in an endpoint operator product. The full line algebra is retained before taking this matrix element.

For $t=hpq/2$ the collision coefficient is
$$
 \boxed{C_0=\frac4{h^2}
 \left(1-e^{-t}{}_1F_2\left(g+\tfrac12;\tfrac12,\tfrac12;\tfrac{t^2}4\right)\right).}       \tag{1}
$$
For $-1/2<g<2$ real with $g\ne0,1$, it never vanishes at any nonzero imaginary $t$. For $0<g<1$ **all** its nonzero complex zeros have positive real part. One M2 has commutator zero at every $t=i\pi n$, $n$ an integer. This is a statement about the right action. The left action sends $C_j(t)$ to $-C_j(-t)$ and $M_j(t)$ to $M_j(-t)$.

At any complex $g$, the first four coefficients satisfy
$$
 \boxed{\begin{aligned}
 &(g+1)C_0-(5g+7)C_1+(4g+6)C_2\\
 &\quad -t^2\left(\frac{C_1}{2}-\frac{2g+3}{3}C_2+
       \frac{(2g+3)(2g+5)}{30}C_3\right)
 =\frac{2\sigma_3(pq)^2}{15h^3}.
 \end{aligned}}                                                        \tag{2}
$$
Thus the commutator is detected by relative degree at most six for **every** nonzero complex area at $\sigma_3\ne0$, even at a zero of (1).

## Evaluation on the endpoint

The two defining operators are
$$
 t_{0,d}=\frac{(C+u)^d+(C-u)^d}{h},\qquad
 t_{2,0}=\frac h2\left(\partial_C^2+\partial_u^2+
                          \frac{g(1-g)}{u^2}\right).
$$
After conjugating the left differential operator by $\psi$, the relative part becomes $D=\partial_u^2+2g\partial_u/u$ on even polynomials. Both defining operators are formally self-transpose before this conjugation. Raising with $[t_{2,0},t_{a,b}]=2b t_{a+1,b-1}$ therefore gives $t_{a,b}^{\mathsf T}=(-1)^a t_{a,b}$, with formal transpose $\mathsf T$ reversing products. The right commutator is the negative left commutator with $p$ replaced by $-p$.

For the left action with $\psi$ stripped,
$$
 T(p,0)=\frac2h e^{hp\partial_C/2}\cosh\left(\frac{hp}2\sqrt D\right),
 \qquad T(0,q)=\frac2h e^{qC}\cosh(qu).
$$
The even power series defines the first expression without any choice of square root. Indeed conjugation by $\exp(\lambda(\partial_C^2+D))$ sends $C$ to $C+2\lambda\partial_C$ and $u^2$ to
$u^2+4\lambda(u\partial_u+g+1/2)+4\lambda^2D$. In $T(0,q)$ set $\lambda=hp/(4q)$ and take the $q^0$ term. This selects the fully raised mode at every degree.

Write $J=j+1/2$ locally, $(v)_k=v(v+1)\cdots(v+k-1)$ and $(v)_0=1$. Define the two hypergeometric functions by the convergent series
$$
 \begin{aligned}
 H_j(t)&={}_1F_2(J+g;J,1/2;t^2/4)
  =\sum_{\substack{k\ge0\\\mathrm{even\ powers}}}
        \frac{(J+g)_k}{(J)_k}\frac{t^{2k}}{(2k)!},\\
 B_j(t)&={}_1F_1(J+g;J;t/2)
  =\sum_{\substack{k\ge0\\\mathrm{powers}}}
        \frac{(J+g)_k}{(J)_k}\frac{(t/2)^k}{k!}.
 \end{aligned}
$$
The rising factorial ratio grows at most polynomially in $k$ on compact $g$ sets. Acting on $\cosh(qu)$ with $D^k$ gives coefficient $q^{2k}(J+g)_k/(J)_k$ in the prescribed relative powers. The opposite order acts first on $1$. Transposition now gives
$$
 C_j=\frac4{h^2}\big(1-e^{-t}H_j(t)\big),\qquad
 M_j=\frac2h e^{-t/2} B_j(-t).                                    \tag{3}
$$

For the second identity, the left mode $T(p,q)$ is
$e^{-q t_{0,2}/(2p)}T(p,0)e^{q t_{0,2}/(2p)}$ by the lowering commutator. The centre gives $e^{t/2}$ at zero. For the relative part put $v=qu^2/(hp)$. The result on $1$ is
$$
 e^{-v}\sum_{\substack{l\ge0\\\mathrm{relative\ powers}}}
 \frac{v^l}{l!}{}_1F_1(g+1/2+l;1/2;t/2).
$$
This follows by acting on $e^v$ with each $D^k$. The coefficient of $v^j/j!$ is the $j$th forward difference in the first argument at $g+1/2$. Each difference sends ${}_1F_1(A;B;z)$ to $(z/B){}_1F_1(A+1;B+1;z)$. Since $v t/2=(qu)^2/4$ this proves the relative coefficient in (3) after $p\mapsto-p$. All divisions used for raising and lowering cancel in the series.

To prove (2), replace every $C_j$ in its left side by $H_j$. The constant terms cancel and both sides of the resulting equality before subtraction have $t^{2k}$ coefficient
$$
 \frac{4g(g-1)k(2k-1)(g+3/2)_{k-1}}
 {(2k+1)(2k+3)(2k)!(3/2)_{k-1}}\qquad(k\ge1).
$$
This follows by cancelling the common rising factorials. On the constant sequence $1$ the left side of (2) gives $2t^2g(1-g)/15$. Equation (3) proves the claim.

## Imaginary areas and the continuation of a resonance

At $t=i y$, $y$ real, $H_0(iy)$ is real for real $g$. Thus $C_0=0$ would require $y=\pi n$. For $n\ne0$ the beta integral gives
$$
 \frac{h^2}4 C_0(i\pi n)
 =\frac{2\sqrt\pi}{\Gamma(g+1/2)\Gamma(-g)}
 \int_0^1 s^{g-1/2}(1-s)^{-g-1}
       \sin^2\left(\frac{\pi n}2(1-\sqrt s)\right)ds.              \tag{4}
$$
Indeed for $-1/2<g<0$ average the series of $\cosh(t\sqrt s)$ against the beta probability density of parameters $g+1/2,-g$. The sine square vanishes quadratically at one, giving the continuation to $-1/2<\operatorname{Re}g<2$. For real $g$ the signs in the three intervals cut out by $0,1$ are $+,-,+$. The free cases $g=0,1$ give zero there.

At $g=0$ the right side of (1) reduces to $2(1-e^{-2t})/h^2$. The zero $t_n(g)$ continuing $i\pi n$ is simple near zero. For $n\ge1$,
$$
 \boxed{ t_n'(0)=\int_0^{2\pi n}\frac{1-\cos v}{v}\,dv>0 .}         \tag{5}
$$
In fact $1/\Gamma(-g)$ has derivative $-1$ at zero. In (4) substitute $w=\sqrt s$ and use $2/(1-w^2)=1/(1-w)+1/(1+w)$. The changes of variable $v=\pi n(1\mp w)$ give (5), since $\partial_t(h^2 C_0/4)=1$ at the free zero. These velocities increase strictly with $n$. On the same family at fixed $h$ the [bulk zero](resonance.md) has
$$
 \frac{h x_n(g)}2=i\pi n\left(1+\frac g2+
          (\delta_n-1/8)g^2\right)\pmod{g^3},
 \qquad \frac{\sigma_3^2}{\sigma_2^3}
   =\frac{g^2(1-g)^2}{(1-g+g^2)^3}.
$$
Thus the two displacements are perpendicular in the complex area plane. The real term in (5) cannot be absorbed into a common real Moyal parameter.

## Half-plane of the collision zeros

For $0<g<1$, subtract $\cosh t$ inside the beta average before continuing. With positive weight
$$
 w_g(s)=\frac{-\sqrt\pi\,s^{g-1/2}(1-s)^{-g-1}}
                  {\Gamma(g+1/2)\Gamma(-g)}
$$
one obtains
$$
 \frac{H_0(t)-\cosh t}{\sinh t}
 =\int_0^1 w_g(s)\,
 \frac{2}{\coth((1+\sqrt s)t/2)+\coth((1-\sqrt s)t/2)}\,ds .       \tag{6}
$$
Each term has strictly positive real part for $\operatorname{Re}t>0$, and strictly negative real part for $\operatorname{Re}t<0$. This follows from $\operatorname{Re}\coth z=\sinh(2\operatorname{Re}z)/(2|\sinh z|^2)$. A zero of $C_0$ off the imaginary axis requires the quotient to be one. Together with (4), this gives the half-plane assertion. On the positive real axis the integrand increases strictly from zero to the weight. The weight has infinite mass. Hence there is exactly one positive real zero, and it is simple by differentiation. Equation (2) still detects a nonzero commutator there.

## Ordered Wilson terms at the bulk zeros

Let $W_j$ be the same right-endpoint coefficient of the sum of all positive folded cycles in the [two-ghost identity](interval_all.md). Its value is
$$
 W_j=F(pq)M_j-C_j.                                                \tag{7}
$$
Here $F=J/e$ is the normalized [rank-one cubic](triality.md), with its original sign. The equality holds after summation at each polynomial jet. For each fixed $j$ its right side is entire in the area by (3) and [bulk convergence](convergence.md), so this Taylor series sums at every finite area. No interchange of a sum over individual graphs with the endpoint limit is used.

At **every** nonzero complex zero of $F$, applying the left side of (2) to $W_0,\ldots,W_3$ gives exactly $-2\sigma_3(pq)^2/(15h^3)$. On the imaginary slice in (4) already $W_0$ is nonzero at any such zero. In particular for fixed $n\ge1$ and small real $g$, evaluate (7) at the continued bulk zero $x_n(g)$,
$$
 \left.\frac{d}{dg}\frac{h^2}4 W_0\big(x_n(g)\big)\right|_{g=0}
 =\int_0^{2\pi n}\frac{1-\cos v}{v}\,dv-\frac{i\pi n}{2}.
$$
This separates Wilson contributions in an endpoint representation from the [symmetric single-mode projection](line-spacing.md). There is no assertion of a solution of the unrestricted eleven-dimensional equations.

## A direct check using the ordered triangle

Keep $h$ fixed. At $g=0$, $\sigma_3'=h^3$ and the only first-order Wilson graph in (7) is the [triangle](comparison.md#exact-first-nonlinear-term), with a minus sign on solving for the Wilson sum. Since the overall graph already carries $\sigma_3$, all its modes act on the free pair with $\psi=1$. Write $a,b>0$, $a+b<1$ for the weights of the two vertices. The two outputs have incoming momenta $(ap,(1-b)q)$ and $((1-a)p,bq)$. Their symmetric product has two assignments to the same brane and two to different branes. Using the right Weyl action gives
$$
 \left.h^2\frac{\partial W_j}{\partial g}\right|_{0}
 =-16t\int_{\substack{a,b>0\\a+b<1}}
 \sinh(at)\sinh(bt)
 \bigg(e^{-t}\cosh((1-a-b)t)
   +e^{-t(a+b-2ab)}(1-2b)^{2j}\bigg)\,da\,db .                     \tag{8}
$$
For the common brane the symmetric product supplies the hyperbolic cosine of half the oriented area times $h$. For distinct branes the two orderings commute. The two independent half-phases add to $-t(a+b-2ab)$ and the relative momentum is $(1-2b)q$ up to sign.

The first term integrates to $2e^{-t}(\sinh t-t\cosh t)$. Indeed the convolution of $\sinh,\sinh,\cosh$ at $t$ is $(t^2\cosh t-t\sinh t)/8$ by two integrations. This first term is exactly $h^2(\partial_g F)M_j$ at zero, since $\partial_g\sigma_2=-h^2$ and $\partial_g(\sigma_3^2)=0$ there. In the second term integrate in $a$ and reflect $b$ in $1/2$ in the term with denominator $1-b$. It becomes
$$
 -2\int_0^1\frac{(1-2b)^{2j}}b
 \left((1-e^{-2t})e^{2tb(1-b)}-2+e^{-2bt}+e^{-2(1-b)t}\right)db .
$$
This is $h^2(F\partial_g M_j-\partial_g C_j)$ at zero. To see the equality without expanding the phases, symmetrize $1/b$ to $1/(2b(1-b))$ and set $s=(1-2b)^2$. For a smooth function $f$ the derivative at zero of the continued beta average of parameters $J+g,-g$ is
$$
                \int_0^1\frac{s^{J-1}}{1-s}(f(1)-f(s))\,ds
$$
by subtracting the endpoint value. Apply this to $\cosh(t\sqrt s)$ and $e^{-ts/2}$ in (3).

At $t=i\pi n$ the two terms of (8) for $j=0$ give $-2i\pi n$ and $4\int_0^{2\pi n}(1-\cos v)\,dv/v$. At $g=0$ the Wilson sum vanishes identically in area, so motion of the bulk zero contributes nothing further. This derives the imaginary and real parts of the response separately from the graph.

The [complete collision-zero calculation](m2-zeros.md) determines the orientation from their reciprocal sum. Its critical harmonic scale grows as $2^{1/g}$.

## Isolating the ordered intervals at arbitrary area

The following test removes the entire scalar bulk multiplier from (7). It uses eight relative coefficients and holds for every complex $g,t$.

Put $A=g+1/2$, $w=s^{A-1}(1-s)^{-1-g}$ and $P=s^3(1-s)^4$ on $0<s<1$. Use the ordinary derivative $\partial_s$. Form the polynomial
$$
 Q(s)=\frac1w
 \left(\partial_s^2\,s-\frac12\partial_s-\frac{t^2}4\right)
 \left(-\partial_s+\frac t2\right)^2(wP).
$$
Here $\partial_s^2\,s$ means multiplication by $s$ followed by two derivatives. It has degree at most seven after the weight is removed. Each derivative costs at most one power of $s$ or $1-s$, and the only fourth derivative has the extra $s$. With $[s^j]$ denoting coefficient extraction,
$$
 \boxed{\displaystyle
  \sum_{\substack{0\le j\le7\\\mathrm{relative\ coefficients}}}
    [s^j]Q(s)\,\frac{(A)_j}{(1/2)_j}W_j
   =\frac{t^4}{4h^2}
     \frac{(A)_3(-g)_4}{(1/2)_7}.}                              \tag{9}
$$
In particular for $0<g<1$ and $t\ne0$ the Wilson intervals cannot all vanish. This is independent of the heat coefficients in $F$.

For $-1/2<g<0$ real, (3) gives the normalized beta average with weight $s^jw$ of the functions $\cosh(t\sqrt s)$ and $e^{-ts/2}$ for $H_j$ and $B_j(-t)$ respectively. The weight ratio in (9) restores the common beta normalization. Move the derivatives to the two functions. The vanishing powers of $wP$ kill all boundary terms. The resulting operator
$$
 \left(\partial_s+\frac t2\right)^2
 \left(s\partial_s^2+\frac12\partial_s-\frac{t^2}4\right)
$$
kills the first function at the inner step. The inner step sends the second to an affine function times itself, killed at the outer step. The constant $-4/h^2$ in $W_j$ gives $t^4/(4h^2)$. The beta average of $P$ gives the remaining factor. Both annihilations extend to all complex $g$ by the entire series, even with an arbitrary scalar in place of $F$.

## Replay

The [exact calculation](m2_endpoint.py) applies the repeated kinetic commutators to the original state before setting the centre to zero. It verifies 272 polynomial coefficients in $g$, (2) through $t^{60}$, and the two annihilations in (9) through $t^{40}$. Expanding both terms of the two-dimensional triangle before integration gives 160 separate checks through $t^{20}$. For the [root enclosures](m2_endpoint.log) use real interval signs and complex ball calculations on $e^t-H_0(t)$. At $0<g<1$ the coefficient ratio $(1/2+g)_k/(1/2)_k$ is bounded by $2k+1$. On a disk of radius one centred at $z$ the absolute bound is therefore $(2+v)e^v$ with $v=1+|z|$. On the much smaller circle of radius $r$ recorded in the log, the linear term strictly exceeds the absolute constant term plus $(2+v)e^v r^2/(1-r)$. The proof of the strip counts is independent of these finite checks. The four-coefficient identity and the high-harmonic analysis were derived with the independent reviewer who checked the signs of the right action.

~~~sh
python3 -IB m2_endpoint.py | cmp - m2_endpoint.log
~~~
