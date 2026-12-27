# The Weyl coefficients of the two-line singlets

Use the [two defining lines](pair-spectrum.md) with $K\ge2$,
$\epsilon_3=0$ and $\beta=\epsilon_2=-K\epsilon_1\ne0$.
For odd $n\ge3$ subtract the value for two independent oscillators
at the same $\beta$ from the rotation singlet,
$$
 \sum_{\substack{0\le i\le n\\\mathrm{rotated\ modes}}}
 (-1)^i\binom ni[t(z^{n-i}w^i),t(z^iw^{n-i})]
 -\frac{2(n+1)!}{2^{n-1}}\beta^{n-2}\,1 .                       \tag{1}
$$
On the exchange sector $\tau=\pm1$, this has degree exactly $n-3$
in the angular operator $J$. Its highest coefficient is
$$
 \boxed{\displaystyle
 [J^{n-3}]\,(1)
 =-2n(n-1)K^{n-4}(\tau K-1)\epsilon_1^{n-2}.}                  \tag{2}
$$
At $n=3$ the symmetric value minus the antisymmetric value is
$-24\epsilon_1$. The sum in (1) counts both orders of each pair
in the [cubic singlet](outer-action.md#can-the-curvature-be-removed).

For $\epsilon_1>0$ every **even Weyl coefficient** of (1) from
power zero through $n-3$ is strictly negative on symmetric colours
and strictly positive on antisymmetric colours. This sign statement
concerns the Weyl expansion. Ordinary powers of $J$ mix its coefficients.

## Relative oscillator

Write $u=(x_1+x_2)/2$ and $r=(x_1-x_2)/2$ for the mean and relative
coordinates. Reflection $\tau$ sends $r$ to $-r$ and acts by colour
exchange on simultaneous invariants. The two momenta are $P\pm Y$,
where
$$
 P=\frac{\beta}{2}\partial_u,\qquad
 Y=\frac{\beta}{2}\left(\partial_r+\frac1{Kr}(1-\tau)\right),
 \qquad J=\frac2\beta(Pr-uY).
$$
In these coordinates [GRZ (2.23)](https://arxiv.org/pdf/2309.16929v3#page=13)
gives the modes as the sum over the two sites of the Weyl averages
of $(P\pm Y)^i(u\pm r)^j$ divided by $\beta$ for $t(z^iw^j)$.
Here the localized relative derivative in (2.21) has been shifted
by $1/(Kr)$. This preserves its commutator with $r$ and its
anticommutation with reflection.

Put $\omega=2\tau/K$ and place all reflection factors on the right.
The two pairs commute with each other and satisfy
$$
 [P,u]=\frac\beta2,\qquad [Y,r]=\frac\beta2(1+\omega),
 \qquad \tau Y=-Y\tau,\quad \tau r=-r\tau .
$$
A Weyl symbol uses commuting $P,u,Y,r$. Its quantization averages
all orders of each monomial and leaves the rightmost reflection fixed.
This is a basis change triangular in total degree. Indeed the relations
put each word into coordinate, momentum, reflection order. In the
localized differential operators the highest derivative terms of
these ordered monomials are independent for each reflection power
$0,1$. Write $H=Pr-uY$ in the commuting variables. The Weyl average
of $H^N$ has leading term $(\beta/2)^NJ^N$ in angular degree.
To see this, subtract the operator $(Pr-uY)^N$. Its lower-degree
symbol is invariant under simultaneous determinant-one linear
changes of both pairs. For two pairs the only invariant generator
is their determinant $H$, since a pair of columns of nonzero
determinant can be carried to $(1,0),(0,H)$. Induction gives
the assertion. Even powers preserve exchange.

For a homogeneous relative symbol $F$ of degree $h$, left multiplication
of its Weyl average by $Y$ has symbol
$$
 YF+\frac{\beta}{4}(\partial_rF)(1+\kappa_h\omega),
 \qquad
 \kappa_h=\begin{cases}1/h&h\ \mathrm{odd},\\-1/(h+1)&h\ \mathrm{even}.\end{cases}
$$
Indeed powers of $L=s_1Y+s_2r$ for scalar coefficients $s_1,s_2$
span each degree. The commutator is
$$
 [Y,L^i]=\frac{\beta s_2}{2}L^{i-1}
 (i+\mathbf1_{i\ \mathrm{odd}}\omega)\qquad(i\ge1).
$$
Average $[Y,L^i]L^{h-i}$ over the $h+1$ possible positions
$0\le i\le h$ to get the difference between $YL^h$ and its
Weyl average. The reflection picks up $(-1)^{h-i}$.

For even $m,\ell$ let $R_j(m,\ell)$ multiply
$$
 \left(\frac{\beta}{4}\right)^j\binom mj
 \ell^{\underline j}Y^{m-j}r^{\ell-j}
$$
in the symbol of the ordered product $Y^m r^\ell$, where
$\ell^{\underline j}=\ell!/(\ell-j)!$ and $0\le j\le\min(m,\ell)$.
For the recursion absorb $\binom mj$ into $F_j(m,\ell)$ and allow
odd $m$ as well. The multiplication rule gives
$$
 F_j(m+1,\ell)=F_j(m,\ell)
 +(1+\kappa_{m+\ell-2j+2}\omega)F_{j-1}(m,\ell)
$$
with $F_0=1$ and invalid indices zero. For even $m,\ell$ put
$V=2\omega-\omega^2$, $D=m+\ell-2j+3$. Two steps give
$$
 F_j(m+2,\ell)=F_j(m,\ell)+2F_{j-1}(m,\ell)
 +\left(1+\frac{V}{D(D+2)}\right)F_{j-2}(m,\ell).
$$
For $a\ge0$ set $V_a=\prod_{b=0}^{a-1}(V+4b(b+1))$, including $V_0=1$.
The solution is
$$
 R_j(m,\ell)=
 \sum_{\substack{0\le a\le\lfloor j/2\rfloor\\\mathrm{paired\ contractions}}}
 \frac{j^{\underline{2a}}V_a}
 {2^a a!\prod_{b=0}^{a-1}(m-1-2b)(\ell-1-2b)(D+2b)} .        \tag{3}
$$
Indeed multiply (3) by $\binom mj$, use
$VV_a=V_{a+1}-4a(a+1)V_a$, and clear the denominators of the
$V_a$ coefficient in the two-step recursion. The identity is
$$
 \begin{aligned}
 D(m+2)(m+1-2a)
 &=(D+2a)(m+2-j)(m+1-j)\\
 &\quad+2D(m+2-j)(j-2a)\\
 &\quad+(D-2a)(j-2a)(j-2a-1)\\
 &\quad+2a(\ell+1-2a)(m+1-2a).
 \end{aligned}
$$
It follows by substituting $D=m+\ell-2j+3$. The initial row
$m=0$ contains only $F_0=1$.

## Singlet projection

For two auxiliary scalar pairs $s,v$ write
$A_s=s_1P+s_2u$ and $C_s=s_1Y+s_2r$, and likewise for $v$.
The generating operator for the first input is
$$
 t((s_1z+s_2w)^n)=
 \frac2\beta
 \sum_{\substack{0\le m\le n\\m\ \mathrm{even}}}
 \binom nm A_s^{n-m}C_s^m .
$$
Apply $2(\partial_{s_1}\partial_{v_2}-\partial_{s_2}\partial_{v_1})^n/(n!)^2$
to its product with the $v$ input. The factor two accounts for
the reversed order at odd $n$. Each ordinary contraction contributes
$\beta(s_1v_2-s_2v_1)/4$. The relative pair has the same determinant
factor and the additional multiplier (3) for $j$ contractions,
by a determinant-one change of variables and homogeneity.

Take $d$ contractions in total and $N=n-d$. The remaining symbol
is invariant and homogeneous of degree $2N$, hence a multiple of $H^N$.
Compute the multiplier at $(P,u)=(1,0)$ and $(Y,r)=(0,1)$.
For $d-j$ ordinary and $j$ relative contractions the two initial
relative degrees must be $m=y+j,\ell=x+j$, with $x+y=N$.
Indeed the surviving monomial in the auxiliary variables is
$s_1^xs_2^yv_1^yv_2^x$ times the determinant to power $d$.
The projection pairs opposite components, forcing these exponents.
Both $x$ and $y$ have parity $j$, so $N$ is even and $d$ is odd.
The normalized derivative without its factor two gives
$$
 (-1)^j
 \sum_{\substack{0\le i\le d\\\mathrm{determinant\ expansion}}}
 \frac{\binom di}{\binom n{y+i}}
 =(-1)^j\frac{(n+1)x!y!}{(N+1)!}.
$$
This follows by integrating
$(n+1)\xi^{y+i}(1-\xi)^{x+d-i}$ on $[0,1]$ and summing.
The two input binomials and the choices of contracted factors give
$(n!)^2/(j!(d-j)!(x!y!)^2)$. Thus the term of degree $2N$ before
the free subtraction is
$$
 \frac8{\beta^2}\left(\frac\beta4\right)^d
 \frac{(n+1)(n!)^2 H^N}{(N+1)!N!}
 \sum_{\substack{0\le j\le d\\\mathrm{relative\ contractions}}}
 \frac{(-1)^j}{j!(d-j)!}
 \sum_{\substack{0\le x\le N\\x\equiv j\ (\mathrm{mod}\ 2)}}
 \binom Nx R_j(x+j,N-x+j).                                    \tag{4}
$$
The term $a=0$ of (3) gives $R_j=1$ in this sum. For $N>0$
both parity sums are $2^{N-1}$ and the alternating sum vanishes.
For $N=0$ the double sum is $2^{n-1}/n!$, giving precisely
the free value in (1). This exhausts $d=1$.

## Highest power and strict signs

For $d=3$, only $j=2,3$ remain after subtraction. With $y=N-x$
the residual double sum in (4) is
$$
 \frac{V}{2(N+3)}
 \left(
 \sum_{\substack{0\le x\le N\\x\ \mathrm{even}}}
 \frac{\binom Nx}{(x+1)(y+1)}
 -
 \sum_{\substack{0\le x\le N\\x\ \mathrm{odd}}}
 \frac{\binom Nx}{(x+2)(y+2)}\right).
$$
The first sum is $2^{N+1}/((N+1)(N+2))$ by shifting the binomial
to degree $N+2$. The second is $N/(N+4)$ times the first,
by integrating $\xi((1+\xi)^N-(1-\xi)^N)/(N+4)$ on $[0,1]$.
Insert the difference into (4) and take the leading term of the
Weyl average. At $N=n-3$ this gives
$\binom n2\beta^{n-2}V$, which proves (2).

For arbitrary odd $d\ge3$ take the contribution of fixed $a\ge1$
in (3), with $2a\le d$. Factor
$$
 \frac{V_a}{2^a a!\prod_{b=0}^{a-1}(N+3+2b)}
$$
out of the double sum in (4). Write $h=j-2a$ and $L=d-2a$.
For each of $x,y$ use
$$
 \frac{1}{\prod_{b=0}^{a-1}(x+h+1+2b)}
 =\frac{\int_0^1\xi^{x+h}(1-\xi^2)^{a-1}d\xi}
 {2^{a-1}(a-1)!}.
$$
The parity restriction $x\equiv h$ and the binomial sum over $h$
give the remaining factor
$$
 \frac{\displaystyle
 \int_0^1\!\!\int_0^1
 (1-\xi^2)^{a-1}(1-\eta^2)^{a-1}
 \left((\xi+\eta)^N(1-\xi\eta)^L+
       (\xi-\eta)^N(1+\xi\eta)^L\right)d\xi\,d\eta}
 {2^{2a-1}((a-1)!)^2 L!}>0.
$$
Here $N$ is even. In each exchange sector
$V=4(\tau K-1)/K^2\ge-3$ is nonzero, so each $V_a$ for $a\ge1$
has the sign of $\tau$. Since $d$ is odd and $\beta<0$ for
$\epsilon_1>0$, (4) gives the claimed strict signs.

## Exact replay

The [standard-library calculation](singlet_symbol.py) compares (4)
with the original two-site commutators on all $u^i r^j$ with
$i+j\le7$ through $n=13$, at $K=2,3,5$ and $\epsilon_1=2$.
It checks (3) against individual multiplications, the free constant,
(2) and the signs through $n=23$.

~~~sh
python3 -IB singlet_symbol.py | cmp - singlet_symbol.log
~~~
