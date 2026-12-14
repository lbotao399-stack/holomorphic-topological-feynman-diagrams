# Integrated currents and a dual triangle for the relative central class

I checked the [integrated charge algebra](../../explore/twisted-holography-N4/symmetry/integrated.md),
including arbitrary polynomial tangent tests. The following
direct dual calculation also detects its central extension.

## Sign and quotient checks

In the ordered superfield coefficient at a monomial with $s$
odd variables, the field has parity $s+1$ and its odd variation
has parity $s$. Moving the variation coefficient through the
complementary monomial costs $(-1)^{s(3-s)}=1$. Extracting it
from the variation of the full field costs $(-1)^s$. Thus
the left derivative has the displayed coefficient
$(-1)^s\epsilon(S,T)$. The right derivative contributes
$(-1)^{|F|(s+1)}$ because the integrated charge has parity
$|F|+1$. This cancels the sign of passing the bracket through
the complementary monomial, since $3-s$ and $1+s$ have equal
parity. With the inverse pairing the result is $-E(\Delta F)$.
For integration by parts in the second charge, both tangent
and odd terms acquire $(-1)^{|F|}$, in the latter case from
$-(-1)^{|\Delta F|}$. The Hessian contraction vanishes by
symmetry on the two equal types of indices and cancellation
of the two mixed orders. Differentiating the generating form
in its $m-1$ differential slots leaves precisely $(p-1)!$
in the denominator. In particular swapping two odd tangent
slots gives a minus sign on their derivatives and a second
minus sign when moving the first extracted odd matrix past
the second into the specified order.

The two-block exchange needed here is valid by polarizing
each block separately before using the two-direction primitive.
The action test on central fields separates lengths by overall
scaling, so applying the [faithfulness argument](2026-12-13-flux-extension.md#the-physical-commuting-currents)
does not require any assertion of trace independence.
The multiplier for the divergence homotopy raises $(w,v)$
degree by one. Its one-pair anticommutator is one plus
the even-coordinate Euler degree minus the odd-vector degree.
Only the constant top vector remains outside its contraction.
Potential primitives for divergences have enough length that
taking one $v$ derivative still gives a relative graviton
density. Thus quotienting by actual total derivatives is valid,
also when they differentiate polynomial tests.

## A functional detecting the top charge

Use the two independent tangent momenta $p,q$ of the relative
central ghost test. Their exponents $\beta,\gamma$ have positive
total degrees $m,n$. Write $x^\alpha$ for any polynomial test
monomial, $\alpha!=\alpha_1!\alpha_2!$, and use the oriented
two-by-two determinant. Define
$$
 \mathcal L(x^\alpha p^\beta q^\gamma)
 =\mathbf1_{\alpha+(1,1)=\beta+\gamma}
     (-1)^{|\alpha|}
     \frac{\alpha!(m-1)!(n-1)!}{(|\alpha|+2)!}
     \det(\beta,\gamma).
$$
This is antisymmetric under interchange of the two ghosts.
It is the coefficient functional of the oriented triangle
$$
 \mathcal L\!\left(e^{t\cdot x+z\cdot p+w\cdot q}\right)
   =\det(z,w)\!\!\int_{\substack{a,b>0\\a+b<1}}
                  e^{-t\cdot(az+bw)}\,da\,db ,
$$
with zero on monomials missing a ghost momentum. In fact the
determinant selects one $z$ and one $w$ in opposite slots.
The remaining powers integrate to
$(m-1)!(n-1)!/(m+n)!$, and their binomial coefficients
times the exponential factorials give
$\alpha!\det(\beta,\gamma)$.

For $T_i=\partial_{x_i}+p_i+q_i$ a nonzero contribution
requires $\alpha+(1,1)=\beta+\gamma+e_i$. In particular
$|\alpha|=m+n-1$. The two momentum multipliers give the
factor
$$
 m\det(\beta+e_i,\gamma)+n\det(\beta,\gamma+e_i)
                =(m+n+1)\det(\beta,\gamma).
$$
This is exactly canceled by the lower factorial and opposite
sign from the derivative. If $\alpha_i=0$, both momentum
exponents in that slot vanish so their original determinant
was zero. Thus $\mathcal L(T_i R)=0$ for every relative
polynomial $R$, whereas
$$
                \mathcal L(p_1q_2-p_2q_1)=1.
$$
The central restriction kills the differential, as each
interaction has commutator color. This gives a direct
functional obstruction at every positive unitary rank and
allows arbitrary polynomials in both tangent variables.
It uses both restrictions $m,n\ge1$. In the absolute complex
a primitive can contain an undifferentiated ghost.

The product $\theta_1 v_1\theta_2\theta_3 v_2$ has the positive
top sign, while the first potential is odd and hence the
charge bracket has the negative sign. The bulk lifts with
those regular parts commute. For the other pair
$w_1x_1^2/2,w_2x_2$ the top coefficient vanishes but the
bulk bracket survives. Both impossibility statements require
a Lie comparison inducing the specified common regular map.

The [coefficient check](2026-12-13-integrated.py) expands
17,775 triangle coefficients and checks 36,000 total
derivatives through degree 15 per ghost, recovering
[the unit determinant value](2026-12-13-integrated.json).

~~~sh
python3 -B 2026-12-13-integrated.py | cmp - 2026-12-13-integrated.json
~~~
