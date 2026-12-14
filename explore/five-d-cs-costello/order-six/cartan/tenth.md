# Ten integrations on the five split response charts

For cores **56, 59, 61, 62, 64** the thirteen scalar sums in the
[six-loop reduction](fold.md) admit **four-dimensional formulas**.
This improves the [ninth integration](ninth.md) on these five cores.
The [parallel star calculation](parallel.md) covers core 50 separately.
The proof uses the actual positivity conditions on the recovered
star. They reduce to one interval and one half-line. Only two
angles remain on that domain. Although the two angles involve
different square roots, their differentiated integrals require
the same elliptic curve.

For the four integrations on the [response fiber](fiber.md)
we use iterated integrals of at most four meromorphic differentials
on algebraic curves, including fixed initial data as specified
below. The six integrations through the original triangle keep
the [conic evaluation](six_lengths.md) after [residue cancellation](periods.md#which-logarithms-survive).
No independence of final values is assumed.

## Exact positive image

Use the vertices $s,m$ and lengths $y,z$ of the
[second star](fiber.md#the-second-star). In these five cases
$z$ joins $m$ to another neighbour $n$ of $s$. Call the third
neighbour $o$. With $H$ and the four other lengths fixed, the
following quantities are constants in $y,z$.
$$
 \begin{aligned}
 \alpha&=a+g(y+z),&\beta&=\rho z,\\
 \delta_m&=z(f-g y),& \delta_n&=\gamma z,\qquad \gamma=-a-f,\\
 g\delta_o&=w\alpha-\gamma(f-g y).
 \end{aligned}                                                     \tag{1}
$$
Each of $a,g,\rho,f,\gamma,w$ is multiaffine in the other four
lengths. All equalities for $\beta$ allow the orientation sign
from the [response basis](fiber.md#the-second-star).

To verify (1), use $n$ as sink of the two neighbour paths,
the first path along $z$ from $m$ and the other from $o$.
Put the orientations of $y,z$ in series so their $E$ columns
are equal to $u$. The first neighbour path proves $\beta=\rho z$
by expansion of the mixed determinant. Write $J_1,J_2$ for
the two rows in the inverse star formula. Then
$J_1=z u^{\mathsf T}$ and
$u^{\mathsf T}\operatorname{adj}(D)u=g$.
The first diagonal entry of the recovered star times $\alpha$
is therefore $\delta_m+\delta_n=z^2g-z\alpha=-z(a+g y)$.
The off-diagonal entry $\delta_n$ is divisible by $z$ and has no
$yz$ term by [the bordered minor argument](fiber.md#two-affine-coordinates),
so write it $\gamma z$. This gives the stated $\delta_m$.

The second neighbour path has equal coefficients on $y,z$,
so $\delta_o+\delta_n$ is affine in their sum alone.
At $\alpha=0$ and nonzero $z$ the rank-one adjugate and
the off-diagonal entry give
$$
   \delta_o+\delta_n=J_2\operatorname{adj}(D)J_2^{\mathsf T}
                    =\gamma^2/g .
$$
Thus $g(\delta_o+\delta_n)=v\alpha+\gamma^2$ for a coefficient $v$.
Substitution of $g z=\alpha+\gamma+f-g y$ gives (1) with
$w=v-\gamma=\partial_z\delta_o$. This also proves the multiaffine
assertion from the corresponding one for the original minors.

Put $\theta=f-g y$. On the positive image
$\alpha,\theta,\gamma>0$. Since $g z=\alpha+\gamma+\theta$
we must have $g>0$, hence $f>0$. The last arm then forces $w>0$.
Conversely for $\rho\ne0$ the entire image is obtained by taking
$$
 g,f,\gamma,w>0,\qquad
 0<\theta<f,\qquad \alpha>\gamma\theta/w .
 \tag{2}
$$
Indeed $y=(f-\theta)/g$ and $z=(\alpha+\gamma+\theta)/g$ are
positive and so are all three arms. The original image theorem
now applies. The absolute measure is
$dy\,dz=g^{-2}\,d\theta\,d\alpha$.

## Just two angles

Write $F=\gamma f/w$ and $B=w+\gamma$. After extracting factors
rational in the four remaining lengths, the complete list of
functions required by the two integrations in (2) is
$$
 \boxed{\displaystyle
 \sqrt F,\quad \pi\sqrt\gamma,\quad
 \sqrt{-a}\arctan\sqrt{\frac{-a}{F}},\quad
 \sqrt B\,\arctan\frac{\sqrt{FB}}{\gamma}.}                          \tag{3}
$$
Here $-a=\gamma+f$ and all roots on the path are positive.
Indeed the [response density](fiber.md#the-two-primitives)
including its Jacobian, now in $\alpha,\theta$, is a finite
sum of powers
$$
         \alpha^{j+1/2}(\alpha+\gamma+\theta)^l
$$
times the rational factors, with $j,l$ integral. To see this,
all five lengths are Laurent polynomials in $\alpha$ and ordinary
polynomials in $\alpha+\gamma+\theta$ by (1). The remaining
determinant factor contributes $\alpha^{9/2}\beta^{-12}$.
The absolute affine Jacobian from $y,z$ to $\alpha,\beta$
in the earlier formula is canceled when using $dy\,dz$ here.

Integrate in $\theta$ first. In terms of $\alpha+\gamma+\theta$
the lower endpoint is $\alpha+\gamma$ throughout.
The upper endpoints below and above $\alpha=F$ respectively are
$$
      (B/\gamma)(\alpha+\gamma^2/B),\qquad \alpha-a.
$$
For the exponent $l=-1$ integrate the resulting logarithms
by parts in $\alpha$. A power $\alpha^{j+1/2}$ always has a
power primitive. The boundary products at $F$ cancel since the
two upper endpoints agree. At zero and infinity the constant
term vanishes by nonintegral exponents, including for logarithms
at infinity.

With $s=\sqrt\alpha$ the remaining terms are even rational
differentials in $s$ with possible poles at zero and at roots
of $s^2+q$, one positive shift $q$ per summand.
Their primitives are odd rational functions and rational multiples
of $\sqrt q\,\arctan(s/\sqrt q)$, by partial fractions.
The lower-endpoint integral over the full half-line therefore
uses only $\pi\sqrt\gamma$. At the split the rational values
are multiples of $\sqrt F$. The two angle values give exactly
the last two entries of (3), using
$\sqrt F>0$ and $\sqrt{\gamma^2/B}=\gamma/\sqrt B$.

Throughout, use the same $\alpha$ cutoffs in the three boundary
contributions. The combined endpoint limits exist by the original
absolute convergence and Fubini for almost every remaining setting.
The finite singular terms cancel as in the [fiber rule](fiber.md#the-two-primitives).

For example, an absolutely convergent scalar test on (2) gives
$$
 \int_0^f\int_{\gamma\theta/w}^\infty
 \frac{d\alpha\,d\theta}{\sqrt\alpha(\alpha+\gamma+\theta)^2}
 =\frac{\pi}{\sqrt\gamma}
  -\frac2{\sqrt{-a}}\arctan\sqrt{\frac{-a}{F}}
  -\frac2{\sqrt B}\arctan\frac{\sqrt{FB}}{\gamma}.
$$
Here the three primitives in $s$ follow directly from the three
linear shifts. At $\gamma=f=w=1$ this is
$\pi-2\sqrt2\arctan\sqrt2$.

## A fixed cubic in the third variable

Call the four unused lengths $r,t,l$ and the scale in this order.
Use zero-based edges.

| Core | $r$ | $t$ | $l$ | Scale |
|---:|---:|---:|---:|---:|
| 56 | 5 | 7 | 3 | 8 |
| 59 | 5 | 8 | 3 | 10 |
| 61 | 1 | 2 | 4 | 5 |
| 62 | 6 | 7 | 9 | 12 |
| 64 | 3 | 4 | 10 | 13 |

Set the scale to one. For $j=f,\gamma,w$ let $r_j$ be the zero
of the affine function $j$ in $r$. Use the shape
$$
      k=\frac{r_\gamma-r_f}{r_w-r_f}.
$$
The [controls](tenth.json) verify nonzero slopes, distinct roots
and $\partial_t k\ne0$ at the one-based test lengths with their
corresponding responses. Scaling all lengths and the response
together preserves the shape. These are generic conditions.
At fixed $H,l$ trade $t$ for $k$ by solving the equation above,
including $1/|\partial_t k|$ in the measure. The equation has
degree at most three in $t$. Indeed each $r_j$ is a ratio of
affine functions of $t$. Subtracting two roots and taking their
ratio cancels the common denominator of $r_f$. Include **every**
positive real branch satisfying the original inequalities, split
at poles and critical points. The resulting $t$ is algebraic
in $l$ for fixed $k$. The conditions (2) determine intervals
in $r$ by affine inequalities.

Now $x=(r-r_f)/(r_w-r_f)$ gives
$$
 F=q\,x(x-k)/(x-1),\qquad
 q=\frac{\partial_r\gamma\,\partial_r f}{\partial_r w}(r_w-r_f).
$$
Thus each rational multiple of $dr/\sqrt F$ pulls back to a
meromorphic differential on the **fixed** curve
$$
                Y^2=P(x)=x(x-1)(x-k).
$$
The scalar square roots in $l$ can be taken on a finite algebraic
cover. Work on each regular interval with the branches determined
by the original positive measure. The first entry of (3) requires
just such differentials. The second rationalizes immediately by
$\sqrt\gamma$, giving elementary functions with algebraic arguments.

## Removing the two other moving roots

For either of the last two entries in (3) call the affine
radicand of its multiplier $A$, so $A=-a$ or $B$.
Write its angle as $\varphi$. For any rational vector field $W$
in $r,l$ the derivative $W\varphi$ is a rational multiple of
$1/\sqrt{AF}$ over the algebraic data. Indeed the tangent squared
is $A/F$ or $AF/\gamma^2$. The derivative is its logarithmic
derivative times half the tangent divided by one plus its square.

Integrate in $r$ first. Decompose the coefficient of $\varphi$
into derivatives of $\sqrt A$ times rational functions in the
sense $\partial_r(\sqrt A\,R)$ and simple fractions
$$
             h_p=\frac{\sqrt{A(p)}}{\sqrt A(r-p)}
$$
with algebraic multipliers. This is the same
[affine reduction](adjacent.md#isolating-just-three-moving-moments).
A pole at the root of $A$ contributes only to the derivative
since half-integer exponents never give a logarithm there.
After integration by parts the derivatives give endpoint products
and integrals of rational multiples of $dr/\sqrt F$.

For the normalized integral of $h_p\varphi$ take the total
$l$ derivative along the chosen branch of $t$. Write $A=m(r-u)$
and let primes denote derivatives in $l$. Use
$$
 \lambda=\frac{p'-u'}{p-u},\qquad
 X=u'+\lambda(r-u),\qquad W=\partial_l+X\partial_r .
$$
Then $W(r-u)=\lambda(r-u)$, $W(r-p)=\lambda(r-p)$ and
$\partial_l h_p+\partial_r(Xh_p)=0$.
For moving endpoints $d(l),e(l)$ the transport rule is
$$
 \frac{d}{dl}\int_d^e h_p\varphi\,dr
  = (e'-X(e))h_p(e)\varphi(e)
   -(d'-X(d))h_p(d)\varphi(d)
    +\int_d^e h_p W\varphi\,dr .
$$
The last integrand again uses only the radical $\sqrt F$. It
does not require the simultaneous cover of $A$ and $F$.
An initial value at a regular $l$ is obtained by integrating
a meromorphic form times an angle on that simultaneous cover,
a word of length at most two.

## Last transport and checks

On the fixed cubic reduce arbitrary meromorphic differentials
by exactly the pole reductions of the [fixed quartic](ninth.md#transporting-the-poles).
In polynomial degree $n\ge0$ the leading multiplier now is
$n+3/2$ and the output degree is $n+2$. This leaves the two
forms $dx/Y,x\,dx/Y$, rational logarithms, and normalized
simple-pole forms
$$
 \nu_p=\frac{Y(p)\,dx}{(x-p)Y(x)},\qquad
 \partial_p\nu_p=d_x\!\left(\frac{-Y(x)}{(x-p)Y(p)}\right)
             +\frac{(x-p)\,dx}{2Y(p)Y(x)}.
$$
The derivative follows by the cubic Taylor expansion at $p$.
The first two forms vary only by endpoint evaluations, and the
normalized simple poles have derivatives involving these forms
and algebraic endpoints. Thus any one of the cubic integrals
uses at most two successive meromorphic differentials in $l$.
The transported angle integral above needs at most three, and
the final integration in $l$ at most four.

For apparent poles caused by the decomposition split at the pole
and take constant terms at both ends, keeping a common physical
cutoff as in the [ninth rule](ninth.md#paths-convergence-and-checks).
In particular transport is first applied at fixed cutoff distance.
Local algebraic series with logarithms can be differentiated
there and the constant terms taken afterward. Endpoint values in
the angle transport then involve algebraic functions and at most
one logarithm. Split the outer intervals at all collisions and
exceptional values, merging identical algebraic branches. These
are finite operations on the relevant algebraic covers. Absolute
convergence and finite-dimensional interpolation as in the
response calculation justify the combined limits. The remaining
four variables are the three entries of $H$ and $k$.

The [replay](tenth.py) tests (1) in $y,z,r,t$ by multiaffine
interpolation at the five control responses, verifies the shape
derivatives and the cubic substitution, and checks both transport
identities and the scalar test.

~~~sh
python3 -B tenth.py | cmp - tenth.json
~~~
