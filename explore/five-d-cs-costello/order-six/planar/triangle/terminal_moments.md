# All polynomial moments of the three terminal placements

Use the three marked disks and the coordinates of
[the terminal star calculation](terminal31.md).
The full signed integral against **any rational polynomial in
the positions and harmonic values** $H_i$ belongs to
$$
                    \mathbb Q+\mathbb Q\pi^2.
$$
At every positive total degree in the face areas the span is
exactly this space. The result applies separately to each
of the three disks. In particular the calculation provides
moments for polynomial insertions at higher orders of the
[marked recursion](marked.md).

There is a reason for retaining the two orders in this calculation.
On $p<q$, before adding the reflected half, a $\log 2$ term can
occur. We compute its coefficient by one residue at $r=1$.
Reflection reverses that coefficient and preserves the coefficient
of $\pi^2$. These statements refer to the explicit coefficients
in the calculation, requiring no independence assertion for
$\log 2$ relative to the other two constants.

## The possible last integrands

First consider **twice** the integral on $p<q$. Use (5) of
[the density calculation](terminal31.md#full-signed-measure)
and perform the same seven elementary moments. The harmonic
values on $Q,U,V$ are $h,hp,hq$. The remaining monomials
can be kept in the form
$$
 x^d(1-x)^f t^n r^k p^i q^j (1-p)^A(1-q)^B
                    \left(\frac p{1-p}\right)^c,             \tag{1}
$$
where $c=0,1$ distinguishes the two summands. They satisfy
$$
 1-c\le k\le n,\qquad d\ge n-k+1-c,\quad f\ge k,\qquad
 A\ge k+c-1,\quad B\ge n-k .
$$
Indeed the only extra $t$ factors come from
$(1-p)(1-x)rt$ and $(1-q)xt$ in the positions. At $c=0$
one also starts with $r t x(1-x)$.

Use $\delta=1-r$. We describe the last integrand in $dr$ as
$$
   \frac{P}{\sqrt r}
     +\frac{\phi}{\pi} E
     +\frac1\pi\sqrt{\frac{\delta}{r}}\,R,\qquad
             \phi=2\arcsin\sqrt r,                             \tag{2}
$$
where $P=P_0+P_1\log r$ and similarly for $E,R$. These six
coefficients are rational functions with poles only at $r=1$,
except that $E_0$ may have a simple pole at zero. The following
bounds at infinity are important:
$$
 E_0,E_1,R_1=O(r^{-2}).                                         \tag{3}
$$

Here is a proof with degree tracking. Write the $q$ integral
in the variable $D=1-\delta q$. The result is
$$
 \frac{r^{i+c}}{\delta^{i+j+A+B+5}}
 \int_r^1(1-D)^{i+j+c}(D-r)^{4+A+B-c}D^{-3-i-A}\,dD .
$$
The two coefficient functions, without and with $\log r$,
are regular at zero. To see this with the lower endpoint
expanded, a term in powers $D^u,D^v$ from the two binomials
gives exponents $i+4+A+B-v$ and $u+2+B$ of $r$. On the
logarithmic terms these are equal. At infinity the ordinary
coefficient thus decays at least as $1/r$ and the logarithmic
coefficient is $O(r^{c-3-A})=O(r^{-2-k})$.

For the $t$ integral use $D=r+\delta x$ now. Split it as the
integral up to $1/D$ minus the part from $1$ to $1/D$.
As in [the one-ratio formula](terminal31.md#integration-down-to-one-ratio),
the completed integral is
$\mathrm B(n+1,3/2)D^{-n-1}$. Expand
$$
 x^d(1-x)^f=\delta^{-d-f}(D-r)^d(1-D)^f ,
$$
and let $u,v$ index the powers of $D$ from the two binomials.
For $s=u+v-n-1\ge0$ the arcsine average of $D^s$ is polynomial
in $r$, giving $P/\sqrt r$ after the $r^{k-1/2}$ factor.
For $s=-m<0$ the average is $r^{1/2-m}$ times a polynomial of
degree $m-1$ in $\delta$. This gives $E$ with exponent at zero
at least $k+d+v-n-1\ge-1$ and growth at infinity at most
$r^{k-f-u-1}$ before the $q$ integral. The log coefficient
of that integral has at least two powers at zero. This proves
the bounds on $E$.

The subtracted part has a sum over $0\le j'\le n$ with extra
$(1-D)^{j'+3/2}$. After taking out $\sqrt\delta$ the measure
is $dx/\sqrt x$ and the second binomial for $v$ is now of
degree $f+j'+1$. At $s\ge0$ the corresponding integral is
polynomial in $r$ of degree at most $s$. Together with the
same prefactors this grows at most as $r^{k+j'-n}$ at infinity.
At $s=-m<0$ use the recurrence for $B_m$ in the one-ratio
formula. Its rational part consists of powers $r^{-1}$
through $r^{1-m}$, empty for $m=1$. Thus the corresponding
terms have exponents at zero at least $k+d+v-n-1/2\ge-1/2$,
and at infinity at most $k-f-u-1$. These two rational
contributions give $R$ with the stated bounds after the $q$
integral.

Only the inverse tangent part of $B_m$ is left. Its multiplier
after taking out $\arccos\sqrt r/\pi$ is rational. It is
exactly $-2$ times the corresponding completed $E$ multiplier.
Indeed, before multiplying by the $q$ integral, the original
$x,t$ integral is analytic at $r=0$, since
$(1-x)t/(1-xt)\le1$ in the binomial expansion of the square
root. With $r^{k-1/2}$ restored it has only half-odd powers.
The terms $P/\sqrt r$ and $\sqrt{\delta/r}\,R$ already have
this property there. Since $\arccos\sqrt r=\pi/2-\arcsin\sqrt r$,
the integral powers must cancel identically. This proves (2).

## The residue rule

Write $[\delta^{-1}]$ for ordinary Laurent extraction about
$\delta=0$, using $\log r=\log(1-\delta)$. All integrals
below use the same constant part as in
[the endpoint calculation](terminal31.md#evaluation-at-the-endpoints).
The coefficients of $\log 2$ and $\pi^2$ in the integral of
(2) are respectively
$$
  2[\delta^{-1}]\frac{P}{\sqrt r},\qquad
        -\frac12[\delta^{-1}]\frac{P_1}{\sqrt r}.             \tag{4}
$$
Everything else is rational.

For the first term of (2), use $B(a,b)$ of that calculation
with $a$ positive half-odd and $b$ integral. For $b>0$
both the beta integral and its $a$ derivative are rational
by polynomial expansion in $r$. At $b=-m\le0$ the recurrence
gives log coefficient
$2(-1)^m\binom{a-1}{m}$. Differentiation gives its derivative
for a log insertion, and the coefficient of $\pi^2$ in
$B_a$ is $-(-1)^m\binom{a-1}m/2$ by the same recurrence.
These are exactly the two Laurent extractions.

For the last term of (2), $R_0$ gives only rational values
after dividing by $\pi$, by the half-odd beta shifts.
By (3) the rational function $R_1$ is a sum of powers
$\delta^{-m}$ with $m\ge2$. Thus the only derivatives used
are $B_a(1/2,3/2-m)$. The corresponding undifferentiated
values vanish by the recurrence. The derivatives divided
by $\pi$ are rational since the first downward step has zero
multiplier on the derivative at $(1/2,1/2)$.

For the middle term put $I_m=\int_0^1\phi\delta^{-m}dr/\pi$.
Integration by parts as in the endpoint calculation gives
$$
 I_1=-2\log2,\qquad I_m=0\quad(m\ge2),\qquad
             \int_0^1\phi\,dr/(\pi r)=2\log2.
$$
For $m=1$ and for $1/r$ use primitives $-\log\delta$
and $\log r$, respectively. For $m\ge2$ the primitive
$\delta^{1-m}/(m-1)$ has zero constant boundary term after
multiplication by $\phi$, and the remaining beta value vanishes.
By (3) the coefficients of $1/r$ and $1/\delta$ in $E_0$
coincide, so the entire $E_0$ integral is zero. The terms
of $E_1$ use only $m\ge2$. For $n=m-1$ the primitive
$(\delta^{-n}-1)/n$ gives
$$
 \int_0^1\phi\delta^{-m}\log r\,dr/\pi
      =-\frac1{n^2}-\frac{B_a(1/2,1/2-n)}{\pi n}.
$$
In fact the endpoint contributes $-1/n^2$, and the logarithms
from $B_a(1/2,1/2)$ and $I_1$ cancel using
$(\delta^{-n}-1)/r=\sum_{i=1}^n\delta^{-i}$. This proves (4).

## Reflection

The completed $t$ integral, including the other integrations
at fixed $r$, is precisely $P/\sqrt r+E$. Continue it as
this integral over all $r>0$. The $t$ range is then
$0<t<1/(r+\delta x)$, even when it no longer describes a
physical disk. The bounded integrals at each fixed $r>0$
give the same formulas on both sides of one. Interchange
$A,B$ and $U,V$ in the insertion. With primed coordinates
on the reflected order the change of variables is
$$
 (p',q',x',t',r')=(q,p,1-x,rt,1/r),
 \qquad (u',v',z',w')=(v,u,1-z,1-w).
$$
It interchanges $\alpha,\beta$ and preserves $\tau$ and
the completed range. The two terms of (5) transform with a
common $1/r$, cancelled by the $t$ Jacobian. This covariance
uses the polynomial position formulas, so it holds throughout
the completed range. For the completed response per unit $dr$
the transformation is therefore $F(r)\mapsto F(1/r)/r^2$.

The two parts of this response, rational and inverse square-root
times rational over $\mathbb Q(r,\log r)$, transform separately.
For instance near zero their powers have distinct fractional
parts even in the presence of a logarithm. Thus the first
Laurent coefficient in (4) reverses sign under this substitution,
as also follows from preservation of the residue of a differential
and the negative derivative of $1/r$. The second coefficient
is preserved because $\log(1/r)=-\log r$ supplies a second sign.
Taking half the sum of the two ordered answers proves the theorem.

## Checks and sharpness

On the full disk the insertion $\Delta_{013}$ gives
$$
           \frac{17}{8624000}+\frac{83\pi^2}{743178240}.
$$
Its coefficient vector and that of the bare result have nonzero
determinant. Since $\sum_F\Delta_F=1$, multiplication by this
sum supplies either vector at every positive degree, proving
sharpness. On just the $p<q$ half the log coefficient for
$\Delta_{034}$ is $43/1397088000$ and for the reflected
$\Delta_{143}$ it is the negative of this number.

The [program](terminal_moments.py) checks the residue rule
against the beta recurrences. The [table](terminal_moments.json)
uses coefficient order $1,\log2,\pi^2$ and includes all
55 monomials of degree through two in the nine face areas.
For each row it gives the index list in the displayed face
order starting at zero, the first ordered half, and the full
value. Every row sum in the quadratic array gives its linear
moment, the linear sum gives the bare mass and the quadratic
trace independently recovers $S_2$. The last table gives the
ordered moments of $H_U^n,H_V^n$ and the full value of either,
through $n=16$. These checks include the cancellation and
preservation assertions separately.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B terminal_moments.py | cmp - terminal_moments.json
~~~
