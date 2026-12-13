# Independent ordered-jet checks and the zeros of the two chambers

Use the [ordered two-vertex formula](../../explore/line-defects/4d-cs-crossing/chambers/pair.md).
The [second computation](2026-12-13-ordered-jets.py) integrates
the angular Taylor coefficients by partial fractions. Its
[receipt](2026-12-13-ordered-jets.json) checks all twenty degree-two
assignments, counting both chambers. This review concerns individual
scalar integrals before the vertex couplings and color operators.

## Current signs and angle dependence

Let $A\lambda,A(1-\lambda),B\mu,B(1-\mu)$ be the positive line
parameters at $AU,AV,BU,BV$, with $k$ the central parameter.
Use $C,a,b,Q$ as in the ordered formula. The two diagonal entries
of the spectral matrix are $k+A\lambda+B\mu$ and
$k+A(1-\lambda)+B(1-\mu)$. Its off-diagonal entry is $-k$.
Solving the harmonic equations with boundary values 1 and 0,
the normalized currents on the two legs at $U$ are
$$
 L=(1-a)\lambda+a\mu,\qquad M=(1-b)\mu+b\lambda .
$$
The remaining currents are $1-L,1-M$. A derivative at A has
negative sign, and a derivative at B has positive sign. This
comes from differentiating the exponent in each heat kernel.
The barred factors have no self-contractions in the spectral
Gaussian. The change of scale to $Q$ gives the radial integral
of $Q^{J+2}\exp(-Q|z|^2)$, hence $(J+2)!/|z|^{2J+6}$.
The multiplier from the horizontal Gaussian is independent of
these derivatives.

With $c=\cos\theta$ and $r=ab/((1-a)(1-b))$, the two terms of
the horizontal moment, after extracting the same-order prefactor,
are
$$
 (1-r)^2\frac{c\arccos(-c\sqrt r)}
              {\sqrt r(1-rc^2)^{3/2}}
 \;-\;(1-r)\frac{1-c^2}{1-rc^2}.
$$
This equals $W(r,c)$ in the calculation. At fixed vertex labels
the opposite ordering on B changes it to $-W(r,-c)$. Derivative
orders specified by successive B slots must then be interchanged.

## A single zero for each derivative list

After the explicit derivative sign and spectral factor have been
removed, the same-order answer is strictly increasing in $c$.
In fact for $F(h)=\arccos(-h)^2/2$ and $h=-\cos t$ the numerator
of $F'''(h)$ after multiplication by $(1-h^2)^{5/2}$ is
$$
 (1+2\cos^2 t)t-3\cos t\sin t.
$$
Its derivative in $t$ is $4\sin t(\sin t-t\cos t)>0$ for
$0<t<\pi$, since the factor in parentheses vanishes at zero
and has derivative $t\sin t$. The numerator also vanishes at
zero. Now
$$
 \partial_c W(r,c)=\frac{(1-r)^2}{\sqrt r}F'''(c\sqrt r)>0,\qquad
 W(r,\pm1)=\pm\sqrt{\frac{1-r}{r}}\arccos(\mp\sqrt r).
$$
The two limiting kernels are bounded in absolute value by
$\pi/\sqrt{ab}$, integrable on the triangle. The derivatives
admit the same type of bound on compact interior angle intervals.
The weight obtained by averaging the product of current shares
is strictly positive on the open triangle. Since $W(r,0)=r-1<0$,
every same-order scalar has **one simple zero** at an acute angle.
The opposite-order scalar has precisely the reflected obtuse zero.
This holds at every jet degree, including zero.

## Raw degree-two weights

For $j_1+j_2+j_3+j_4=2$ the normalized signed weights after
averaging over $\lambda,\mu$ and using $a,b$ symmetry are

| Derivative slots | Weight | Same order at $\pi/2$ after removing $z^{-5}$ | Floor of $2^{64}\cos\theta$ at the acute zero |
|---|---|---|---:|
| Twice on one endpoint | $1/3+(a^2-a)/6$ | $1/12-71/(72\pi^2)$ | 2122302311214824257 |
| Both vertices on one line | $1/6+(a-a^2)/6$ | $1/24-37/(72\pi^2)$ | 2270625797805705890 |
| Both lines at one vertex | $-1/4-(a-ab)/6$ | $37/(48\pi^2)-1/16$ | 2270625797805705890 |
| Different lines and vertices | $-1/4+(a-ab)/6$ | $35/(48\pi^2)-1/16$ | 2060654101879504576 |

The common factor outside the weighted integral is $3/(2\pi^2)$.
The equal middle zeros follow from an exact identity at every
angle. The vector field
$a(1-a)\partial_a-b(1-b)\partial_b$ annihilates $r$ and is tangent
to each boundary of the triangle. The integral of the divergence
after multiplying this field by $aW$ therefore vanishes, giving
$$
 \int (a-3a^2+2ab)W(r,c)\,da\,db=0.
$$
One can integrate first on $\eta<r<1-\eta$ and pass to the limit
by the bound above. The same equation holds for the opposite
kernel. Thus the third integral is exactly $-3/2$ times the second
in each chamber.

## A partial-fraction calculation of all required moments

For nonnegative $p,q$, put $x=a/(1-a)$ and $b=r/(x+r)$.
The density of $r$ weighted by $a^p b^q$ on the triangle is
$$
 K_{pq}(r)=r^q\int_0^\infty
     \frac{x^{p+1}\,dx}{(1+x)^{p+2}(x+r)^{q+2}} .
$$
The pole at $-1$ contributes a term of order $j=p+2-i-l$
with coefficient
$$
 (-1)^{p+q+1+i}\binom{p+1}{i}\binom{q+1+l}{l}
       \frac{r^q}{(1-r)^{q+2+l}}.
$$
The pole at $-r$ contributes order $j=q+2-i-l$ with coefficient
$$
 (-1)^{p+1+i+l}\binom{p+1}{i}\binom{p+1+l}{l}
       \frac{r^{p+1+q-i}}{(1-r)^{p+2+l}} .
$$
In both expansions use $0\le i\le p+1$, $l\ge0$ and $j\ge1$.
For $j>1$ the two integral factors are $1/(j-1)$ and
$r^{1-j}/(j-1)$. The residues of the simple poles sum to zero,
so their combined integral is the first residue times $\log r$.

Use a common upper cutoff $1-\eta$ for the resulting $r$ integrals.
For $s>-1$ let $L(s,k)$ denote the constant in the cutoff expansion
of the integral of $r^s/(1-r)^k$ from zero to $1-\eta$.
The full density is regular at one by its $x$ integral, so taking
the constant of the sum recovers the ordinary integral. The
derivative in $s$ provides the logarithm. Differentiating
$r^{s+1}/(1-r)^{k-1}$ in $r$ gives
$$
 (k-1)L(s,k)=(-1)^{k-1}\binom{s+1}{k-1}
               -(s-k+2)L(s,k-1).
$$
At $k=1$ use $L(s+1,1)=L(s,1)-1/(s+1)$ and the initial values
$$
 L(0,1)=0,\quad L(-1/2,1)=2\log2,\quad
 \partial_s L(0,1)=-\pi^2/6,\quad
 \partial_s L(-1/2,1)=-\pi^2/2 .
$$
The constants follow by direct integration. The derivatives follow
by the geometric series for $1/(1-r)$ and the even and odd
reciprocal squares. This method agrees with the original recurrence
on all 510 moments with $p+q\le4$ and half-integer or integer
powers from $-1/2$ to $16$.

## Independent angular controls

Expand $F''(h)-1$ using
$$
 \frac{h^2}{1-h^2}
 +\frac{h(\pi/2+\arcsin h)}{(1-h^2)^{3/2}} .
$$
At positive order $k$ in $c$ its coefficient multiplies the
moments of powers $k/2-1,k/2,k/2+1$ with weights $1,-2,1$.
The constant uses $r-1$. Independently substitute
$\theta=\pi/2-\arcsin c$ and $\sin\theta=\sqrt{1-c^2}$
in the elementary result. All 340 Taylor coefficients through
degree sixteen agree.

For $|c|\le1/2$ retain 102 terms beyond the constant.
The coefficient of $h^k$ above is nonnegative and at most
$4(k+1)$, since the positive coefficients of $\arcsin h$ sum
to $\pi/2$ and the coefficient of $h^{2i}$ in
$(1-h^2)^{-3/2}$ is at most $2i+1$. For $k\ge2$ the remaining
factor $(1-r)^2r^{k/2-1}$ and the absolute averaged current
weight are each at most one. With triangle area $1/2$, the
absolute omitted tail after degree $L=102$ is bounded by
$$
 \frac{3}{2\pi^2}\frac12
       \sum_{k>L}4(k+1)2^{-k}
 <\frac{L+3}{3\cdot 2^L}.
$$
The replay uses 384-bit interval arithmetic and this explicit
tail. Both endpoints of each resulting interval at $\theta=\pi/3$
give the same floor after multiplication by $2^{80}$ as the
elementary value. Bisection certifies the four zero intervals
listed above, testing both signs with the tail included.

~~~sh
python -B notes/reviews/2026-12-13-ordered-jets.py | cmp - notes/reviews/2026-12-13-ordered-jets.json
~~~
