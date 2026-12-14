# Arbitrary pole powers on both Wilson triangles

Take the [projective integral](README.md) in (1) with the three
independent shifts $p,r,m$ and absolute convergence as there.
Before the physical normalization the bounds are

| Graph | Period space |
|---|---|
| 1 | Level four through weight six |
| 2 | $\pi$ times level two through weight four |

The [replay](triangles.py) rebuilds all six determinants from
the original graphs and verifies the substitutions and divisors
of the moving letters. By the [sector argument](README.md#exponents-forced-by-convergence)
work term by term. Use exponents $\alpha,\beta,\gamma,\delta,\eta,
\phi,\psi,\chi$ in order $a,b,c,d,e,f,g,h$.

We use rational integration against ordered words as in the
[opposite square](../square-opposite/README.md). Partial fractions
introduce at most one letter per integration. Integrate higher poles
and polynomial parts by parts, shortening the word differentiated.
Take the constant term at each endpoint in the distance to it or
in the inverse variable at infinity. For convergent sums this is
the ordinary limit. Rational poles can require Taylor coefficients
of words, found by differentiating their defining equations. For
moving letters, differentiation and integration by parts give
shorter words times logarithmic differentials of differences
of adjacent letters or endpoints. Indeed each differentiated
kernel is a double pole. Move the derivative to the two boundaries
of that integration and resolve adjoining poles by partial fractions.
Equal adjacent letters follow by shuffle or common displacement.
Include leading factors at infinity. It therefore suffices to
record the divisors and integration constants, keeping outer
variables fixed until inner terms are combined.

## Graph 1

Use the [spoke variables](../triangle.md#the-pair-of-spokes-at-vertex-2),
writing $w=ac/(a+c)$ here to reserve $p$ for the pole power.
Put $s=a-w,z=e+w$. Thus $a=s+w,c=w(s+w)/s$, $0<w<z,s>0$.
As before, $H=H_0+sX$ and $Y=(a+c)(T+dH_0)$.
The $d$ integral apart from $(a+c)^{-m-3/2}$ gives
$$
 \mathrm B(\delta+1,m+1/2-\delta)\,T^{\delta-m-1/2}H_0^{-\delta-1}.
$$
Here $\mathrm B(a,b)=\int_0^1 t^{a-1}(1-t)^{b-1}dt$.
The parameters are positive by convergence, and this value is
rational. Including the two-spoke Jacobian, all the remaining
$w,s$ dependence is
$$
 w^\gamma(z-w)^\eta(s+w)^{\alpha+\gamma-2m-1}
 \frac{s^{m-1/2-\gamma}}{(H_0+sX)^{r+1/2}}\,dw\,ds .            \tag{1}
$$

As in the [scalar triangle](../triangle_scalar.md), let
$$
 A=fg/X,\quad B=gh/X,\quad C=hf/X,\quad
 P=z+B,\quad Q=b+A,\quad R=AB+AC+BC .
$$
Use $(f,g,h)=(R/B,R/C,R/A)$ with absolute Jacobian
$R^3/(ABC)^2$ and set $P+Q=1$ by homogeneity. Thus
$X=R^2/(ABC),H_0=X,T=X(PQ+C)$ and $z=P-B$ lies in $(0,1)$.
The combined exponent of $X$ from the three denominator factors
after the $d$ integral is $-p-r-m-2$, an integer.

Expand $w^\gamma(z-w)^\eta$ in powers of $s+w$ and integrate
from $s$ to $s+z$. The only logarithm is $\log((s+z)/s)$.
For $s=u^2/(1-u^2)$ the half powers in (1) with $ds$ become
rational. Put
$$
 \sqrt z=\frac{2t}{1+t^2},\qquad
 \sqrt{1-z}=\frac{1-t^2}{1+t^2},\qquad 0<t<1.
$$
All poles and logarithmic letters in $u$ are among
$0,1,-1,\pm i\sqrt{z/(1-z)}$. The logarithm of the positive
argument $(z+(1-z)u^2)/u^2$ is fixed by value zero at $u=1$.
The result has weight at most two in $t$ with letters
$0,\pm1,\pm i$. Indeed differences have only those divisors, and
at $t=1$ the two moving poles escape. Their kernels vanish uniformly
on the integration interval after removal of fixed endpoint
singularities by shuffle regularization.

At fixed $z$ use
$$
 U=1+xZ,\quad Q=(1-z)/U,\quad A=jQ,\quad
 B=QxZ,\quad C=QZ(1-x)/U,\quad P=1-Q
$$
for $0<j,x<1$, $Z>0$. The Jacobian is $Q^3 Z/U^2$ as in the
scalar calculation. We have
$$
 PQ+C=Q(z+Z)/U,\qquad
 R=\frac{Q^2 Z}{U}\{j(1+Zx^2)+Zx(1-x)\}.
$$
The remaining radical uses just $\sqrt{1-z}$ and $\sqrt{z+Z}$.
Integrate $j$ first. Its only possible divisors are $j,1-j$
and the affine factor in braces, whose endpoint values are
$Zx(1-x)$ and $U$. This introduces at most one logarithm.
The $x$ letters including both endpoints are now
$$
       0,\quad1,\quad -1/Z,\quad \pm i/\sqrt Z .
$$
For positive $Z$ the endpoint logarithms have their real branches.
In $\sqrt Z$ all differences and leading factors have divisors
supported on $0,\pm i$ and infinity. At $Z=0$ the moving $x$ letters
escape, leaving fixed endpoint words and explicit $\log Z$ powers.

Finally set $\sqrt Z=2\sqrt z\,y/(1-y^2)$ on $0<y<1$.
Then $\sqrt{z+Z}=\sqrt z(1+y^2)/(1-y^2)$. All $y$ letters are
$$
 0,\quad\pm1,\quad\pm i,\quad\pm v,\quad\pm1/v,
 \qquad v=(1+it)/(1-it).
$$
At $y=0$ the constant of $\log Z-2\log y$ is $\log(4z)$, already
of level four in $t$. The moving letters stay off the interval for
$0<t<1$. At $t=1$ they limit to $\pm i$ off the path, so the
endpoint words there are of level four. Differences have divisors
only at $0,\pm1,\pm i$ and infinity. The word factors from (1)
and the $y$ integration therefore multiply by shuffling and can
be integrated in $t$. The two integrations in (1) and the four
in $j,x,y,t$ give the asserted weight.

## Graph 2

Use the [bridge ordering](../bridge.md#the-three-variables-off-the-cycle),
where $h$ is the bridge, and $Y=(c+d)(T+hH)+cdH$.
Put $c=sw,d=s(1-w)$ and define
$$
 k=\gamma+\delta+1/2-m,\qquad
 l=2m-\gamma-\delta-\chi .
$$
Integration in $h,s,w$, in that order, gives
$$
 \begin{aligned}
 &\mathrm B(\chi+1,m+1/2-\chi)\,
 \mathrm B(k,l)\,
 \mathrm B(\gamma+1-k,\delta+1-k)\\
 &\qquad\times T^{-l}H^{-(r+\chi+3/2+k)} .
 \end{aligned}
$$
Indeed $Y=s\{T+(h+s w(1-w))H\}$, the Jacobian is $s$ and
the $s$ numerator after the bridge integral is $s^{k-1}$.
All six parameters are positive by absolute convergence. The
first two beta values are rational and the third is a rational
multiple of $\pi$. Both remaining determinant exponents are integers.

Here $X=e+f+g$. Take $A=ef/X,B=eg/X,C=fg/X$,
$P=a+A,Q=b+B$. The same star formulas apply with
$(e,f,g)=(R/C,R/B,R/A)$, $P+Q=1$, $H=X,T=X(PQ+C)$.
The domain is $0<A<P,0<B<Q,C>0$. In $A$ the only possible
non-endpoint letter is $-BC/(B+C)$ from $R$. Its endpoint
divisors use $BC$ and $(P+C)B+PC$. Thus the $B$ letters are
$0,Q,-C,-PC/(P+C)$. For the constant at
$B=0$, normalize $A$ by $P$. The moving letter is
$-BC/(P(B+C))$. For fixed positive $P,C$ it approaches zero
with scale $B/P$. Splitting at $\sqrt{B/P}$ and rescaling the
lower piece by $B/P$ leaves only the letters $0,-1$ in that
piece, fixed endpoint words in the upper piece and explicit
logarithms of $B/P$. The estimates below for the split in $C$
apply verbatim.
At $C=\infty$ they limit to the fixed
endpoints, an escaping letter and $-P$. The integration constants
there use only letters with divisors $P,Q,P+Q$ and explicit
logarithms of those factors. Indeed normalize $B$ by $Q$, then
the finite moving letter at that limit is $-P/Q$, which escapes
at $P=1$.

The $C$ letters are $0,-P,-Q,-PQ$ on the positive half-line.
Their differences have divisors $P,Q,P-Q$. To fix the constants as
$P$ decreases to zero split the half-line at $\sqrt P$. On the lower
piece put $C=P u$. The finite nonzero letters tend to $-1,-1$, and
the remaining moving letter escapes. On the upper piece the small
letters coalesce at zero and the other tends to $-1$. In both pieces
these replacements give the constant term, retaining all powers of
$\log P$ from the split and rescaling. Indeed the absolute integral
of each kernel difference on its piece is bounded by a constant
times $\sqrt P$ by direct integration. After regularizing the
fixed endpoints, the other kernels cost at most powers of
$1+|\log P|$, by integration or shuffle removal of pure endpoint
words. The error therefore tends to zero. Higher Taylor terms,
when needed, follow from the moving differentials. Only words on
the half-line with letters $0,-1$ remain in these constants.
The map $u\mapsto u/(1+u)$ takes them to ordinary unit-interval
words with letters $0,1$.

The final letters in $P$ are $0,1/2,1$. Split at $1/2$, reverse
the second interval and double each half. The letters become
$0,1,2$ and the rescaling contributes at most powers of $\log 2$.
Reversal on the unit interval takes these letters to $1,0,-1$.
All logarithmic constants, including $\log 2$, are thus level two.
The internal collision at $P=1/2$ is between negative $C$ letters,
so it is removable in the original word integrals. Combine endpoint
values before removing cutoffs. There are four integrations
in $A,B,C,P$ after the three beta factors. This proves the second
bound.

~~~sh
python3 -B triangles.py | cmp - triangles.json
~~~
