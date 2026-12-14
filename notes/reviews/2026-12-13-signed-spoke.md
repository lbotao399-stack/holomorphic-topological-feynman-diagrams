# Signed mixed rims with vacancies 04 and 15

I checked [the continuation](../../explore/five-d-cs-costello/order-six/bipartite/signed_spoke.md)
and independently evaluated the new endpoint contributions. The
[script](2026-12-13-signed-spoke.py) compares the two orders of every
exceptional pair, even if a pair is unused in the graph list. All 35
unordered cases agree exactly. The [receipt](2026-12-13-signed-spoke.json)
lists the common finite constants, grouped by the doubled integral power
$f$. This is separate from the [four-sector check](2026-12-13-bipartite-k6.md).

## Continuation

With $s=n+\lambda$ the exponential cost on every terminating edge
is at least $\operatorname{Re}(s)-\lambda+\beta_i$ per unit log gap.
The last edge obeys the same large-gap estimate by convolution of the
two positive half-line factors. At zero each factor behaves like
$y^{D_m}$, giving a locally bounded convolution for $D_m>-1/2$ and
at worst a logarithm at equality. The only possible growth at
$\operatorname{Re}(s)=\lambda$ is controlled by assigning equal
lengths to opposite gaps $i,j$, with residual cost at least
$\beta_i+\beta_j-|c_i-c_j|>0$. Thus the joint radial integral
continues past $\operatorname{Re}s=\lambda$, locally avoiding
the terminating rational poles. Such poles are at integers, while
the physical $s$ are half-integral. This argument requires no strip
for an individual growing kernel.

For the Mellin expression a potentially divergent pair has $r+u\ge f$.
The distinct-edge bound gives $r,u<f$ and forbids contributions to
that pair from different terminating edges. This also rules out a
coincident pole in either list. The two beta upper constants multiply
a power whose integrated exponent at degree $n$ is
$n+\beta_i+a+b$, a nonintegral half-integer. A tail on either side
restores strict integrability. The exceptional terms therefore have
ordinary Mellin continuation equal to their cutoff constant, with no
resonant log term. Only finitely many degrees require continuation.
At high degree the signs are constant by the Rodrigues formula, so
monotone convergence after a common sign change applies to the tail.
The strict rim cut gives $h+2|P_\pm|-14\ge1$ at $t=1$ in dimension
thirteen, as in the four-sector check. The summed multiplicity factor
is analytic at zero, and the exceptional half-integer exponents stay
nonintegral on multiplying by its Taylor series.

## Direct elementary test of the cutoff terms

Write $h=13-f$ and $r$ even, $u$ odd. Check all
$0<r,u<f\le12$, $f$ even, $r+u\ge f$. Put $y=\sin\theta$. In the
two beta primitives the even pole gives the polynomial
$$
 H_{r,1}=2\sum_{i=0}^{r/2-1}
 \frac{(-1)^i\binom{r/2-1}i}{h+2i}\,y^{h+2i}.
$$
For the odd pole divide its derivative by the triangular system
$$
 \frac{d(y^{2j+1}\sqrt{1-y^2})}{dy}
 =\frac{(2j+1)y^{2j}-(2j+2)y^{2j+2}}{\sqrt{1-y^2}}.
$$
This gives a linear combination of the displayed primitives and
$\arcsin y$. Both endpoint lower integration constants vanish.

Now take $x=\tan\theta$ in the outer integration. Every
$\sin^p\theta\cos^q\theta\,d\theta$ becomes
$x^p(1+x^2)^{-(p+q)/2-1}dx$ with nonnegative integer binomial degree.
Even powers carry the factor $\arctan x$, odd powers stand alone.
Keep the prescribed lower cutoff in $\sin\theta$ and upper one
in $\cos\theta$. Denote the integral with just its finite endpoint
constant retained by $\operatorname{FP}$. Then
$$
 \operatorname{FP}\!\int x^{2k-1}dx
 =\frac{(-1)^k}{2|k|}\quad(k\ne0),\qquad
 \operatorname{FP}\!\int dx/x=0 .
$$
For the terms carrying the angle, integration by parts uses
$$
 \operatorname{FP}\,[x^{2k+1}\arctan x]_{0}^{\infty}
 =-(-1)^a\sum_{j=0}^a\frac1{2j+1},\qquad
 a=(|2k+1|-1)/2 .
$$
These are respectively the binomial constant of the primitive in
the two cutoff variables and the ordinary arctangent series at zero
or infinity. Polynomial division leaves
$x^{2k+1}/(1+x^2)$, reduced by adjacent sums to $k=0,-1$,
both pure logarithms of zero endpoint constant.
The comparison allows the explicit letters $\cot\theta\,d\theta$
and $\tan\theta\,d\theta$ since each has zero constant in these
cutoffs. No other unpaired letters occur.

The signed enumeration only bounds $01$ below by $26-12-11-12=-9$,
forced by the fixed vacancy. All remaining signed powers are obtained
from incidence, including their unrestricted negative values. The
strict cuts and symmetry exchange both centres as claimed. The
direct proof covers the 43 negative orbits untouched by the additional
divergence checks. I did not repeat the full graph enumeration.
