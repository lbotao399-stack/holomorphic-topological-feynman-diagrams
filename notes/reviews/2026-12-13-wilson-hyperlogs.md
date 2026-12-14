# Independent audit of direct Wilson exchanges at arbitrary angle

I checked the [hyperlogarithm proof](../../explore/circuit-general/rational-pole-closure/wilson/hyperlogs/README.md)
and replayed its receipt. The [independent verifier](2026-12-13-wilson-hyperlogs.py)
uses just integer and rational arithmetic. Its [output](2026-12-13-wilson-hyperlogs.json)
covers both endpoints, mixed-scale limits, collisions and a recurrence for the quadrant integral proved below.

## Absolute cutoffs and the derivative in (6)

The integration order puts the earliest letter first. At a common face of
two adjacent letters $a,b$, variation with respect to the letters gives
$(db-da)/((t-a)(t-b))$. Partial fractions give
$d\log(b-a)((t-b)^{-1}-(t-a)^{-1})$. If $a=b$ throughout,
the numerator vanishes before division. The endpoints have the same rule,
since the finite upper cutoff has the velocity of its endpoint. A letter
tracking that endpoint has constant distance from its cutoff. At infinity
the remaining end variation decays at least as an inverse cutoff times powers
of its logarithm. Using a fixed interior split justifies these estimates
separately at both ends and differentiation of the finite coefficients.

For a second check scale every finite letter and the finite endpoint by
a positive factor. The derivative in its logarithm is deletion of an
initial zero with sign $+$ and of a terminal endpoint with sign $-$.
At infinity **any** terminal letter is deleted with sign $-$.
This follows by returning to the original path and differentiating
the scaled cutoffs. In (6) the contributions from a run of equal
letters telescope, leaving exactly these terms. The script compares
174,760 such formal word identities. For example
$$
 I_b(b)=-\log b,\qquad I_b(0,b)=\frac{\pi^2}6-\log^2 b .
$$
The second formula follows from integrating $\log t/(t-b)$, using
$\int_0^1\log x/(x-1)\,dx=\pi^2/6$.
Rational factors with poles require the whole expansion through the pole order.
Applying shuffle directly to just the words at a common cutoff is legitimate
because those expansions have no negative powers.

## Independence of the two-scale split in (7)

Split at $R=\lambda Z^{-\alpha}$ with arbitrary $\lambda>0$ and
$0<\alpha<1$. Before the split the cost of one large letter is bounded
by a constant times $ZR$. After rescaling $t'=Zt$, the integrated error
of replacing a bounded letter by zero is bounded by a constant times
$1/R$, and replacing a large letter by its limit costs at most a constant
times $Z^2$. Other ordered integrations give at most powers of
$1+|\log Z|$. To include external endpoint cutoffs, take the first
segment up to one separately, and invert the last scaled segment above one.
On those compact intervals changed kernels have integrably small regular
parts with unchanged singular residues. Iterating the logarithmic integral
bound there gives the same estimates for the finite coefficients.

Write $H=\log R$, $L=\log Z$. A terminal run of $j$ letters on the
early path gives $H^j/j!$ times the regularized shorter word at infinity,
since every differential has leading term $dt/t$ there.
On the rescaled path an initial run of $k$ originally bounded letters
gives $(-H-L)^k/k!$ by the lower cutoff. The final upper cutoff is
$Z/\epsilon$, so a terminal run of $t$ arbitrary letters contributes
$L^t/t!$ to its finite part in $\epsilon$. These statements also follow
by integrating the corresponding end derivative one letter at a time.
For a fixed earlier constant word, a fixed later constant word, and
$m$ bounded letters between them, sum over all positions of the split:
$$
 \sum_{j=0}^m \frac{H^j(-H-L)^{m-j}}{j!(m-j)!}=\frac{(-L)^m}{m!}.
$$
This removes all dependence on $\lambda,\alpha$. Only $m=t=0$ survives
the constant in $L$. Hence the two remaining constant words are exactly
the factors in (7), with the prefix bounded and each bounded suffix letter
replaced by zero. The script expands the ordered splits for all 1,023
bounded/large patterns of lengths zero to nine and checks 28,779 coefficients
indexed by the retained subwords and terminal runs.

A weight-two check using positive $A,B$ is
$$
 I_\infty(-A,-B)=\tfrac12\log^2 A+\operatorname{Li}_2(1-B/A).
$$
Indeed change variables to $1+t/A$ in the outer integration and expand
the rational kernel for $|1-B/A|<1$, then continue on $B/A>0$.
Sending $A$ to $A/Z$ gives constant
$\tfrac12\log^2 A+\pi^2/6$. Sending $B$ to $B/Z$ gives
$\log A\log B-\tfrac12\log^2 B-\pi^2/6$ by dilogarithm inversion.
The extra product in the latter case comes from the second admissible split.

## One doubling per elimination

The common positive cell has distinct absolute magnitudes. The identity
$L(A)-L(B)=(A-B)(1+1/(AB))$ in (4) rules out interior collisions
at distinct coordinates since both magnitudes exceed one. For fixed $Z$,
all second-line denominators and the extra factors from angular derivatives
have only the conjugate poles of (3). Partial fractions and (6) therefore
start the first-line computation with moving exponents bounded by two,
fixed exponents by one.

Suppose the current bounds are $M$ and $M-1$. Keep the primitive and
endpoint denominators as **differences of the current list** until the
next variable. Formula (6) on an endpoint word takes differences of this
very list, including its endpoint. Recursing on a deleted word only
takes further pairs from the same list. There is no extra difference
operation on the roots newly obtained in this step. Distinct moving
coordinates give an even exponent bounded by $2M$. Fixed against
moving gives at most $2M-1$. Opposite powers of the same coordinate
give fixed fourth-root phases with exponents at most $M$. These cases
are checked for $M=2,4,\ldots,128$. A rescaled constant at zero or a
last endpoint at one uses the current moving list directly. Starting
at $M=2$ and passing to at most $n-1$ further variables gives $2^n$.
Coincident phases must be identified before partial fractions.

Rescaling a finite endpoint to one drops every constant term of a word
with any rescaled letter tending to infinity. Its differential on that
interval vanishes at least linearly in the endpoint, against at most
powers of logarithms. Other surviving words retain their length.
The integrals at infinity split and invert at one without increasing
length. Formula (6) replaces one letter at a time, and each of the $2n$
actual integrations adds at most one. The angular derivatives have
arbitrary polynomial degree but introduce no further factors in the
denominator alphabet. The positive density bound from (2) applies
locally at every interior angle to each fixed derivative order.

## A rational primitive for the quadrant check at every order

Use Section 5's $w,\xi,\Lambda,P$, writing $P_m$ for its primitive and
$U_m$ for the displayed rational sum including its minus sign. Thus the
integrated density in $dw$, divided by $i\xi$, has coefficient
$F_m=P_m'\Lambda+U_m$. After integration by parts the rational
remainder is $R_m=U_m-P_m\Lambda'$.

Use positive magnitudes $X,Y$ in the quadrant, and write
$D=1+X^2+Y^2-2\xi cXY$. Then
$$
 \partial_X(XD^{-m-1})+\partial_Y(YD^{-m-1})
  =2((m+1)D^{-m-2}-mD^{-m-1}).
$$
The $Y$ boundary term vanishes at both ends. With
$X=(1-w)/(2s\sqrt w)$ the positive density uses $-dX/dw$.
After integrating over $Y$ the identity becomes
$$
 F_{m+1}-F_m=(B_m F_m)',\qquad
 B_m=\frac{X}{2m\,dX/dw}=-\frac{w(1-w)}{m(1+w)}.
$$
Differentiation of $P_m'$ in Section 5 and $P_m(0)=0$ give
$P_{m+1}-P_m=B_m P_m'$. Subtraction now gives
$$
 R_{m+1}-R_m=(B_m U_m)'.
$$
Both end values of the primitive vanish since $U_m$ is bounded there.
For $m=1$, $P_1=w/(2(1+w))$, and writing
$(1-\eta)/(w-\eta)=1+(1-w)/(w-\eta)$ gives $R_1=-\Lambda'/4$.
Consequently every order has the same simple poles and the same integral
of the remainder. Restoring $i\xi$ gives the full quadrant
$\pi/4+\xi(\pi-2\theta)/4$. At $\eta=-1$ the paired rational terms
cancel directly.

For an independent coefficient check let $x=w/(1+w)$,
$f=x(1-x)$ and $a=(1+w)(1-\eta)/(w-\eta)$. The first pole's part
of $U_m\,dw$ becomes $-m f^{m-1} S_m(a)\,dx/4$ with
$$
 S_m(a)=\sum_{d=1}^m\binom{2m-d}{m-d}\frac{a^d}d .
$$
The other pole is subtracted after $\eta\mapsto\eta^{-1}$.
Using $(1-2x) da/dx=-a(a-2)$ in the primitive recurrence reduces it to
$$
 (m+1)S_{m+1}=(4m+2)S_m+a(a-2)S'_m+\binom{2m}m a .
$$
A pole-independent constant cancels in the subtraction. The displayed
identity follows coefficientwise by factorial cancellation. The script
checks all 4,752 nonconstant coefficients through $m=96$.

## Scope

The new all-order result gives a finite explicit alphabet and weight
bound for every individual direct-exchange chamber with arbitrary jets.
It includes the previously unrestricted odd angular derivatives at a
right angle. It does not evaluate the individual interacting bulk-vertex
chambers or general defects. The finite scalar span and the total
homogeneous crossing were established separately.
