# Two common angle integrals for adjacent cores

The five lengths of the [six-loop adjacent rule](adjacent.md)
and the [five-loop adjacent rule](adjacent5.md) can be integrated
with **only two common integrals beyond genus-zero functions per
network**. The same two integrals serve all placements and all
rank powers on each fixed exterior metric. Their coefficients
are rational after the common exterior factors are removed.
All other terms are algebraic, logarithmic or dilogarithmic.
This covers thirteen six-loop sums and seven five-loop sums.

There are two steps. First the apparently higher-genus logarithms
from the algebraic part vanish. This step also eliminates the last
possible genus-one term of the [six-length triangle rule](six_lengths.md).
Next the outer coefficients of the moving angles reduce by
differentiation to just two fixed functions. We prove a spanning
result, without assuming independence of values or nonvanishing of
any physical period.

## Local cancellation at the determinant and the three arms

Use the [affine pencils](adjacent.md#affine-data) $A,C,B_i,D_i$
in $x$, so $D_i=\sum_{j\ne i}B_j$ and
$AC=B_1 B_2+B_2 B_3+B_3 B_1$. Let $t_i$ denote the three lengths
integrated first. For $0\le m_i\le6$ and $|m|=\sum m_i\le11$ the
moment with the [sharp denominator](poles.md#the-shortened-rule) is
$$
 F_m=\int_{t_i>0}
 \frac{\prod_i t_i^{m_i}\,d^3t}
 {(C+\sum_i D_i t_i+A\sum_{i<j}t_it_j)^{15/2}} .
 \tag{1}
$$
We use the following two local facts on the relation $AC=\sum_{i<j}B_iB_j$.

1. At a generic zero of one $B_i$, the moment is regular on the
   branch with $\alpha_i=\arctan(B_i/\sqrt{AC})$ zero there.
2. At a generic simple zero of $A$, with the other seven pencils
   nonzero, its expansion has **no negative integer powers**.
   Negative half-integer powers are allowed.

The precise assertions needed below concern rational Laurent
coefficients. We first prove them on open sets of real parameters
and then extend them algebraically.

For the first fact take $A$ and the other two $B_j$ positive.
Then $C,D_i$ are strictly positive even with $B_i=0$. In a complex
neighbourhood the variation of the denominator polynomial in (1)
is uniformly bounded by a fixed fraction of its positive value at
the centre. Termwise expansion is valid by the integrable bound for
these moments. Indeed comparison to the same polynomial with all
coefficients one suffices by the shifted moment calculation. This
also proves local analyticity for all strictly positive $A,C,D_i$.

For the second fact take $C,B_1,B_2>0$ and put
$B_3=(AC-B_1B_2)/(B_1+B_2)$. The $D_i$ stay strictly positive
down to $A=0$. The angle formula derived with positive $B_i$ applies
by real continuation, including through $B_3=0$ by the first fact.
All angles use the continuous real arctangent.

Here is a direct expansion at $A=0$. Put $s=15/2$, $n=|m|+3$,
$D_i t_i=r v_i$, $\sum v_i=1$, $v_i>0$, and
$G=\sum_{i<j}v_i v_j/(D_i D_j)$. The Jacobian in $r,v_1,v_2$ is
$r^2/\prod D_i$. The radial integral is
$$
 \int_0^\infty\frac{r^{n-1}\,dr}{(C+r+A G r^2)^s}
   = C^{n-s}c_+^{-n}\Phi(1-c_-/c_+),\qquad
 c_\pm=\frac{1\pm\sqrt{1-4ACG}}2,
$$
$$
 \Phi(z)=\int_0^1 t^{n-1}(1-t)^{2s-n-1}(1-zt)^{-s}\,dt.
$$
This follows by $t=c_+ r/(C+c_+r)$. Both endpoint exponents
in the last integral exceed $-1$ for $z<1$. The equation
$$
 z(1-z)\Phi''+[2s-(s+n+1)z]\Phi'-sn\Phi=0
$$
follows by integrating $-s$ times the derivative in $t$ of the
integrand times $t(1-t)/(1-zt)$. At $q=1-z$ the two solutions
are $q^\lambda\sum_{j\ge0}a_j q^j$, with $a_0=1$,
$\lambda=0,s-n$ respectively and
$$
 \frac{a_{j+1}}{a_j}
 =\frac{(j+\lambda+s)(j+\lambda+n)}
 {(j+\lambda+1)(j+\lambda+n+1-s)} .
$$
Substitution proves the recurrence. Both series converge for
$|q|<1$ by the ratio test and the leading exponents differ by a
noninteger, so they span the solutions locally.

Here $q=ACG/c_+^2$ and $s-n=9/2-|m|$. The series can be integrated
over the simplex termwise for small $A$. Indeed $G$ divided by its
value at $A=0$ is uniformly close to one by positivity of the
three terms at zero. Near vertex $i$ write $\rho=1-v_i$.
There $G$ at zero is bounded above and below by positive constants
times $\rho$. Including the weight $\prod v_i^{m_i}$ and the
simplex measure, the second series after the power of $A$ is
removed is dominated in this corner by a constant times
$$
 \rho^{\,|m|-m_i+1+9/2-|m|}\,d\rho
   =\rho^{11/2-m_i}\,d\rho .
$$
The exponent is at least $-1/2$. The first series is regular and
both analytic factors have convergent expansions uniformly for
small $A$ away from these integrable weights. This argument also
holds with $C,B_1,B_2$ varying analytically near positive values.
The result is an analytic series plus $A^{9/2-|m|}$ times an
analytic series, proving the second fact.

## Which logarithms survive

Use [integration by parts in the fourth length](adjacent.md#isolating-just-three-moving-moments).
The resulting density for a polynomial numerator is
$$
 \frac{R_*}{\sqrt C}
 +\sum_i\frac{k_i\alpha_i}{\sqrt A(x+b_i)}
 +\partial_x\sum_i\sqrt A\,r_i\alpha_i,\qquad
 B_i=B_{i1}(x+b_i).
 \tag{2}
$$
Here $R_*,r_i$ are rational and $k_i$ is independent of $x$.
At $B_i=0$ the residual angle term is regular because the angle
vanishes there. At $A=0$ each residual angle term contains only
nonnegative integer powers and half-integer powers, by the
expansion of $\arctan(B_i/\sqrt{AC})$ about its limiting signed
$\pi/2$. The derivative has zero coefficient of the simple pole
at either point, since its primitive has a convergent series in
powers or half powers with no logarithm. Thus in $R_*/\sqrt C$
the simple-pole coefficients at $A=0$ and every $B_i=0$ vanish.

These identities hold generically. Indeed the relevant Laurent
coefficients after multiplying by the local value of $\sqrt C$
are rational in the parameters and their finite jets, meaning
their derivatives to finitely many orders. Locally for the first
case we may freely vary $A,B_1,B_2,B_3$ subject to a simple zero
of the selected arm and determine $C$ by the relation. For the
second we may freely vary $A,C,B_1,B_2$ with a simple zero of $A$
and determine $B_3$. These local choices need not be affine. Apply the test to the
simple-pole coefficient of (1) **before** the integration by parts.
At $A=0$ the integer powers of the angles divided by $\sqrt A$
are rational up to $1/\sqrt C$ since their constants contribute
only half powers. At an arm zero only the corresponding angle
coefficient can have a pole among the angle terms and its Taylor
series after multiplication by the angle is likewise rational up
to $1/\sqrt C$. Thus the tests on open real sets prove the
identities also on specialization to the network pencils. Then
(2) transfers the zero coefficient to the rational remainder. They require no assumptions about positivity at
the actual complex roots.

After substituting $\sqrt C$ for $x$, a rational differential
produces a logarithm precisely through its simple-pole coefficient.
At the two points above each of the canceled roots this coefficient
vanishes, the sign being opposite on the second sheet.
Consequently the only possible nontrivial logarithms in this part
are those at $D_j=0$. At $C=0$ the substituted rational factor
has just even powers of $\sqrt C$. All algebraic endpoint terms
use at most $\sqrt{C(0)}$ besides rational functions, since they
come from integrating even rational functions with a rational
odd primitive after removing logarithms. At infinity this primitive
has no constant term. As in the [transport calculation](adjacent.md#the-alphabet-and-the-genus-bound),
the root of $C$ evaluated at a zero of $D_j$ requires just the
square root of an affine function of $y$, up to rational factors.
Together with $\sqrt{C(0)}$ this gives a rational conic.

**Triangle consequence.** In the notation of [the triangle rule](genus.md),
the pencils of (1) become $Q,Dx,Ax,Bx,Cx+D$ in order
$A,C,B_1,B_2,B_3$. At $x=-h$ the pair sums take the three nonzero
values $-B^2,-A^2,-h^2$ and $Dx=-Dh\ne0$. The argument at a
determinant zero still holds when two arm zeros coincide elsewhere.
It applies directly to the reduced angle terms in that rule. Thus
the whole shift $h$ in the integral of the algebraic part contributes
zero. In fact the factor $\pi$ times a phase multiplying the
simple-pole coefficient at $x=-h$ is the same for every power
$(x+h)^{-n}/\sqrt{Dx}$, by the binomial expansion there and the
positive-shift formula. This removes $1/\sqrt{Dh}$ from
[the six-length pole list](six_lengths.md#where-the-poles-can-occur).
The remaining pairs of affine square roots rationalize separately
by conics, so genus zero suffices for all six triangle lengths.

## Coefficients of the outer angles

Divide the pencils by the common slope of $A$ in $x$, retaining
the corresponding exterior determinant factor in (1). Use the
[grounded four-terminal calculation](../../../../notes/reviews/2026-12-13-cartan-adjacent.md#a-four-terminal-calculation)
for the vertices at the far ends of $x,y$ and the two other
terminals of the tripod. Ground the last of these. In the same
order use entries $u,w,g,l,f,h$ of the symmetric three-by-three
inverse block as there. This calculation applies unchanged to the
five-loop cases. For clarity put
$$
 a=l-w,\qquad b=l-w+g-f,\qquad c=l-f,\qquad Y=y+a .
$$
The three shifts are positive at generic data. They are potential
drops from the injecting vertex at the far end of $y$ to the far
end of $x$ for sinks at the two other terminals, then to the
ungrounded terminal for the grounded sink. Harmonic averaging
gives nonnegativity, and the exact controls below give strictness
and pairwise distinction away from a proper algebraic locus.
With $p_i^2=A(-b_i)$ one obtains
$$
 B_{11}=y+c,\qquad
 p_1^2=\frac{(y+a)(y+b)}{y+c},\qquad
 p_2^2=\frac{(b-a)(y+b)}{h-f},\qquad
 p_3^2=-\frac{(b-a)(y+a)}{f}.
 \tag{3}
$$
Here $B_{11}$ means the $x$ slope of the first arm. Both other
arm slopes $h-f,f$ are constants. These formulas follow by
substituting $x$ at $A=0$ into $-B_i/B_{i1}$.

The outer factors for the [normalized moving angles](adjacent.md#isolating-just-three-moving-moments)
$K_i=\int_0^\infty p_i\alpha_i\,dx/(\sqrt A(x+b_i))$ are
$$
 \frac{k_i}{p_i}=\operatorname{Res}_{x=-b_i}\frac{R_i\,dx}{\sqrt A}.
 \tag{4}
$$
Here $R_i/\sqrt A$ is the coefficient of the angle before (2)
and the square root at the pole is $p_i$. The equality follows
because a derivative of a meromorphic function has zero residue.
By the explicit angle formula the coefficients before reduction
use only powers of $A,B_i$ in denominators. Thus (4) has finite
poles only at zeros of $B_{i1}$ or $p_i^2$. Indeed evaluating
derivatives at $x=-B_{i0}/B_{i1}$ introduces only these
denominators. No divisions by differences of the other pencils
are needed.

For $i=2,3$ this gives a Laurent polynomial in $p_i^2$ divided by
$p_i$, with a primitive $p_i$ times a rational function of $y$.
For $i=1$ put
$$
 P=(y+a)(y+b)(y+c),\qquad S=\sqrt P,\qquad p_1=S/(y+c).
$$
The first outer coefficient is a rational function with poles
only at $-a,-b,-c$ and infinity divided by $S$. There are a
rational function $g_1$ and rational coefficients $e_0,e_1$ in
the exterior data such that
$$
 \frac{k_1}{p_1}=\partial_y(Sg_1)+\frac{e_0+e_1/Y}{S}.
 \tag{5}
$$
In fact $S\partial_y(Sg_1)=P g_1'+P'g_1/2$. At a simple root $r$
of $P$ this operator sends $(y-r)^{-n}$ to a function with the
same highest pole times $(1/2-n)P'(r)$ for $n\ge1$. Remove all
poles by descent. The polynomial $y^n$ gives leading term
$(n+3/2)y^{n+2}$, reducing the remainder to degree at most one.
Finally $2S\partial_y(S/Y)=Y-(b-a)(c-a)/Y$ proves (5).

The promised two common integrals are
$$
 \boxed{\displaystyle
 \int_0^\infty\frac{K_1}{S}\,dy,\qquad
 \int_0^\infty\frac{K_1}{Y S}\,dy .}
$$
They already have the [iterated integral representations](adjacent.md#the-alphabet-and-the-genus-bound)
of length at most three. Both converge individually. At zero the
data and $K_1$ are regular. At infinity $p_1$ is bounded by a
constant times $\sqrt y$, $A=x+y+u+l-2w$ and $b_1$ tends to a
strictly positive constant by the forest and control tests.
The angle is bounded. Splitting the $x$ integral at $y$ gives a
bound by a constant times $1+\log y$ for $K_1$.

## Elimination of the exact derivatives

Integrate every primitive multiplying $K_i$ in (4)–(5) by parts.
Each primitive is $p_i$ times a rational function of $y$.
By [the transport identity](adjacent.md#differentiating-while-fixing-the-two-roots)
the new integrands after multiplication have the forms
$$
 \text{rational}\ \frac{\alpha_i(0)}{\sqrt{A(0)}},\qquad
 \text{rational}\ \frac1q\log\frac{z+q}{z-q},\qquad
 z=\sqrt{C(0)},\qquad q^2=C(-d_j),\quad D_j(-d_j)=0 .
$$
The two factors of $p_i$ have canceled the square root by
multiplication. Each term thus uses at most two affine radicals
up to squares. The same holds for the direct boundary terms
and rational remainders above. Two such radicals generate a
rational curve. For instance take one root as the parameter
$u$, rescale the other to $v^2=u^2+d$ over the complex constants
and use $u+v$, treating proportional or constant cases directly.
Logarithms are continued on the original positive path. Partial
fractions give at most two successive logarithmic integrations
on the sphere, as in [the conic rule](genus.md#fifth-length-on-separate-rational-curves).

At $y=0$ use the [four-length formula](four_lengths.md) for $K_i$
or its continuous limiting value. At infinity each primitive
multiplying $K_i$ is an odd Laurent series in $1/\sqrt y$, so
a constant in $K_i$ cannot contribute to the constant term.
All other needed coefficients of $K_i$ follow from integrating
the transport identity termwise. They require only elementary
expansions of its logarithms and algebraic functions. In particular
no separate integral is needed to initialize an unknown constant
at infinity. Use a common cutoff in $y$ for all terms, with the
[endpoint convention](adjacent.md#the-alphabet-and-the-genus-bound)
at every collision and boundary. The original absolute convergence
and the separate convergence of the two boxed integrals ensure
cancellation of all divergences in the remaining terms.

## Exact tests of both coefficients

For the numerators $1,y$ in (1) with $m=0$, before any physical
linear combination, both directions in (5) are needed as coefficient
vectors at each of the nine controls. These integrals converge.
Indeed the constant term $C$ dominates a positive multiple of
$(1+x)(1+y)$ at the controls and all three $D_i$ are bounded below
by positive constants. Integrating the bound in $t_i$ leaves a
multiple of $((1+x)(1+y))^{-9/2}$ before the numerator.

The angle coefficient for $m=0$ is $A^{9/2}/(39 B_1^{12})$
by the [face formula](moving.md#computation). Its residue at
$x=-b_1$, with numerator $y^j$ for $j=0,1$, is
$$
 \frac{\binom{9/2}{11}}{39}
 \frac{y^j}{S(y+a)^6(y+b)^6(y+c)^5},\qquad
 \frac{\binom{9/2}{11}}{39}=\frac{21}{6815744}.
$$
The [replay](periods.py) records the two rows $(e_0,e_1)$
without this common constant. It computes each by local series,
then checks the entire rational identity at nineteen points.
After multiplying by the common degree-seventeen denominator the
difference is a polynomial of degree at most eighteen. Each of
the nine determinants is nonzero in the [receipt](periods.json).
These are controls of the reduction only. The replay also checks
the radial differential equation and both exponents, including
all 259 corner bounds.

~~~sh
python3 -B periods.py | cmp - periods.json
~~~
