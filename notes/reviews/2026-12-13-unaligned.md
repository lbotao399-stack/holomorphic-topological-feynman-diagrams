# Independent angular and period audit for graphs 286–288

[Calculation](../../explore/five-d-cs-costello/order-six/unaligned/README.md) · [Replay](2026-12-13-unaligned.py) · [Receipt](2026-12-13-unaligned.json)

All **640** unaligned prism integrals and all **22** columns of their
source and original detector calculation agree. The test starts from
the nine-index periods and coefficients in the
[two-arm reduction](../../explore/five-d-cs-costello/order-six/six-core/two.md).
It uses the list of divergence choices, with none of the production
Python modules imported. It independently evaluates all 14,209
terminal periods, including the mixed rim, and gives an explicit
rational proof of the length-four period identity.

~~~sh
python -B notes/reviews/2026-12-13-unaligned.py | cmp - notes/reviews/2026-12-13-unaligned.json
~~~

## Incidence, integration by parts and normalization

For the indicated prism the internal and external faces meeting
each of its nine edges yield the displayed dual exponents. With
$q=13/2$, three Gaussian integrations in the dual graph produce
a grounded minor to power $-q$. The fourth scale integral at
unit distance has exponent $26-3q=q$ and gives $\Gamma(q)$.
The distance coefficient is the spanning-tree determinant divided
by the grounded minor, so the minor cancels. Thus to get the
original integral the fixed-position answer is multiplied by
$\prod_e\Gamma(\alpha_e)/\Gamma(q)$ where $\alpha_e$ are the
nine ordinary powers. Two are strictly half-integral. This multiplier
and the position period each supply $\sqrt\pi$, and the two arm
integrations supply a further $\pi^2$.

The script drops the infinite vertex before taking twice the
divergence at $x$ of $(x-y)$ times the product. With doubled
powers $p$, this gives the diagonal
$26-2p_{xy}-\sum_{i\ne x,y,\infty}p_{xi}$ and the differences
$$
 p_{xi}\frac{|y-i|^2-|x-y|^2}{|x-i|^2}.
$$
Only after expanding these terms does the script restore the
infinite edges by the incidence sums. All pivots are nonzero.
Their 8,305 equations are acyclic. The base even when its
coefficient vanishes and each nontrivial shift pass the strict
pair and triangle cuts. The four-point cut is the complementary
pair cut since each full vertex sum is 26. Nested collisions
therefore have strictly positive radial exponents. For fixed
distinct other points the derivative boundary at $i\ne y$ is
bounded by a constant times $\rho^{12-p_{xi}}$, and every
differentiated nonzero power obeys $p_{xi}+2<13$ by its shift.
At $y$ the extra vanishing factor gives $\rho^{13-p_{xy}}$.
The infinity boundary decays as $R^{p_{x\infty}-13}$.
These facts justify the divergence identity before the other
absolutely convergent integrations.

## A second angular calculation for all odd rims

The three-valent vertex rule is the normalized two-distance
convolution after putting one neighbour at infinity. In a
four-neighbour reflection the Mellin constraints exchange the two
opposite edge variables, or equivalently the projective
Schwinger ratio of the two pairs is inverted. Both calculations
give the product of new incident gamma factors divided by the
old ones. The program uses the complementary pair on the
$XY=0$ boundary, and chooses the rim, hub and infinity anew from
the powers. The odd-rim gauges pass every proper radial cut.
Negative odd powers have the same terminating harmonic transform
by continuation, with their gamma factors computed by recurrence.

Here is a check avoiding partial fractions of the individual
radial factors. In the notation of the
[odd-rim calculation](../../explore/five-d-cs-costello/order-six/unaligned/mzero.md),
let $x$ run over the radial nodes **after** division by two.
Let $P(z)=\prod_x(z-x)$, with $m$ roots counted with multiplicity.
At $s=n+11/2$ the radial residue sum is the sum at the roots
of $P$ of the residues of
$$
 \frac{dz}{P(z)(-1)^mP(z-s)} .
$$
For generic $s$ invert $(-1)^mP(z-s)$ modulo $P(z)$ and take
the coefficient of $z^{m-1}$ in its remainder. Indeed the
inverse divided by $P$ has exactly the required principal parts.
The coefficient at infinity is the sum of the residues. This
handles coincident nodes directly.

After multiplication by the dimension polynomial
$2s\prod_{j=1,3,5,7,9}(s^2-j^2/4)/11!$, the result is even.
Exchanging the two root sets exchanges residue sums of opposite
sign and the dimension polynomial is odd. The pole at a difference
$x-y$ has order at most the two multiplicities added minus one,
by the local derivative rule for a residue, reduced by one at a
dimension zero. There is no polynomial part. Before multiplying
by the dimension, a contour of size $|s|/2$ separating the two
sets bounds the residue sum by a constant times $|s|^{1-2m}$,
and $m\ge7$. We recover the coefficients in this finite even
partial fraction space from exact values at positive integers
starting at ten, checking nonsingularity and two more values.

A pole $j/2$ starts its harmonic sum at $(11-j)/2$.
The script adds the signed finite shifts to the integer or
half-integer base series. Odd tails cancel in reflected pairs
on each lattice. For order $k$ even the two bases contribute
$\zeta(k)$ or $(2^k-1)\zeta(k)$. Including all gamma factors,
the 5,641 triangle, 1,812 separated and 2,603 reflected rows
give precisely the three archived hashes. There are 960 distinct
node sets in these gauges after translation and reflection.

## The mixed rim

I checked the [one integral rim proof](../../explore/five-d-cs-costello/order-six/unaligned/one.md)
including the strip and normalization. At harmonic degree $n$,
the Gaussian mean of the solid harmonic gives the $n$th power
of the share attached to the unit point. The radial angular
transform for a rim power $\beta$ and exponential tilt $w$ is
therefore
$$
 \frac{\Gamma(q)\Gamma(q-\beta)}{2\Gamma(\beta)}
 \prod_{\pm}
 \frac{\Gamma((n+\beta\pm w)/2)}
      {\Gamma((n+2q-\beta\pm w)/2)}.
$$
It first holds in the absolute strip $|\Re w|<\beta$.
Orthogonality removes the first $n$ lower Taylor orders at
large radial separation and extends the strip to
$|\Re w|<n+\beta$. At zero gap the worst mixed power has
only a logarithmic singularity after angular integration.
The spherical kernels have nonnegative eigenvalues by their
exponential representation. Thus the harmonic sum can be made
on grouped positive terms. The three radial measures and the
four transforms contribute $8\Gamma(q)/16$, and the change
from $w$ to $(s-w)/2$ gives the missing factor two.
For the last rim edge with doubled power $f$, set $h=13-f$.
Each inverse beta transform removes one $\Gamma(h/2)$.
The two reflection ratios at $x,m$ cancel their corresponding
rim ratios, leaving the scale used in the replay.

The script generates both pole lists by separate clockwise and
counterclockwise radial differences. It verifies the common
strip and $h+|P_+|+|P_-|>13$, the latter ensuring convergence
against $(1+t)/(1-t)^{12}$ at $t=1$. The absolute small-$t$
condition is exactly the strict strip inequality. It interpolates
the rational polar coefficients at off-pole points by solving a
linear system. Multiplying by the common denominator proves the
identity by degree. After $t=\cos^2\theta$ the outer density has
the factor $2(1+\cos^2\theta)\cos^{12-h-r-u}\theta/\sin^{23}\theta$
for doubled shifts $r,u$. This agrees with direct summation
of the trace-free harmonic dimensions.

For an independent reduction of all 2,699 beta products, put
$v=\cos\theta$. For forms with denominator $\sin^a\theta$ solve
a Laurent polynomial linear system in the basis of exact terms
$$
 d(\sin^{1-a}\theta\,v^j)
 =\frac{-j v^{j-1}+(j+1-a)v^{j+1}}{\sin^a\theta}\,d\theta
$$
and the simple letters $x,c$ for even $a$, or $s,l,t$ for odd
$a$, as named in the mixed proof. Remove the constant primitive
dependency for odd $a$. For the inner integral $a=0$ since $h-1$
is even. A second-order pole integrates the inner answer against
$2\tan\theta$. For the outer integral, integration by parts removes
one letter each time. The lower constant is taken in
$u=\tan(\theta/2)$ by the binomial theorem applied to
$$
 \sin^{-A}\theta\,v^i
 =2^{-A}u^{-A}(1+u^2)^{A-i}(1-u^2)^i .
$$
This is a different endpoint coordinate. The constant of the
whole convergent sum is unchanged. No change of individual
divergent finite parts is assumed. At the upper endpoint
the primitive terms have $i\ge0$, and powers with $i>0$ kill
the logarithms. The calculation matches all five rational
coefficients on **each** of the 4,153 mixed rows.

## Explicit constant identity and interval check

The first three nonconstant words use respectively the area
$\pi^2/8$, the Fermi integral
$-2\int_0^\infty v/(1+e^{2v})\,dv=-\pi^2/24$ and
$7\zeta(3)/16-(\pi^2\log(2)/8-7\zeta(3)/16)+7\zeta(3)/16$.
The last is the combination of $lcc,lxx,xtx$ obtained by
integrating $\log\sin\theta$ and its reflection.

For the last period the replay independently enumerates both
products by choosing positions in a shuffle and choosing two
increasing subsets with prescribed union in a series merge.
It subtracts the series merge from the shuffle. For a single
leading divergent letter the two cutoffs agree after subtracting
the corresponding logarithm times the convergent factor. Indeed
the common remainder is the absolutely summable series of
cutoff errors divided by the leading index. The Abel version has
the same limit by dominated convergence. Taking imaginary parts
gives 456 rows in 182 columns. The [receipt](2026-12-13-unaligned.json)
lists **128 rational row multipliers** in zero-based order of
the replay. Their sum against the original rows is checked
coordinate by coordinate to give the target
$$
 3K-6J(sssx)-2J(xx)J(sx)=0
$$
after division by $-\mathrm i$ in the fourth-root alphabet.
In particular $J(s^{j-1}x)=2\beta(j)$ gives
$K=4\beta(4)+\pi^2\beta(2)/6$. No numerical relation is used
to certify this reduction.

For an independent numerical enclosure split the angular interval
at $u=1/2$. Reflection of the upper part gives $u=1/3$.
The coefficients of each kernel times $u$ are bounded by four.
A word of length $j$ has coefficients bounded by $4^j$ by induction,
since one integration divides by the new degree and the innermost
letter is regular. Truncating at degree 196 costs at most
$4^j2^{-196}$ at either endpoint. The bound used for all thirty
products together is $30\cdot4\cdot4^4\,2^{-196}$.
Independently the alternating beta and eta series use 192 Euler
differences. Each difference lies between zero and one by writing
the reciprocal power as the moment of a positive measure of
mass one. The tail is at most $2^{-192}$. Machin's arctangent
formula and twice the series for the inverse hyperbolic tangent
at $1/3$ enclose $\pi$ and $\log 2$ with smaller errors.
The script allows $100\cdot2^{-192}$ per final constant and checks
containment of the beta interval inside the angular interval.
Both give
$$
 \lfloor10^{48}K\rfloor=5462481216887406375320255581095582681248891250064 .
$$

## Assessment

The original detector coefficients at $N^0,N^2,N^4,N^6$ have
signs $-,-,-,0$. The shifted increment at $N^2,N^4,N^6$ has
signs $-,-,0$. The latter comparison uses the previously derived
paired weights. All 640 period values are positive. The scalar and
geometric coefficient matrices have rational rank four. This is
a rank in the displayed period coordinates, without an independence
assertion on the numbers.

I recommend accepting the full exact evaluation of this three-graph
family, including its signed source increment. The earlier geometric
reduction and detector definitions are inputs to this audit. The
other two-arm base, the remaining paired labels and the complete
sixth-order sum still require separate work.
