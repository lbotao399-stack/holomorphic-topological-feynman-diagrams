# A finite equation for the whole displacement dependence

For each connected admissible bulk graph and each assignment of
balanced sources, the full [reduced kernel](../../../code/htk/CONVENTIONS.md#2-reduced-kernel)
as an entire function on any complex displacement line through
the origin has a finite linear differential equation with explicit
initial data. All source and displacement directions can instead
be **indeterminates**, giving one rational recurrence for all
homogeneous pieces and hence for every labelled word. A second
equation, for the coefficients with a rising factorial attached,
has order at most the normalized cotree volume of the graph.
The initial data require only finitely many derivatives at zero
displacement, all evaluated by [one initialized system](initial.md).
This supplies a finite differential description even on primitive
graphs with no period simplification known. Its size can be very
large.

## 1. Scope and normalization

Use the columns $u_i=(1,v_i)$ of [the initialized equation](initial.md#1-all-the-data-of-the-equation).
Here $E$ is the number of edges, $n$ the number of loops, $H$ the
holomorphic dimension and $T$ the number of real directions.
For positive loop order $E=(H+T)n+1$. Use the last resistance
one, $F=\sum_i R^{v_i}$, and let $f_{ie}$ be the current of tree
$i$ on edge $e$ in its original orientation. For displacement $sZ$
put
$$
             b_i=-\sum_e f_{ie}\cdot Z_e,\qquad
             P=\sum_i b_i R^{v_i}.
$$
By the [tree formula](../twistor-wheel-periods/README.md#original-current-jacobian)
the inserted exponential is $\exp(sP/F)$.
An initial finite list of current factors or their polynomial
combinations is permitted too.

The density before the exponential, in logarithmic measure, is
a finite sum
$$
              \sum_a d_a R^a F^{-q}.                               \tag{1}
$$
Take $T=0$ or $T=1$ with $n$ even in the latter case. The
[bare holomorphic expansion](initial.md#5-source-moments-at-arbitrary-loop-order)
for $T=0$ has $q=E$ before extra factors. For $T=1$ take
$$
               q=H+\tfrac12+nH+n/2
$$
before extra factors. Indeed all $nH$ linear current slots
have denominator $F$, and there are $n/2$ inverse cycle
metrics in the Pfaffian. The prefactor is $F^{-H-1/2}$. Each
extra current adds one to $q$, and one can make $q$ uniform for
a polynomial by multiplying by extra copies of $F$. All powers
$a$ are integral. Use the [absolute bound](../bulk-fourier/README.md#absolute-convergence-at-every-corner)
for $T=1$ with zero real momentum. After collecting equal
monomials, **every** point $(q,a)$ with $d_a\ne0$ is interior
by the [signed convergence criterion](README.md#1-convergence-and-a-fixed-congruence-class).
For formal sources this follows by specializing to generic
rational values. A lower-dimensional cone therefore gives zero.

Higher $T$, or odd $n$ at $T=1$, give zero by the
[Pfaffian result](../../taxonomy/one-loop/REPORT.md).
The same local limit applies to arbitrary fixed real Fourier
momenta. Indeed the uniform bound on the exponential below
preserves the proof with [marked heat times](../bulk-fourier/README.md).
This statement concerns the local limit. It does not assign
these values to an integral at finite heat cutoff.
For a tree with $E=1$ the current is fixed by the source,
so one just multiplies by its exponential.

## 2. Recurrence including all orders

Let $\mathcal K(s)$ be the kernel, given by (1) times the
exponential and integrated in the stated logarithmic measure.
Since $|P/F|\le\max_i |b_i|$, this is entire in $s$, locally
uniformly also in the external data. Write $\theta=s\partial_s$
and $(q)_m=\prod_{i=0}^{m-1}(q+i)$. Near zero the function
$$
  J(s)=\sum_m (q)_m [s^m]\mathcal K(s)\,s^m
     =\int\frac{\sum_a d_a R^a}{(F-sP)^q}
                       \prod_{j=1}^{E-1}\frac{dR_j}{R_j}             \tag{2}
$$
is analytic by the binomial series and the same bound. There is
a computable nonzero operator
$$
             \sum_{k=0}^B s^k Q_k(\theta),\qquad Q_0\ne0,\qquad
             \deg Q_k\le V,                                          \tag{3}
$$
annihilating $J$, with $V$ the normalized volume. The
coefficients are rational in the external data or lie in their
field of definition after specialization.

To construct it, deform $F-sP$ by replacing every coefficient
$1-sb_j$ by $z^{w_j}(1-sb_j)$ using the simplicial heights of
the [initialization proof](initial.md). Take the span over
rational functions of $z,s$ and the external data of all such
deformed integrals with numerator $R^a$ and pole $q$ in the
fixed translate, restricting to interior points. This span
has dimension at most $V$. Indeed in the first lowering rule
of (1) there, each shifted term acquires a factor $1-sb_j$.
At $s=0$ all the finite systems needed for lowering are
nonsingular over the rational function field in $z$.
This follows by the scaled triangular argument, with nonzero
diagonal after scaling. Hence the original unscaled systems
are nonsingular over the joint rational function field too.
They give rational rows with $V$ entries. Differentiation in
$s$ preserves this span, since it raises the pole by one
and inserts a linear combination of the same columns. Compute
a dependence of the rows for the deformed (2) and its first
$V$ Euler derivatives.

Clear all denominators in that dependence and divide out the
largest common power of $z-1$ **before** setting $z=1$. At least
one polynomial coefficient survives. Each differentiated integral
itself is analytic in $(s,z)$ near $(0,1)$ by uniform comparison
with a fixed fraction of $F$. The resulting dependence holds
there by analytic continuation, even when the original lowering
matrices lose rank. Group powers of $s$ and cancel a common
power to obtain (3). This argument works with any fixed
specialization from the start, including those where an operator
computed for indeterminates specializes identically to zero.

Thus the coefficients $b(m)=(q)_m[s^m]\mathcal K(s)$ satisfy
$$
 Q_0(m)b(m)=-\sum_{1\le k\le\min(B,m)}Q_k(m-k)b(m-k).                 \tag{4}
$$
Only the nonnegative integer roots of $Q_0$ need initial data,
at most $V$ orders, necessarily including zero if $J(0)\ne0$. To find them for indeterminate
sources, take the greatest common divisor in $m$ of the
coefficients of $Q_0(m)$ in those indeterminates after clearing
denominators. Determine the needed $b(m)$ by expanding the
finite product $(\sum d_a R^a)P^m$ with pole $q+m$ and
multiplying the resulting initialized values by $(q)_m/m!$.
Every new point is interior and belongs to the original
translate. For symbolic inputs apply (4) in the rational
function field. The results extend polynomially by the
defining integral. Polarization extracts any desired current
list with its displacement signs and factorials.

An ordinary equation for the original kernel follows too:
$$
 \boxed{\displaystyle
        \sum_{k=0}^B s^k Q_k(\theta)
          \prod_{i=1}^{B-k}(\theta+q-i)\,\mathcal K(s)=0 .}         \tag{5}
$$
Indeed the coefficient at $m$ is (4), with all terms moved
to the left and multiplied by $\Gamma(q)/\Gamma(q+m-B)$.
The reciprocal gamma at a pole gives zero, by the polynomial
product identity. Use (4) to avoid introducing any extra
initial orders at such zeros. The convergent Taylor expansion
then gives the value at $s=1$ for every $Z$, including at
singularities of the scalar equation. For an absolute error
bound after order $M$ multiply
$$
 e^{\max |b_i|}\frac{(\max |b_i|)^{M+1}}{(M+1)!}
$$
by the sum of the initialized scalar values in (1) weighted
by $|d_a|$. This follows directly from the exponential tail.

The upper bound $V$ concerns (3) and the **number** of required
orders. There is no claim that their maximum is less than $V$,
or that the order of (5) is bounded by $V$. Neither the graph
reduction nor these equations require a classification of the
constants at the other end of the initializing path.

## 3. A closed nonzero displacement on every two-loop split with a direct edge

As a test at $T=1$, take the theta with chain lengths
$H+1,H+1,1$ and the [original chain orientation](../../../code/htk/CONVENTIONS.md#3-relation-to-the-source-notes).
These lengths are forced for an admissible two-loop theta with
a direct edge and positive $H$, since each simple cycle has length
at least $H+2$. Let the source at the first common vertex be
$\Lambda$, and the internal sources along the two long paths be
$A_j,B_j$ in order. The opposite vertex balances them. Put a
displacement $sZ$ only on the direct edge. Define the numbers
$$
    c=Z\cdot\Lambda,\qquad
    a_i=Z\cdot\sum_{j=1}^i A_j,\qquad
    b_i=Z\cdot\sum_{j=1}^i B_j\qquad(0\le i\le H).
$$
For a function of two variables $u,v$ let $[a]_u[b]_v$ denote
successive divided differences at these lists of nodes. At distinct
$a_i$ this operation in $u$ sums the values at $a_i$ divided by
$\prod_{j\ne i}(a_i-a_j)$, and similarly for $v$. Use continuous
extension at any repeated nodes.

For $h\ge0$ define entire functions
$$
 F_0(z)=\frac{\sqrt\pi\,\operatorname{erf}(\sqrt z)}{2\sqrt z},
 \qquad (1-2h)F_h(z)=e^{-z}+2zF_{h-1}(z)\quad(h>0).
$$
Here $\operatorname{erf}$ is the ordinary error function and
$F_0(0)=1$. With $\mathcal K(0)$ given by the signed zero-displacement
[theta formula](../../../code/htk/CONVENTIONS.md#3-relation-to-the-source-notes),
$$
 \boxed{\displaystyle
 \mathcal K(s)=\mathcal K(0)(H!)^2(2H+1)s^{-2H}
                 [a]_u[b]_v F_H\big(s(c+u+v)\big).}                 \tag{6}
$$
The apparent singularity at zero is removable. In particular for
$H=1$, writing $a=a_1,b=b_1$,
$$
 [s^m]\mathcal K(s)=
  -\frac{\pi A_1 B_1(-1)^m}{(2m+3)(m+2)!}
 \frac{(c+a+b)^{m+2}-(c+a)^{m+2}-(c+b)^{m+2}+c^{m+2}}{ab}.
$$

To verify (6), denote by $w_A,w_B,w_C$ the normalized conductances
of the two long paths and the direct edge. The path length
fractions $x_i,y_i$ run over independent simplices with $H+1$
entries indexed from zero. The direct current contracted with
$Z$ is
$$
               w_C\left(c+\sum_i a_i x_i+\sum_i b_i y_i\right).
$$
This follows from conservation at each internal source and the
common voltage. The density in the long path fractions is constant.
Indeed the metric is independent of them, the real Pfaffian
takes both conductance slots, and the $2H$ remaining differential
slots all use the internal sources. In coordinates of the
[theta rule](../../../code/htk/CONVENTIONS.md#3-relation-to-the-source-notes)
the conductance density has powers $(-1/2,-1/2,H-1/2)$.
Consequently, after factoring out the zero-displacement integral,
the two simplex measures have mass one and $w_C$ has density
$(H+1/2)w_C^{H-1/2}$. The factorization is valid also at zero
internal determinant because the same determinant multiplies
the full density.

In particular with $A,B$ the matrices of internal source
columns,
$$
 \mathcal K(0)=\frac{(-1)^{H(H+1)/2}\pi\det A\det B}{(2H+1)(H!)^2}.
$$
To see the sign at all $H$, take the fundamental cycles given
by each long path minus the direct edge, with chords the two
last long-path segments. Moving the chords last has sign
$(-1)^H$ and the remaining incidence determinant equals one
by expanding at the direct edge. Passing to the positive cycle
basis thus gives factor $(-1)^{H(H+1)}=1$. Set the direct
resistance to one. In variables of the two long totals followed
by the downstream tail fractions in path order the chart has
sign $(-1)^H$, from moving the second total past $H$ fractions.
The real two-form after removing its square root gives
$dR_A\wedge dR_B/(2U)$, with $U=R_A R_B+R_A+R_B$.
Moving the interleaved holomorphic rows into path blocks gives
$(-1)^{H(H-1)/2}$ and the two determinants, times
$(R_A R_B)^H$. Thus the integral in the totals is that
of $(R_A R_B)^H U^{-H-3/2}$, equal to $2\pi/(2H+1)$ by the
conductance substitution. Each path simplex has volume $1/H!$.

The $m$-th moment in the two simplex measures is
$$
          (H!)^2\frac{m!}{(m+2H)!}
                      [a]_u[b]_v (c+u+v)^{m+2H}.
$$
For example expand the power and apply the simplex moments of
$x^\alpha$, namely $H!\prod_i \alpha_i!/(H+|\alpha|)!$.
The divided difference of $u^{H+j}$ is the sum of all
monomials of degree $j$ in the nodes, by partial fractions in
$\prod_i(1-a_i z)^{-1}$. Lower powers give zero. These facts
prove the displayed moment. The remaining $w_C$ moment is
$(2H+1)/(2m+2H+1)$. Now
$$
 F_H(z)=\sum_{k\ge0}\frac{(-z)^k}{k!(2k-2H+1)}
$$
by the recurrence, starting with the error function series.
The divided differences kill every $k<2H$ and the subsequent
coefficients agree exactly, proving (6).

### The two minimal orders need not agree

Suppose $a_i$ are pairwise distinct, as are $b_j$, all
$(H+1)^2$ numbers $d_{ij}=c+a_i+b_j$ are distinct and nonzero,
and $\mathcal K(0)\ne0$. These are open conditions, attainable
by taking the internal vectors to be bases with generic prescribed
contractions against $Z$. In (2) take $q=H+3/2$. This pole
suffices in the original coordinates: in the chart with direct
resistance one the determinant of the two-cycle metric is
$U=R_A R_B+R_A+R_B$ for long path totals $R_A,R_B$. The
real two-form contributes the rational factor $1/(2U)$,
besides sign and the square root, as follows by multiplying
the two diagonal variations of the metric. The holomorphic
differentials all enter the path fractions and give a constant
in those variables times $(R_A R_B)^H$, exactly cancelled by
the ordinary split Jacobian. The remaining holomorphic pole is
$H$. Thus in the chart the density is a constant times $U^{-q}$.

The minimal order of (3) is $(H+1)^2$ and the minimal order
for $\mathcal K$ itself is $(H+1)^2+1$. Orders are over rational
functions in $s$ with complex coefficients. The normalized volume
here is $\binom{2H+2}{H+1}-1$. Indeed a cotree uses two different
paths, so in the shortened coordinates dropping the direct
edge, each path has nonnegative entries with totals $x,y\le1$
and $x+y\ge1$. Conversely choose the path pair with probabilities
$x+y-1,1-y,1-x$ in order $AB,AC,BC$ and select an edge in
each involved path according to its own normalized entries.
This realizes each point of the stated polytope. Its volume is
that of the product of two unit simplices of dimension $H+1$
less one unit simplex of dimension $2H+2$.

For the first order statement the binomial coefficients give
$$
 J(s)=\mathcal K(0)
       \frac{(H!)^2 s^{-2H}}{(1/2-H)_{2H}}
       [a]_u[b]_v\big(1+s(c+u+v)\big)^{H-1/2}.                      \tag{7}
$$
Each summand spans a differential space of dimension one.
Conversely continuation around one branch point and subtraction
isolates the corresponding summand, which therefore solves
any rational equation annihilating $J$. These functions are
independent by the same sign changes. This proves minimality.

For (6) multiply by $s^{2H}$ and divide by the nonzero common
factor. The resulting function $Y$ obeys
$$
             (2\theta-2H+1)Y=[a]_u[b]_v e^{-s(c+u+v)} .
$$
Its derivative space over rational functions contains all
exponentials $e^{-s d_{ij}}$ by Vandermonde inversion, and is
spanned by these and $Y$. The exponentials are independent
over rational functions, by ordering their real growth rates
along a generic ray. If $Y$ belonged to their span, each
coefficient $R$ would satisfy
$(2\theta-2H+1-2sd_{ij})R=\text{nonzero constant}$.
A pole away from zero is impossible by the derivative term,
and one at zero is impossible since $H-1/2$ is not integral.
No polynomial works by its highest term. This proves the
second minimality claim.

## 4. Integer and rational checks

The [script](displacement.py) verifies all 42 determinant-one
tetrahedron cells at the [explicit graph heights](seeds.md).
It checks the two-loop formula for $H=1,\ldots,8$ at 24 sets of
positive original times by direct exterior multiplication and
Kirchhoff solutions. The test directions have $c=1$, $a_i=i$,
$b_i=(H+1)i$. All 728 normalized Taylor coefficients through order
90 agree between independent simplex recursions, (6) and (7).
The [receipt](displacement.json) also checks the annihilator
obtained by applying all the factors $\partial_s+d_{ij}$ to
$(2\theta-2H+1)s^{2H}\mathcal K(s)$.

~~~sh
python3 -B displacement.py | cmp - displacement.json
~~~
