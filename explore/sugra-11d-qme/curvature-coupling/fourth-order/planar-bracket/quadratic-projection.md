# How much mixing of M2 modes is needed on two inputs?

Use the [rank-one Yangian and symmetric words](comparison.md).
The input is the commutator of two single generators. Keep the
identity on generators, send the unit and symmetric words of
length at least three to zero, and allow a linear map from
symmetric pairs to generators. Impose translations, $SL_2$, the
two mode degrees and nonnegative powers of $\sigma_2,\sigma_3$.

**Every** normalized, homogeneous odd area multiplier agreeing
with Moyal at $\sigma_3=0$ comes from exactly one such projection.
For the [planar heat solution](all-orders.md) the first
coefficient involving $\sigma_3^3$ in the projection is
transcendental. Allowing a projection on arbitrarily long words
with algebraic coefficients still cannot reproduce that solution
universally.

## The triangle determines the diagonal

Write $t(x^p y^q)=t_{p,q}$ and $X\odot Y=(XY+YX)/2$. As in
[the first nonlinear calculation](comparison.md#equivariant-projections),
$P^\ell(f,g)$ applies
$(\partial_x\otimes\partial_y-\partial_y\otimes\partial_x)^\ell$
to $f\otimes g$ and multiplies. The general map on pairs is
$$
 t(f)\odot t(g)\longmapsto
 \sum_{\substack{i\ge0,\ j\ge1\\\mathrm{parameter\ powers}}}
 u_{i,j}\,\sigma_2^i\sigma_3^{2j-1}\,
 t(P^{2i+6j-2}(f,g)).                                      \tag{1}
$$
Indeed, on two exponential labels with momenta $p,q$, translations
force an exponential with momentum $p+q$. The remaining scalar is
a series in $z=[p,q]=p_xq_y-p_yq_x$ by $SL_2$ invariance.
Exchange requires even powers. For $\sigma_2^i\sigma_3^b$,
the input degrees $(p'-1,q'-1)$ on each $t_{p',q'}$ and parameter
degrees $(2,2),(3,3)$ force the determinant power $2i+3b+1$.
Thus $b=2j-1$. At each polynomial input the sum terminates.
The positive determinant powers annihilate a constant factor,
so the map also descends on setting $t_{0,0}=0$ and taking
labels modulo constants.

Take $k=i+3j$, $\ell=2k-2$. The first pair term of the symmetric
commutator is $\sigma_3$ times the [ordered triangle](comparison.md#exact-first-nonlinear-term).
Its $\sigma_2^0$ part gives the following coefficient multiplying
$u_{i,j}$ at $\sigma_2^i\sigma_3^{2j}z^{2k+1}$,
$$
 \int_{0<u<v<1} u(1-v)(v-u)^\ell\,du\,dv
 =\frac{\ell!}{(\ell+4)!}.                                 \tag{2}
$$
Here the triangle contributes $z^3$ and the pair contraction
contributes $(v-u)^\ell z^\ell$. There are no pairs at
$\sigma_3=0$. Every other contribution from pairs at this
bidegree uses a smaller $k$ in (1), since it uses an additional
power of $\sigma_2$ or $\sigma_3$ from the commutator.
The single-generator coefficient is fixed. At $j=0$ it is
exactly the Moyal coefficient. Induction using (2) now proves
existence and uniqueness, with one scalar equation per monomial.
All coefficients can be read modulo constants by increasing
one input exponent by one and taking the linear output.

## The first four-loop correction on pairs

Use $s=\lambda g$, $d=-\operatorname{tr}M^2/2$ and
$V=(\operatorname{tr}M^3)^2$ for the traceless normal matrix $M$.
The [line dictionary](triality.md) is
$\sigma_2=24sd,\ \sigma_3^2=-1536s^3V$. The
[ordered endpoint calculation](endpoint.md#arbitrary-determinant-power-and-choice-of-basis)
gives $u_{i,1}$, starting at $u_{0,1}=1/3432$.
Set $d=0$. At $\sigma_3^4 z^{13}$ the diagonal is
$10!/14!=1/24024$. One earlier pair correction enters.
In the coefficient of $\sigma_3^3$ of $[t_{13,0},t_{0,13}]$,
the three pairs that survive $P^4$ give

| Pair of mode labels | Symmetric coefficient | $P^4$ on the labels |
|:---|---:|---:|
| $(0,4),(4,0)$ | $225149270281/494802$ | $576$ |
| $(1,3),(3,1)$ | $5537632942972/1237005$ | $-144$ |
| $(2,2),(2,2)$ | $599185438982/137445$ | $96$ |

Summing the products gives $251772768/7$. Dividing by $(13!)^2$
gives the exponential coefficient. With the [linear term](quantum.md)
and the [four-loop heat value](soft_distinct.md) $u_6=[V^2]c_6$,
$$
 \frac{u_6}{1536^2}=
 \frac{74269156}{5775(13!)^2}
 +\frac{1}{3432}\frac{67247}{72497466961920000}
 +\frac{u_{0,2}}{24024}.
$$
Thus the coefficient of $\sigma_3^3 P^{10}$ in (1) is
$$
 \boxed{\displaystyle
 u_{0,2}=
 \frac{1269563275202895127705201253}{78458463333457095438950400000000}
 -\frac{797704860384712945817527}{486550333661413776556032000000}\pi^2 ,
 \qquad 12827<10^{15}u_{0,2}<12828 .}                       \tag{3}
$$
The first column of (1) alone cannot give the four-loop result.
Equation (3) uses the integrated bulk coefficient as input.
The [ordered Wilson identity](interval_all.md) retains its full
interval terms. Equation (1) reproduces the answer on two
generators only and supplies no representation or coproduct.

## Algebraic coefficients cannot suffice even with longer words

Now allow all symmetric lengths, still fixing generators and
preserving the covariance and bidegrees above. Suppose all
projection coefficients are algebraic numbers. The defining
recursion and the triangular change to symmetric words are
rational. The projected coefficient $a_{2k+1}$ of $z^{2k+1}$
is therefore a homogeneous polynomial over the algebraic numbers
in $\sigma_2,\sigma_3^2$ at weight $k$ with weights $1,3$.
It retains its Moyal value at $\sigma_3=0$. In particular
$a_3=\sigma_2/24$. With the fixed dictionary the coefficient
of $s^6V^2$ would be algebraic, contrary to the nonzero
$\pi^2$ term in $u_6$.

Even allow an arbitrary linear isomorphism on polynomial labels
modulo constants and an independent choice of the line parameters.
Take numerical $sV\ne0$. An isomorphism requires a nonzero
Jacobiator on both sides, so the [strict isomorphism theorem,
equation (4)](symmetry.md#isomorphisms-without-any-degree-or-covariance-assumption)
applies. If $d=0$, then $\sigma_2=0$. The line ratio
$a_{13}/a_7^2$ is algebraic, whereas the bulk gives
$u_6/(323/675675)^2$.

If $d\ne0$ and $V/d^3$ is algebraic, the bulk gives
$$
 \frac{a_7}{a_3^3}=\frac3{70}-\frac{323}{675675}\frac V{d^3},
 \qquad
 \frac{a_{13}}{a_3^6}=\frac3{400400}
 -\frac{13310506579}{12175014514162500}\frac V{d^3}
 +u_6\left(\frac V{d^3}\right)^2 .
$$
On the line the first ratio is $3/70$ plus an algebraic multiple
of $\sigma_3^2/\sigma_2^3$. This multiple must be nonzero,
so the parameter ratio must be algebraic. Then the second ratio
on the line is algebraic, contradicting the second bulk value.
This argument includes repeated nonzero normal eigenvalues.
It imposes no new relation among $g,\lambda,\hbar$.

## Replay

Run `python3 -IB quadratic_projection.py | cmp - quadratic_projection.log`.
The [calculation](quadratic_projection.py) checks the seven
first-column coefficients from the endpoint moments, compares
the two [quantum recursions](quantum.md) on all 33 terms at
degree thirteen in the first correction, and bounds (3) by
rational bounds on the two arctangents in Machin's formula.
