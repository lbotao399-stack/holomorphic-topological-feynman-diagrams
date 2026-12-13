# Signed endpoints through bridge power seven

The [endpoint evaluator](endpoint_ext.py) takes rational coefficients
on pairs of triangles joined by a bridge, including signed direct
powers. The notation, hub permutations, positions, convergence tests
and heat normalization follow [the path calculation](../path-end/README.md).
A pure monomial is allowed on the left. The output is a list of
complex plane terms with the angular measure included. The input
contains the original Gamma numerators and the full common rational
normalization. The divisor $\Gamma(8)$ cancels at the angular step.

The calculation verifies the required identities for the input
blocks. It does not assume that a fixed list of auxiliary endpoints
spans every possible signed block.

## Direct reductions

For $1\le h\le7$ the integrand is
$L(x)|x-y|^{-2h}R(y)$ in two copies of $d^{16}x/\pi^8$.
The completed hub triples for the left endpoint $(u,v,w,a,b)$ are
$$
 (u,v,16-u-v-w),\qquad (a,b,16-h-w-a-b).
$$
For a triangle all entries of the first triple and $w$ are between
one and seven. Write $u_i,a_i$ for the corresponding entries.
For a pure monomial only the second triple is used.
The three orders are $s_i=a_i+\max(0,u_i+w-8)$ for triangles and
$s_i=a_i$ otherwise. At each hub the program requires
$$
 s_i(L)\le7,\qquad s_i(R)\le7,\qquad s_i(L)+s_i(R)+h\le15.
$$
These inequalities still imply absolute convergence when a direct
power is negative, by the same local shell estimates.
We may exchange the two endpoints, and permute the three hubs
simultaneously.

A triangle with a zero direct power admits a single-hub ladder chart.
The second completed triple has positive sum $16-h-w$, so one can
put a positive direct power first and a zero second. Only the power
at infinity can then be negative. The three ladder links and both
radial powers are positive and below eight. The program verifies
the common Mellin strip before using the [ladder](../../zigzag-angular/spectrum.md).
A pure monomial always has two positive powers since its three entries
have sum at least nine and each is at most seven. The smallest entry
may reach $-5$ at $h=7$. Such an endpoint integrates to an ordinary
triangle after permuting the positive powers to the finite hubs.

For a remaining pair define the left limits
$b_i=\min(7,15-h-s_i(R))$ and sort by decreasing limits.
The program expresses the left endpoint as a combination of
the preceding simple functions and the auxiliary columns below.
It compares the formal Laurent coefficients after multiplying by
$D^6$ with $D=(1-A-B)^2-4AB$, $A=|x|^2$, $B=|x-e|^2$ for the
fixed unit vector $e$. A modular minor selects the columns.
Rational multiplication back into all coefficient rows checks
the solution without assuming independence of transcendental values.
For repeated runs one may set `HTF_ENDPOINT_CACHE` to a temporary
directory. Starting at $h=3$, this stores the integer pivot indices and
Laurent labels keyed by the digest of the ordered candidate list.
Every cache hit recomputes the rational solve and compares all rows
in both actual coefficient supports. The cache contains no solutions
or integral values.

At $h=1$ use the same three dilation identities as
[the path calculation](../path-end/README.md#the-unit-connecting-power).
The resulting $h=2$ pairs may now have an order seven on the right.
The original auxiliary function has orders at most six at both finite
hubs. Its first derivative at the displaced finite hub raises the
order by at most one half. This is still integrable at $h=1$ even
when the right order is seven. In each shifted term exactly one endpoint loses one power
at infinity and one loses one power at zero in the dilation chart.
This suffices for the three strict tests, including when a right
order is seven. We check every new pair and recompute its individual
limits at $h=2$.

## The Laplacian identity

Additional columns are useful when both endpoints have negative
direct powers. Let $E=(u,v,w,a,b)$ denote an endpoint function with
completion at bridge degree $h+1$, using the virtual value eight
also when $h=7$. We take $2\le u,v\le7$, $1\le w\le6$,
$u+v+w=14$, and
$$
 s_0(E)+1\le b_0,\qquad s_1(E)+1\le b_1,\qquad
 s_\infty(E)\le b_\infty.
$$
Use $\Delta_x/4$ with the ordinary Euclidean Laplacian. For the
following formula write $L(u,v,w,a,b)$ for the triangle endpoint
and set $s=a+b+w-7$. Differentiation gives
$$
\begin{aligned}
 \tfrac14\Delta_x E={}&
 as L(u,v,w,a+1,b)+bs L(u,v,w,a,b+1)\\
 &+ws L(u,v,w+1,a,b)\\
 &-ab L(u,v,w,a+1,b+1)\\
 &-aw L(u-1,v,w+1,a+1,b)\\
 &-bw L(u,v-1,w+1,a,b+1).
\end{aligned}
$$
Indeed the three factors depending on $x$ have centers $0,e,t$
with powers $a,b,w$. The Laplacian on one such factor contributes
its power times that power minus seven. Each cross derivative uses
$2(x-u')\cdot(x-v')=|x-u'|^2+|x-v'|^2-|u'-v'|^2$.
The last squared distances are $1,|t|^2,|t-e|^2$, yielding the
three negative terms. Differentiating twice through the integral is
legitimate away from the hubs since $w+1\le7$.
Every triangle on the right still has all four completed leaf
powers between one and seven. Its two finite orders increase by at
most one and its order at infinity does not increase, upon returning
to the completion at $h$. Thus each summand is integrable.

For fixed $y$ away from the hubs, transfer the Laplacian to the
bridge by Green's identity. At a finite hub the auxiliary function
and its gradient are bounded by a constant times
$r^{-2s_i(E)}(1+|\log r|)$ and $r^{-2s_i(E)-1}(1+|\log r|)$.
The derivative estimate follows by the same near-ball and annulus
split as for the triangle, with one additional inverse power at
the differentiated edge. The finite orders are at most six, so
the vanishing sphere flux follows from surface exponent 15.
At large radius inversion gives a bound by
$r^{-2(15-h-s_\infty(E))}(1+\log r)$ and an additional $r^{-1}$
for its derivative. Including the bridge, the large sphere flux
is bounded by a constant times
$r^{2s_\infty(E)-16}(1+\log r)$ and tends to zero.
At $x=y$ the flux vanishes for $h<7$. At $h=7$ the boundary term
comes from the fundamental solution, with unit sphere area
$2\pi^8/\Gamma(8)$. Consequently
$$
 \int\frac{d^{16}x}{\pi^8}\,
     \tfrac14\Delta_x E(x)\,|x-y|^{-2h}
 =
 \begin{cases}
 h(h-7)\displaystyle\int\frac{d^{16}x}{\pi^8}
         E(x)|x-y|^{-2h-2},&h<7,\\[4pt]
 -E(y)/720,&h=7 .
 \end{cases}
$$
The contact coefficient is $-14\cdot2/[4\Gamma(8)]$.
Raising $h$ leaves the finite orders of $R$ fixed and lowers its
order at infinity by one. The program verifies the new strict
inequalities. At the virtual value eight they require
$s_i(E)+s_i(R)\le7$, precisely the sufficient single-integral bound
for the contact. In particular $s_\infty(R;8)=s_\infty(R;7)-1$
so the infinity sum measured on $E$ at eight and $R$ at seven
can reach eight. Both factors at their original infinity completions
then decay together at least as $r^{-18}$ up to logarithms. Thus
the identity can be integrated against $R$.
Each noncontact insertion increases $h$ and the recursion ends at seven.

## Angular conversion and checks

Contacts have a product of two triangles at one point. As with the
other endpoint terms put both over
$A^7B^7(z-\bar z)^{13}$ before inserting the angular measure.
For a numerator containing $m$ copies of the unit triangle $T$,
the replacement is $F^m(z-\bar z)^{2-m}$, $0\le m\le2$, with
$F=(z-\bar z)T$. The measure contributes the remaining factor
$-(z-\bar z)^{14}/14!$ after cancellation of $\Gamma(8)$.
The common denominator is $A^{14}B^{14}(z-\bar z)^{12}$.
This gives the contact contributions and the ordinary ladder
contributions in the same plane convention.

The [independent differential replay](endpoint_test.py) uses
$$
 \tfrac14\Delta_x=
 A\partial_A^2+B\partial_B^2+(A+B-1)\partial_A\partial_B+
 8(\partial_A+\partial_B)
$$
on the evaluated Laurent functions. It checks 580,946 coefficients
from all 2,395 distinct auxiliary sources in the implemented range.
A second check replaces $E$ by $A^{-p}$, $1\le p\le6$, whenever
$p+h\ge8$. The ordinary two-edge convolution coefficient is
$$
 C(p,h)=\frac{\Gamma(8-p)\Gamma(8-h)\Gamma(p+h-8)}
 {\Gamma(p)\Gamma(h)\Gamma(16-p-h)}
$$
for the convergent arguments. It gives
$p(p-7)C(p+1,h)=h(h-7)C(p,h+1)$ at $h<7$ and
$p(p-7)C(p+1,7)=-1/720$ at $h=7$. The
[receipt](endpoint_test.json) also checks the extra signed
ladder charts and pure monomials.

~~~sh
python -B endpoint_test.py | cmp - endpoint_test.json
~~~

A further [contact check](endpoint_contact.py) takes the two
auxiliary triangles $(6,2,6,2,-2)$ and $(6,2,6,2,2)$ at $h=6,7$,
opposite $(2,6,3,0,3)$. The right endpoint already has a zero
direct power. Thus one can evaluate the six shifted terms per
case by the ordinary ladder without using any of the new auxiliary
columns. Subtract the predicted raised bridges and contacts, and
sum the four tests with weights $1,997,997^2,997^3$.
The [combined answer](endpoint_contact.json) from 26 ladder pairs
and two contacts is identically zero in every period channel,
using 13,764 plane rows.

~~~sh
python -B endpoint_contact.py | cmp - endpoint_contact.json
~~~
