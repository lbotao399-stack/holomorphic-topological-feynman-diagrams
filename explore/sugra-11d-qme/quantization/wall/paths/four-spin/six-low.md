# Six spinors through two nonlinear vector fields

Take the open spatial filtration on the
[six-axis comparison](six-projective.md) and keep every jet
of each old current. Write $s,r$ for the numbers of closed
two-forms $D$ and four-forms $C_4$. At sheaf degree $c$ and
relative vector degree $h=0,1,2$ the determinant-nine positions are
$$
 Q=19-h-c,\qquad n=Q-2s-4r,\qquad N=n+\ell .
$$
Here $n$ counts the open skew letters, $\ell$ is the remaining
spinor momentum order, and $N$ is the open spatial degree.
A nonlinear action on the open coefficient strictly lowers $N$.
In a separated term the old currents still have their full Lie
derivative action. We prove vanishing of the relative vector
cohomology in these positions. The same conclusion holds for
absolute vector cohomology in degrees zero through two, since
there are no linear-field classes in degrees one and two.

## The two tests

First filter by total order in the nonlinear vector arguments.
The [quadratic presentation](quadratic-presentation.md) and
generation leave only quadratic arguments through degree two
on the bracket cohomology page. Thus one may exclude positions
by testing just $2h$ lower indices and $h$ upper indices on
this page. A closed $m$-form jet is a summand of a column of
size $m-1$ times a horizontal strip of length one plus its
Taylor order, by the polynomial Poincaré lemma. Transfer the
$h$ upper vector labels to the target. The resulting shape
contains $(9^5)$. On removing $u$ horizontal strips the first
$5-u$ rows still have length at least nine by interlacing.

For $s>0$ we can also use the [rank-four stabilizer](stabilizer.md).
Let $d$ be the sum of the Taylor orders $d_i$ on $C_4$. When
the passive spatial type has $\delta$ horizontal strips of
total length $\ell+a$, use the following cases.
$$
\begin{array}{c|rr}
 &\delta&a\\ \hline
 \ell=0&0&0\\
 \ell>0,\ \text{line}&1&2\\
 \ell>0,\ \text{triple point}&2&3
\end{array}
$$
Use $C_4=\iota_Y\Omega$ with $\Omega$ the fixed volume.
Moving the $r$ additional upper labels to the target leaves
the rectangle $((9-r)^5)$ with $h+r$ extra boxes. The product
of the $r$ Taylor strips and the $\delta$ passive strips has
at most $r+\delta$ rows. Consequently for $r+\delta\le5$,
$$
             d+\ell+a\le(9-r)(r+\delta)+h+r .
$$
This bound holds on the full relative cochains in degree $h$,
before taking brackets. Restrict all degrees to this upper bound
on $d$. It gives a subcomplex since nonlinear actions on a
current cannot increase its Taylor order.

For clarity the precise stabilizer criterion we use is
$$
                    4\le45-Q-\ell-d\le31 .
$$
It must hold for the whole truncation. Before linear invariants
the terms are free over the ten constant skew coordinates of
$D$, so restriction to rank four is injective through degree
two by codimension three. One takes the whole polynomial
module here and then the indicated homogeneous part.
In the frame with $D$ constant, let $s'$ be the sum of the
polynomial degrees of the Hamiltonian functions and the
vertical coefficients, with $h'$ horizontal and $v$ vertical
fields. The frame grading is
$$
              s'-2h'-v=45-Q-\ell-d .
$$
It applies also to the stabilizer terms over base intersections.
Filter by $d$ and then by vertical ghost count. The remaining
bracket test on the Hamiltonians and their vertical module is
independent of the passive coefficient. Positive weight excludes
stabilizer degree zero. The [finite test](stabilizer.md#the-finite-test)
covers **all** symplectic types in degrees one and two in
this entire interval. Its [two-prime record](lattice-pair.log)
has incoming and outgoing ranks adding to $56$ in degree one
and $40341$ in degree two. Therefore it applies also to any
linear subquotient of the indicated spatial tensors.
Restricting an absolute primitive to the nonlinear fields and
projecting to linear invariants gives a relative primitive.

## Zero remaining momentum

Here $0\le c\le3$. For $s>0,r\le3$ the preceding bound gives
$$
       5\le26+c-(10-r)r\le45-Q-d\le31 .
$$
For $s>0,r\ge4$ we have $n\le1$. The
[small weights](six-global.md) at $\ell=0$ use $k=3-c$.
They require $n=1,c=3$, impossible since then $Q\le16$.

For $s=0$ remove the $r$ four-form potential strips in the
first test. The necessary size is
$$
                  9(5-r)\le Q-r+2h=19-c+h-r .
$$
This fails for $r\le2$. At $r=3$ it requires $c\le h-2$,
hence $h=2,c=0,n=5$. This small weight is absent at $k=3$.
At $r\ge4$ we have $n\le3$, requiring $c=3$ by the same
calculation. Then $n\le0$ and the constant sign is absent.

## Positive momentum on a line

Use the [line and its binary factor](six-local.md#the-line-and-its-binary-factor).
Here $c=0,1$. There are two incident singletons and an odd
number of pure triples or quintuples on the isolated pair.
Thus $n\ge5$. The incident singletons and the relative
momentum give the strip of length $\ell+2$.
Write $q$ for the remaining binary letter count.
At $c=0$ the [binary section calculation](free-sections.log)
excludes $q\le8$. At $c=1$ the binary part is absent at
$q=1$ since its singleton contracts generically and point
torsion has zero first cohomology. At $q=0$ the twist on
the binary line is $\mathcal O(-18)$. The
[permutation sign](lattice-pair.md#the-permutation-sign-at-zero-open-degree)
in its first cohomology is zero. In fact the alternating
polynomial in the three squared rotation coordinates has
degree four and is the Vandermonde times their sum, zero
in the harmonic quotient.

For $s>0,r\ge3$ one would have $n\le5$, with equality
requiring $c=0,q=0$. For $s>0,r\le2$ the joint strip
bound gives
$$
       5\le28+c-(9-r)(r+1)-r\le45-Q-\ell-d\le28 .
$$
For $s=0$ remove also the incident strip in the quadratic
test. This gives
$$
                   9(4-r)\le Q-r-2+2h=17-c+h-r .
$$
At $r\le2$ this fails even at $h=2,c=0$. At $r=3$,
$n=7-h-c$ and $q\le2-h-c$, excluded by the binary bounds
in each degree. Larger $r$ would give $n<5$.

## Positive momentum at a triple point

Here $c=0$. Each pair needs an odd number of pure triples
or quintuples. The three mixed singletons and $\ell$
relative momentum labels give two horizontal strips in all,
of total size $\ell+3$. In particular $n$ is even and at
least twelve. Thus $h=1,Q=18$ and $s+2r\le3$.

If $s+r\le2$, removing the two mixed strips and the
$s+r$ potential strips leaves at least one row of length nine.
There are at most five pure words. Five require $n=18$
and hence $s=r=0$. Otherwise there are at most three.
The width before those strips, counting one per pure word,
one per current potential and two lower vector labels, is
therefore at most seven. This is impossible.

The sole remaining case has $s=3,r=0,n=12$. It uses exactly
one pure triple on each pair, the $B_3^3$ position. Now
$d=0$ and the two-strip bound reads
$$
                  \ell+3\le19,\qquad
                  11\le45-18-\ell\le26 .
$$
The rank-four test therefore removes this last position with
both momentum strips retained.
