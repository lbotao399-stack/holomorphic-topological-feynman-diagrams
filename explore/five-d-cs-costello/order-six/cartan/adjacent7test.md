# All thirteen physical directions survive the first exterior integral

Integrate the positive $z$ interval of the [adjacent exterior charts](adjacent7.md)
after the exact mark integration, with all original signs. On each of
the six cores the rank over constants of the resulting functions
equals its rank before this integration. On cores 57 and 65 the
two active functions on each core are even **algebraically
independent over the algebraic functions of the remaining data**.
This is a functional statement at the first of the seven
integrations. The other six integrations in those formulas and
the seven remaining lengths can still introduce relations.

| Core | Placements | Rank after $z$ | Active powers |
|---:|---:|---:|---|
| 49 | 12 | 2 | 2, 4 |
| 52 | 40 | 2 | 2, 4 |
| 53 | 40 | 3 | 2, 4, 6 |
| 54 | 167 | 2 | 2, 4 |
| 57 | 89 | 2 | 2, 4 |
| 65 | 10 | 2 | 2, 4 |

## Moving endpoints

Use the same charts before trading an exterior coordinate for the
shape. Let $Q$ here have the same roots as in each chart but
leading coefficient $-1$, so it is positive on the interval.
After common nonzero factors independent of $z$ have been removed,
the integrals are of the form
$$
  \left[\sqrt Q\,g\right]_{A}^{T}
     +\sum_{j\in J} h_j\int_A^T\frac{z^j\,dz}{\sqrt Q}.
 \tag{1}
$$
Here $g$ is rational in $z$ and the exterior data including the
five original lengths, and the $h_j$ are rational in those data.
Take $J=\{0\}$ for the four square charts, $J=\{-1,0,1,2\}$
for the two paired charts. The root is positive on $[A,T]$.

For each chart a family through generic data varies only the upper
endpoint in the integrals in (1), fixing $Q$ and $A$.
All parameters along the family are rational functions of $T$.
We work before the scale restriction. One can fix an incident
length at one instead, since the section away from $z$ only
changes the other variables by homogeneity and all columns by a
common nonzero factor. Equivalently leave all lengths homogeneous,
using that $z$ scales as a conductance.

* In a square chart $A=0$, $T=G$. Keep $a,b$ and $c/d$ fixed
  and vary $c,d$ proportionally so $G+cd/(c+d)$ stays fixed.
* In a paired chart put $H=h+u$, $M=D/(i+v)$. The two roots
  $A,T$ of $(h-z)(iz-D)-uvz$ obey $M<A<T<H$. Fix
  $p,q,H,M,i,A,a,e$ and the five original lengths. With
  $$ X=1+\frac{(A-M)(T-M)}{M(H-M)} $$
  set
  $$
    v=i(X-1),\quad D=iMX,\quad h=\frac{AT}{MX},\quad u=H-h.
  $$
  In fact the quadratic equals $-i(z-A)(z-T)$ and the equations
  recover the original parameters by comparing the sum and
  product of its roots. All strict chart inequalities persist in
  a neighborhood of a regular point.

The basic integrals in (1) are algebraically independent over
algebraic functions of $T$. Here is a proof for either list.
On the smooth complete curve $w^2=Q(z)$ delete all poles of the
differentials $z^j\,dz/w$, and take their period vectors around
closed loops. These vectors span the full complex space of
dimension $|J|$. Otherwise some nonzero linear combination of the
differentials would have zero periods. Its path integral from a
base point would be a single-valued meromorphic primitive, since
zero small-loop integrals remove all residues and permit meromorphic
extension across the deleted points.

By subtracting its image under $w\mapsto-w$ and dividing by two
one obtains an odd primitive $wR(z)$ with $R$ rational. Indeed its
quotient by $w$ descends to a meromorphic function on the sphere.
Then $QR'+Q'R/2$ belongs to the span of $z^j$, $j\in J$.
A pole of $R$ at any root of $Q$ survives with its order, and
a pole elsewhere increases in order by one. Even in the paired
case the single allowed pole at zero is only simple. Thus $R$
is polynomial. Every nonzero polynomial gives degree at least
$\deg Q-1$, too large for either list. This proves the spanning
claim.

Analytic continuation of (1)'s basic integrals around these loops
adds the period vectors. For a proposed polynomial relation with
algebraic coefficients avoid their finitely many singular and branch
points as well, and repeat each loop enough times to fix every
coefficient. The translations still span, so at a regular point the
polynomial vanishes on a translate of an integer lattice generated
by $|J|$ complex-linearly independent vectors. Restricting one
coordinate at a time gives the zero polynomial. This applies at
every regular point. It applies also when the other data vary,
by specializing them generically in the endpoint coordinates above.

## How to certify the ranks

On the square charts a constant relation among the columns of
(1) would annihilate the row $h_0$. It must also annihilate the
two rows $g(A),g(T)$ separately. Indeed $\sqrt{Q(A)}$ is then a
nonzero constant along the family, whereas $\sqrt{Q(T)}$ is
irrational over the rational functions of $T$ since $Q$ has two
distinct simple roots. The two multipliers are rational.
On the paired charts it suffices to test the four rows $h_j$.
Full column rank of this matrix gives algebraic independence of
the active columns, since independent affine linear forms in
algebraically independent quantities remain algebraically
independent. All these implications concern functions on the
chart. The argument does not require independence of any numbers
at a fixed metric.

## Exact coefficient calculation

Write $P/U^{15/2}$ for a signed sum of [position-integrated densities](fold.md).
Use $d=0$ or $1$ in the square and paired cases respectively.
As a function of $z$ the determinant is $U=C z^{2d}/Q$ with
$C$ independent of $z$. By the Jacobians in the exterior charts
the only additional $z$ factor in the density apart from $P$ is
$Q^{9/2}z^{-10d}$ up to a common factor. For the replay remove
also $C^7$. The [signed evaluator](../color-spans/values.cpp)
with the insertions and mark quadratures of [the split rule](fold.py)
returns $B=P/U^7$. Thus the rational numerator over $\sqrt Q$
to reduce is exactly
$$
              \frac{z^{4d}}{Q^2} B
     =\frac{Q^5}{z^{10d}}\frac{P}{C^7}.
 \tag{2}
$$

At a root of $Q$ only lengths on a single trivalent star can
have poles and they are at most simple, by the displayed inverse
charts. Every exterior length is bounded at infinity. Hence
$Q^{11}P$ is polynomial in $z$ of degree at most $11\deg Q$,
by the [incident degree bound](poles.md#the-shortened-rule)
at each star. This holds also for the two-center charts at zero
by cancellation of the apparent length pole there. After clearing
$Q^6 z^{10d}$ in (2) the degree is therefore at most 22 or 44.

Interpolate directly in the basis given by the reduction of
[the common integrals](adjacent7.md#reducing-to-the-common-integrals).
Use the columns $Qg'+Q'g/2$ for these primitive factors $g$.

* At each root $b$ take $(z-b)^{-1},\ldots,(z-b)^{-6}$.
* In the paired case take also $z^{-1},\ldots,z^{-9}$.
* Use polynomial powers zero through nine for square charts,
  or zero through seven for paired charts.

Append $z^j$ for $j\in J$. These 23 or 45 columns have the required
degree bounds and span by pole and polynomial descent. Use the
first 23 or 45 nodes below and check two more. In each case the
five lengths at vertices 0 and 7 are the one-based edge numbers.

* For square charts start with every length equal to its one-based
  edge number. Compute the two triangle conductance triples and
  keep the unshared entries and sum $G$ fixed. Use $z=nG/26$ for
  $1\le n\le25$.
* For paired charts take
  $(a,D,p,q,e,u,v,h,i)=(3,6,7/3,21/8,7,2,4,10,5)$.
  Use $z=3+n/24$ for $1\le n\le47$.

The [receipt](adjacent7test.json) gives the matrices over the field
of $1000000007$ elements in column order $2,4,6$. For the square
charts the rows are $h_0,g(0),g(G)$, for the paired charts the
$h_j$ in increasing order. For example the active columns on
the Petersen core are
$$
 \begin{pmatrix}
 793624841&667266371\\
 844385255&666575964\\
 455008827&614414896\\
 231779257&208595559
 \end{pmatrix}.
$$
Every tested matrix has full active column rank. All inverses use
units, so the corresponding minors are nonzero over the rationals.
The upper ranks follow from the [folded ranks](fold.json) by
linearity. This proves the table.

For the [replay](adjacent7test.py) start with the checked
[folded stream](fold.md#replay-and-rank-scope). The digest per
core is for its signed output ordered by the three cubatures.
For checkpointing, add a directory with the option
**--cache** and compare the resulting receipt as usual.

~~~sh
python3 -B adjacent7test.py /tmp/fold.jsonl | cmp - adjacent7test.json
~~~
