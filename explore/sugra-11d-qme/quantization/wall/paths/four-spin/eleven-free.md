# The homogeneous four-spinor coefficient at determinant ten

Take the [signed shifted complex](source-poles.md#principal-parts)
with differential $\mathbb D$ and its evaluation on actual four-spinor
cochains. At $h$ vectors a degree-twenty coefficient has $20-h$ skew
letters and $50+h$ derivatives. For a homogeneous actual cocycle
through seven vectors one can choose a representative through seven
consisting of

* a free, separately closed term at four vectors in the table below,
* an ordered paired term starting at five, obeying the
  [paired equations with the seventh error](eleven-paired.md#keeping-the-seventh-error).

The second assertion concerns the paired residue after the pole
move. The possible error is a constrained evaluation-kernel gauge
cocycle as in the [endpoint calculation](constrained.md).
This is a choice of lifts, with no comparison of arbitrary pole moves.
The assertion also applies to the difference after subtracting a
particular solution of a prescribed differential. In that use all
endpoint errors must be retained with their own signs.

Use the [marked traces](four-vectors.md) $E_i=[Q,Q,F^i]_{i+2}$ and
$B_i=[Q,F^i]_{i+1}$, with $F=\partial A$, $Q=[\Psi,\Psi]/2$ and the
displayed repeated entries in the symmetric trace. Write $s,r$ for
the numbers of old metric and fourth-trace currents $D,C_4$.
$$
\begin{array}{c|l}
 \text{term}&(s,r)\\\hline
 E_2 &(7,0),(5,1),(3,2),(1,3)\\
 E_4 &(6,0),(4,1),(2,2),(0,3)\\
 B_3 B_3 &(5,0),(3,1),(1,2)\\
 B_3 B_5 &(4,0),(2,1),(0,2)\\
 B_5 B_5 &(3,0),(1,1)
\end{array}
$$
Allow derivatives on every whole current and whole bilinear, modulo
integration by parts and odd exchange. In particular the last row has
no relative order zero. Each row has zero transport differential on
these free coefficients. Some entries with few currents can be omitted.

## A signed calculation of the first-jet relations

In effective gauge degree $q=20-h$ the shifted gauge group has subspace
$H^1(\mathcal H^q)$ and quotient $H^0(\mathcal H^{q+1})$, with canonical
twist included in the gauge cohomology sheaf $\mathcal H$. Use
the [first-jet lattice](lattice.md) on the former and the
[section calculation](free-sections.md) on the torsion-free part of
the latter. At raw count $Q$ fix the positive-derivative current
arguments. Write $q'$ for the residual letter count, including all
constant currents. At $q'\le12$ every line in the unmodified lattice
has degree $2p-18<0$, with $p\le q'/2$ open words. Thus the signed
polar matrix computes both the cokernel on first cohomology and the
kernel on sections. For the latter take the domain to be the actual
space of principal parts, as in the section calculation. Quotienting
by regular expressions acts separately on each constant-current
factor since the local projection only joins open words. Frame
changes in the connecting map can also close words.

The [rational calculation](eleven-lattice.py) uses all the lowerings
and polar coefficients in (3) and (4) of the lattice calculation.
Here is the signed projection. On the [two rotation spaces](lattice-sign.md)
use the same permutation of the three axes. Independent even sign
changes require equal parities for the counts of the three odd species
and, separately, for the three exponents on the null conic. For
$m=8-p$ and $\epsilon=m\bmod 2$ take
$$
       (xyz)^\epsilon (x^2)^i(y^2)^{(m-3\epsilon)/2-i},
       \qquad 0\le i\le (m-3\epsilon)/2,
       \qquad (x,y,z)=(u^2-v^2,\mathrm i(u^2+v^2),2uv).
$$
These span by $x^2+y^2+z^2=0$. Drop the common phase
$\mathrm i^\epsilon$ and divide binary coefficients by the corresponding
binomial factors for symmetric tensor evaluation. Apply each axis
permutation times its sign in both three-spaces, including the graded
reordering of words. Sum with the additional permutation sign on the
product of the binary polynomial and a highest-space coordinate
functional. These projected functionals span the signed part even
when they have dependencies.

The [ranks](eleven-lattice.log) count spatial highest multiplicities.
The last column is the open cokernel with no old currents.
$$
\begin{array}{c|r|r|r|r}
q' & \text{dual coordinates}&\text{full rank}&
       \text{diagonal rank}&\text{open}\\\hline
 0&0&0&0&0\\
 2&1&0&0&1\\
 4&6&2&2&1\\
 6&18&8&8&1\\
 8&62&30&30&6\\
 9&3&3&3&0\\
 10&161&83&83&5\\
 11\ (\mu_1\ge3)&38&38&38&0\\
 12\ (\mu_1\ge4)&325&201&197&2
\end{array}
$$
At odd counts below nine the three required odd species do not
fit. Through six use the [identified copies](lattice-sign.md).
At eight the mixed product $B_3 B_5$ gives an independent line at
$(2,2,2,1,1)$. Indeed in the paired frame at $(u,v)=(1,0)$ its
species are $11$ and $22$, giving the sum of the two equal-axis
triple-quintuple products on axes one and two after the quaternionic
flips, up to a common nonzero factor. Give the words exterior directions
$123$ and $12345$. This is a highest vector. Their joining vanishes by
repeated directions. Appending its evaluation raises the open polar
rank from one to two. The copies with positive relative order are
the [paired root classes](paired-roots.md).

## The two exceptional restrictions

Append one potential column of height one or three followed by one
nonempty horizontal strip for every current. At nonlinear vector
degree $j$ use the [passive weights](../twelve/transport.md) with
complement in width ten. Include the positive linear degrees three
and five. The [support test](eleven-support.py) uses the full width
bound $q'/2$ before the positive current strips. The only cases of
$q'=12$ on the first-cohomology rows and their needed outgoing tests
are
$$
\begin{array}{c|c|c|l}
 Q& j& \text{positive }D & \text{extra relation types}\\\hline
 20&0&4&(6,6)\\
 20&1&4&(6,6),(4,4,2,2),(4,3,3,1,1),(4,2,2,2,2)\\
 18&3&3&(6,6).
\end{array}
$$
Each indicated full rank exceeds the sum of diagonal ranks by one.
There are no positive fourth traces here.

For clarity use the filtration by total current count. At each count
the separated first-jet representatives tensored with **all** current
jets surject on the corresponding graded group by triangularity.
The kernel at each residual spatial type is the extra-relation space.
The associated image contains the diagonal image, so equality of ranks
means equality of these images. On sections the graded group injects
into the separated sections, with equality at the same rank tests.
These arguments are componentwise after fixing the positive jets.
In particular no splitting of the action on the constant currents is
required. At the separated level the old currents have their full
transport action by the [first-jet choice](source-colours.md#keeping-all-currents).

Use the quadratic cohomology $K_j^*$ of the strict vector bracket,
with multiplication by one quadratic, as in the
[successive current test](labelled/). The closed two-form symbol with
$m-1$ additional derivatives is $T_m$ of shape $(m,1)$. At $Q=20$
lift a scalar invariant at a fixed current count. Its first quadratic
derivative is in the indicated kernel and is closed on $K_2^*$.
At $Q=18$ lift a closed quadratic degree-two class. Its derivative is
in the last kernel and is closed on $K_4^*$. In both cases fix the
positive slots and project the latter equation onto the terms still
positive on all those slots. A constant cannot become positive.
Therefore the tested differential acts on $T_m$ for $m\ge2$, with
zero outgoing action at $m=2$, and on just the fixed kernel
multiplicity. The projection commutes with the remaining coefficient
actions. The [labelled test](eleven-active.py) gives
$$
\begin{array}{c|c|l|r}
 j&\text{slots}&\text{residual shapes}&\dim H^j\\\hline
 1&4& (6,6),(4,4,2,2),(4,3,3,1,1),(4,2,2,2,2)&0\\
 3&3& (6,6)&0 .
\end{array}
$$
At three there is no incoming image. At one subtract the primitive
in the same kernel at zero. Its full derivative stays in the kernel,
and no other kernel on the one-quadratic row exists. Polarization
and averaging preserve these assertions. Hence both classes can be
tested on the separated current module. For $Q=19$ the scalar,
one- and two-quadratic tests have no extra relation.

## Through two vectors

For $H^1$ use the preceding lifting at each current count. For
$H^0$ work locally, pushing to the physical summand on the quotient
curve as in the [two-vector calculation](sections-pair.md). Filter by
open spatial degree on the stalk. Keep all old current jets. The open
part is passive and has size $Q-2s-4r+\ell$ where $\ell=0$ unless
one additional strip of length $\ell+1$ occurs on root torsion.
Write $\delta=1$ for this strip and zero otherwise. The
[root calculation](root-torsion.md) requires at least seven open
letters for it, and $\delta=0$ for first cohomology.

At $h\le2$, take $Q=20-h$ or $21-h$, and $0\le j\le h$.
For $r\le2$ select the two-form and freeze the fourth traces by their
total Taylor order $d$. If $s=0$ the needed quadratic restrictions are
empty. Indeed after removing $r+\delta\le3$ strips, the first two rows
must cover twenty boxes. Even using the $2j$ lower vector indices,
at most $Q-4r-\delta+2r+2j$ are available there. At fewer than three
strips the stronger three-row bound requires thirty.
For $s>0$ use the [joint bound](stabilizer.md) in width ten,
$$
        d+\ell\le(10-r)(r+\delta)+j+r-\delta,
           \qquad 4\le 50-Q-d-\ell\le32 .
$$
The stabilizer ranks there run through thirty-one. At thirty-two
$Q=18,d=\ell=0$, so the [Euler contraction](../marked-scaling.md)
applies directly with at most $(18-2s-4r)/2+r<10$ exterior columns,
including the frozen fourth traces. For $r\ge3$ keep the fourth
traces active instead, writing $d$ now for the order on the two-forms.
The [fourth-trace bound](fourth-trace.md) gives
$$
                 d+\ell\le (9-r)(s+\delta)+r+j,
                        \qquad 50-Q-d-\ell>j .
$$
Indeed $s+\delta\le4$ and $s+\delta\le3$ for $Q=19$.
Thus the required relative groups vanish. At $j\le2$ the strict
bracket cohomology has only the quadratic row, so this calculation
on the quadratic action suffices. On the curve the local primitives
glue at degree one by degree-zero vanishing. The only possible
obstruction at degree two is a scalar invariant in
$H^1(\mathcal H^{19})$, already excluded. This proves vanishing
through two for the shifted gauge group.

## Three through five vectors

The [remaining support](eleven-support.log) uses the same passive
test at width ten. In the torsion-free section quotient nine open
letters are necessary. At nine and ten intersect the
[computed section types](free-sections.log). At odd count $n$
the width is at most $(n-3)/2$ by the three odd words. In first
cohomology remove the marked copies through six and keep the whole
possible width at ten, and at eight all the signed types of width
at most three. At each count use $n=Q-2s-4r$ with **all** current
slots outside.
$$
\begin{array}{c|l|l}
 h & H^1\text{ beyond the small marks }(n,s,r)&
        H^0\text{ away from torsion }(n,s,r)\\\hline
 3 &(9,4,0)&(10,4,0),(12,3,0)\\
 4 &(8,4,0),(10,3,0)&(9,4,0)\\
 5 &\varnothing &(10,3,0)
\end{array}
$$
On these middle terms only the strict quadratic row needs testing.
The [full-jet ranks](eleven-active.log) with $m\ge1$ exhaust the
middle at three and four for each listed type, allowing any linear
subquotient on the passive open multiplicity. In the eight-letter
term one may therefore keep the distinguished mixed copy separately.
For the section subspaces this use of separated modules requires
lifting the incoming primitives at $j=h-1$. The rank comparison
above gives equality there, at $(Q,j)=(18,2),(17,3)$.
The section subspace itself injects in the separated module, so
no lifting is required at the outgoing test. At five only the
two spatial types $(4,4,1,1),(4,4,2)$ survive. Apply the
[one active label](ten-grade.md#transport-with-all-current-derivatives)
with the other two current arguments passive. The ranks are
$$
\begin{array}{c|r|r|r|r}
 \text{type}&\text{weights}&\text{incoming}&\text{middle}&
                    \text{outgoing}\\\hline
 (4,4,1,1)&95&0&419&419\\
 (4,4,2)&139&0&623&623
\end{array}
$$
Thus no incoming lift is needed there. As in the original
[labelled calculation](labelled/#ranks), use rationally reconstructed
quadratic maps and exhaust the middle after reduction at each prime.
The successive filtrations prove vanishing of the reduction of the
original complex. The rank inequalities give exactness in
characteristic zero.

Torsion occurs only at four in this range. The passive test permits
exactly two frozen words on the terms that survive. Their positive
relative orders are covered by the paired-root calculation, including
the exchange parity on two quintuples. Include separately the zero
orders of the triple products already tested. As in the
[free lift](four-vectors.md#lifting-the-inhomogeneous-equation)
these give a transport map from free coefficients, triangular by
decreasing relative order and then by current count at fixed vector
Lie weight. It injects on the degree-five passive list at raw
$Q=16,17$ by the same root tests and signed lattice ranks. Its
cokernel at four has zero transport group by the table and the active
tests on the complementary open copies. Equivalently take the cone
of this transport map, filtering first by vector Lie weight. The
only possible kernel term at five is zero. At the middle degree four
the unmarked graded terms have the indicated exact quadratic tests.
This lifts the four-vector class to a closed free coefficient,
with an actual transport primitive on the shifted gauge page.

## The choice before moving poles

Apply the [comparison cone](ten-cone.md#lifting-the-comparison)
through **six**, using the actual equation through seven. At this
stage use the full signed projection. Keep the resulting actual
boundary change, with its higher wall partners, instead of lifting
its primitive back to the shifted complex. Thus the changed
coefficient through six is the evaluation of a shifted cocycle
through six. At the first vector count take the shifted gauge class,
using the next equation for its transport closure. Lift a transport primitive
by a gauge cocycle one count earlier, then subtract the remaining
gauge boundary at the current count. At four keep the displayed
free term, using signed principal parts on the original pairings
with zero rational component. They are gauge closed by the product
rule on whole factors. Their full transport vanishes by the lifted
free equation. Remove five by the last row of the calculation.
All changes use the full differential, preserving the next equation.

Consequently the remainder starts at six **before** the pole move.
Apply the [constrained comparison](constrained.md#through-six)
to this preimage, beginning at the pole move. No earlier vectors
are needed to move the finite principal parts of a zero row. Fill
the seventh evaluation of the remaining actual coefficient by
a cochain lift. The correction in the image of the unconstrained
kernel is at six and the subsequent local gauge correction is
at seven. The [two-order local descent](ten-grade.md) now has
an outgoing equation at seven and first needs a possible
transport primitive at five. In these local degrees there is no
high-grade torsion. Lift each transport primitive by the order-zero
first jets and current representatives of the
[local grade proof](source-grade.md#the-primitive-at-five), whose
full gauge differential vanishes. Thus the residue starts no earlier
than five. The two-order test discards every additional differential
term with $m_i-u_i\ge6$ on either pair, with $2m_i$ its exterior
degree and $u_i$ its transverse order. In fact when $g_i=6$ the
residue has odd end count, and when $g_i\le5$ its count is at least
$12+2u_i$. This proves the paired equations through seven with
the constrained error there. The four-vector marks themselves
agree with the
ordinary three pairings by the [finite-pair test](finite-pair.md)
since each old spinor pair has two ends and transverse order zero.

~~~sh
python3 -IB eleven-lattice.py | cmp - eleven-lattice.log
for p in 1009 1013
do
  python3 -IB eleven-active.py "$p" | cmp - eleven-active.log
  python3 -IB eleven-support.py "$p" | cmp - eleven-support.log
done
~~~
