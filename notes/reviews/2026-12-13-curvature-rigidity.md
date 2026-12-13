# Independent check of degree-five curvature rigidity

The strict, translation-invariant, full-wedge holomorphic problem
has **one** even degree-five class in the $\mathrm{SL}_5$-invariant
sector for nonzero cubic coupling. Its representative is the
[completed fourth Chern vertex](../../explore/sugra-11d-qme/curvature-coupling/README.md).
The [check](2026-12-13-curvature-rigidity.py) uses signed monomial
orbits and two different choices of transverse complement. It imports
neither the [production calculation](../../explore/sugra-11d-qme/curvature-coupling/rigidity/frames.py)
nor any vertex files. The [receipt](2026-12-13-curvature-rigidity.json)
records full minors, orbit representatives, and a comparison of
6,405 symbol entries.

## Possible scalar terms

Write $b$ for the number of scalar potentials $\beta'$, and $w$ for
the total of $\beta'$ and one-form potentials $\gamma$. In ordinary
degree five there are $5-w-b$ vectors and $w-b$ one-forms, since
$\beta'$ counts twice. Even parity requires $w$ odd. If the excess
of covector over vector indices is $5k$, the holomorphic derivative
count is $d=5k+5-2w$. This follows by diagonal scaling of an
invariant tensor. Equivalently, each excess block of five covectors
uses one inverse volume.

For $5-b$ conserving momenta the generic span has dimension $4-b$.
Scale simultaneously the $1+b$ complementary covector directions.
The one-form slots must supply $k(1+b)$ more normal factors than
the vector slots. Thus $k(1+b)\le w-b$.
Combined with $d\ge0$, this leaves only two cases with $b>0$.

* One $\beta'$ and three vectors have $k=0,d=3$.
  Denote the scalar momentum by $q$, the others by $p_1,p_2,p_3$
  and their transverse vector polarizations by $u_1,u_2,u_3$.
  Eliminate $q$ by conservation. The invariant contractions are
  assignments of a momentum to each vector excluding itself.
  Their two permutation orbits give the alternating sums
  $$
  C=\operatorname{Alt}\,p_2(u_1)p_3(u_2)p_1(u_3),\qquad
  D=\operatorname{Alt}\,p_2(u_1)p_1(u_2)p_1(u_3).
  $$
  Here the sum includes all six permutations with signs. At $q=0$
  use two vector waves $(e^1,e_2),(e^2,e_1)$ in a dual basis and
  one-form waves $(e^3,e^4),(-e^1-e^2-e^3,e^5)$. Their field-strength
  fusion has momentum $-e^1-e^2$ and polarization $-e_1+e_2$.
  With this third vector the values are $(6,-6)$. The alternative
  scalar vertex in the next bullet vanishes at $q=0$, including
  its Lie variations on the other slots. The scalar Lie derivative
  itself bears the external momentum $q$, and the linear variation
  of a five-field vertex introducing the scalar bears $q$ as well.
  Thus closure forces the two coefficients equal at nonzero coupling.
  By transversality
  $$
  C+D=-\operatorname{Alt}\,p_2(u_1)q(u_2)p_1(u_3).
  $$
  Replacing $q(u_2)$ by the one-form polarization evaluated on $u_2$
  gives a primitive for this scalar part under the linear
  $\gamma\mapsto\partial\beta'$ differential, with the sign
  determined by the placement of the odd slots.

* One $\beta'$, one vector, and two one-forms have $k=1,d=4$.
  The determinant must use all three independent momenta and both
  one-form polarizations. It is symmetric in the two one-form waves
  $(r,c),(s,h)$. The remaining symmetric contraction with the vector
  $u$ is a multiple of $q(u)$ by conservation and transversality.
  Hence the only symbol is proportional to
  $q(u)\det(r,c,s,h,q)$. Replace the first $q$ by a third one-form
  polarization and sum over the choice of that slot, retaining
  the momentum $q$ in the determinant. Only the chosen polarization
  contributes to the exact-shift variation. This gives a primitive
  for the scalar term.

In both steps subtract the **full** coboundary. The primitive uses
only vectors and one-forms. The nonlinear terms of its differential
contain no scalar and give five fields. Thus every class admits a
five-field representative satisfying the ordinary one-form gauge
identities and the six-wave Ward identities.

## The independent frame calculation

For five waves with $v$ vectors, choose the first four independent
momenta $p_0,\ldots,p_3$, $p_4=-\sum_{j=0}^3p_j$, and one more
covector $z$ completing them. Use indices $0,\ldots,4$ throughout
this calculation. For a vector in slot $j$ take tangent data
$p_i(u_j)$ for $i\ne j$ and normal datum $z(u_j)$. For a potential
in slot $j$ write
$$
 c_j=\sum_{i=0}^4 y_i p_i+t z.
$$
Take the four tangential data $4y_i-\sum_{a\ne j}y_a$ for
$i\ne j$ and normal datum $t$. These tangential data are independent
of a common translation of all $y_i$ and of exact shifts by $p_j$.
For either type of slot the four tangent entries sum to zero,
giving three independent entries. Together with the normal entry
they parametrize precisely the transverse vector or gauge quotient.

The symbol in these coordinates carries the factor
$\det(p_0,p_1,p_2,p_3,z)^k$. Thus normal potential factors minus
normal vector factors must total $k$. If $\sigma$ permutes vectors
and $\tau$ permutes potentials, the remaining polynomial transforms
by
$$
 \operatorname{sgn}(\sigma)^{k+1}\operatorname{sgn}(\tau)^k .
$$
Indeed permuting the five conserving momenta changes the four-row
wedge by the permutation sign. Assign each slot an index other
than itself or the label 5 for the normal entry. Relabel both slots
and indices simultaneously. Discard orbits with a negative
stabilizer and sum each remaining orbit with the displayed sign.
Signed averaging in characteristic zero spans every permitted
tensor even after imposing the tangent sum relations. Eliminating
the last tangent entry per slot and taking independent columns
therefore gives an upper bound before any shear or closure test.
The generic frame determines any polynomial symbol, since with a
potential last, the independent transverse vector incidences are
irreducible and the other waves are free.

| $v$ | $k$ | $d$ | Signed orbits | Dimension after tangent relations | Bound after shear tests |
|---:|---:|---:|---:|---:|---:|
| 4 | 0 | 3 | 44 | 13 | 1 |
| 4 | 1 | 8 | 19 | 6 | 6 |
| 2 | 1 | 4 | 66 | 22 | 1 |
| 2 | 2 | 9 | 18 | 8 | 5 |
| 2 | 3 | 14 | 0 | 0 | 0 |
| 0 | 1 | 0 | 9 | 3 | 0 |
| 0 | 2 | 5 | 9 | 3 | 0 |
| 0 | 3 | 10 | 1 | 1 | 1 |
| 0 | 4 | 15 | 1 | 0 | 0 |
| 0 | 5 | 20 | 0 | 0 | 0 |

The shear tests require equality with $z$ replaced by $z+p_i$
at 32 specified integral inputs. They suffice in particular to
eliminate the zero-derivative case. One can also see that case
directly since a determinant on the five symmetric potential
slots vanishes.

## Exact Ward minors

For the two remaining blocks use all columns **before** the
shear tests. Set $g=1$ for the rank calculation. At nonzero $g$
the coefficients with $4,2,0$ vectors can be rescaled by
$1,g^{-1},g^{-2}$ respectively, factoring out a common power
in each Ward equation. This applies over the Laurent series field
as well. Over power series the common coefficient of any solution
is regular since the four-vector vertex is nonzero.

Use six momenta given by the coordinate covectors and the negative
sum. With $n=5,3,1$ vector waves use the first $n$ slots for the
vectors. For each active odd slot $i$, leave the target slot $j$
in position, remove $i$, and insert with sign $(-1)^{i+1}$
$$
 p_j(u_i)c_j+c_j(u_i)p_i\quad\text{for a potential},\qquad
 p_j(u_i)u_j-p_i(u_j)u_i\quad\text{for an earlier vector }j<i.
$$
For a pair of potential waves insert the vector obtained by raising
their two wedged field strengths into the first slot with plus sign.
In all cases add their momenta. The vector sign agrees with the
usual bracket moved to the front, since reversing the bracket
changes sign and moving the new vector past $j$ slots contributes
$(-1)^j$. The extra volume in the fusion changes $k$ by one
between adjacent sectors.

The check evaluates 40 integer polarization tuples per $n$ and
per block. Only nonzero determinants of explicit square submatrices
are used to bound the solution dimension. For the first admissible
coordinate covector $z$ in each fused frame, the successive rank
increments in order $n=5,3,1$ are
$$
 (13,21,4),\qquad (4,9,1).
$$
For the last admissible coordinate they are
$(13,22,3)$ and $(4,9,1)$. Both choices give rank 38 on
$13+22+3$ lower columns and rank 14 on $6+8+1$ upper columns.
The intermediate counts can change because the tested column
space still includes tensors depending on the choice of $z$.
The upper first-choice minor is
$-613126293908382426678818808791040$.

In the basis order of the receipt both upper kernels have primitive
integer generator
$$
 (0,0,0,16,0,-16\ ;\
 0,0,-4,0,-16,0,0,4\ ;\ 1).
$$
On the complete generic-frame polarization bases its values equal
16 times the completed curvature vertex. The check uses
$4^4\,5=1280$, $4^2\,5^3=2000$ and $5^5=3125$ tuples,
with 9, 24 and 36 nonzero respectively. The existing
[full closure and non-exactness argument](../../explore/sugra-11d-qme/curvature-coupling/README.md#closing-the-vertex-under-the-cubic-differential)
supplies existence. Non-exactness survives inversion of $g$.
A primitive producing the weight-one term can only contribute
through the weight-preserving differential. A scalar in that
primitive would persist in the output. Without a scalar the only
option has three vectors and one potential, seven derivatives,
and $k=1$. Its four momenta span at most three directions, so a
single potential cannot supply the two required normal factors.
The independent minors supply uniqueness.
No assertion here concerns the separate $g=0$ specialization,
operators outside the holomorphic full-wedge sector or the
normalization of the physical quantum insertion.

From the repository root run

~~~sh
python3 -B notes/reviews/2026-12-13-curvature-rigidity.py
~~~
