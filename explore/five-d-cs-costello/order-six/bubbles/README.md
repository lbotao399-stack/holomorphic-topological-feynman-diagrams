# Exchanging the two insertions on a parallel pair

At six loops, redistributing the two bivalent vertices of a parallel
pair removes **705** of the remaining **42,139** source requests.
The physical detector now requires **41,434** geometric integrals on
**4,165** graphs. The original detector still contains the contributions
of all 4,368 unsolved graphs. The identity expresses 203 of them through
others already in the sum.

## Identity for arbitrary balanced sources

In the [original oriented chain order](../census/graphs_10.json),
consider two parallel paths directed from the same first vertex to the
same last vertex. Denote by \(K_{22}(p,q)\) the signed geometric
integral when each path has two edges, with momentum \(p\) on the first
and \(q\) on the second. Denote by \(K_{13}(p,q)\) the integral with a
direct first edge and three edges on the second path, with \(p,q\) in
that order along the second path. Keep every other source and edge
fixed. Before color multiplication and division by the automorphism
order,

\[
\boxed{K_{22}(p,q)=-\frac13\big(K_{13}(p,q)-K_{13}(q,p)\big).}
\]

The calculation holds for any fixed finite word of original
holomorphic currents on edges **outside** this pair. The scalar
weights used in the sixth-order detector correspond to the empty word.
The [internal-current transformation](words.md) extends this formula
to all original edges, including all four edges of the pair.

### Local network coordinates

Write \(R_1,R_2\) for the two path resistances. Write
\(R=R_1R_2/(R_1+R_2)\) for their parallel resistance and
\(u=R_2/(R_1+R_2)\) for the share of the first path.
For the two shapes use the following four original resistances.

| Shape | Edge resistances in order | Tail domain |
|---|---|---|
| \((1,3)\) | \(R_1,(1-m)R_2,(m-n)R_2,nR_2\) | \(0<n<m<1\) |
| \((2,2)\) | \((1-m)R_1,mR_1,(1-n)R_2,nR_2\) | \(0<m,n<1\) |

Let \(Y\) be the total entering current and \(Z\) the current entering
the first path. Summing the voltage drops on both paths gives
\[
 M=mp+nq,\qquad
 Z=u(Y+M)-m_1,\qquad
 m_1=\begin{cases}0 &(1,3),\\mp &(2,2).\end{cases}
\]
Indeed the common voltage drop is \(R(Y+M)\), and the total current at
the far end is \(Y+p+q\). At fixed \(R\), the outside network and all
its currents depend on the tails only through \(M\) and on the two
sources also through \(p+q\). They are independent of \(u\).

### Why the rest of the diagram can be arbitrary

Take the first cycle around the parallel pair and choose all remaining
cycles from the reduced graph, lifting crossings by the second path.
For homogeneous cycle variations the two path currents are \(Z,Y-Z\).
The quadratic form of the pair is
\[
 R_1Z^2+R_2(Y-Z)^2
 =\frac{R}{u(1-u)}(Z-uY)^2+RY^2 .
\]
Thus in the sheared frame the cycle metric consists of the scalar
\(h=R/(u(1-u))\) and the reduced graph metric, denoted by \(G\).
Write \(e\) for the fixed row giving the through current on cycles
of the reduced graph. Transform the differential of the original
metric into this frame. Its diagonal blocks are \(dh,dG\) and
its upper off-diagonal block is \(-h\,du\,e\).

Use the [cycle Pfaffian and holomorphic current forms](../../../ht-families/verify/vcore.py).
In the two-form matrix made by multiplying the metric differential,
inverse metric and metric differential, the lower block is
\(dG\,G^{-1}dG\), since \(du\wedge du=0\). Its first row off
the diagonal is
\[
 -dh\wedge du\, e-h\,du\wedge eG^{-1}dG
 = h\,du\wedge\left(\frac{dR}{R}e-eG^{-1}dG\right).
\]
Every Pfaffian term uses this row exactly once. Division by the square
root of the determinant therefore gives all share dependence in the
topological form through
\[
 \sqrt{R}\,\frac{du}{\sqrt{u(1-u)}} .
\]
This argument uses only the shear and the one distinguished cycle,
so the remaining metric may contain further parallel pairs.

To see the current differentials directly, let \(C\) be the original
cycle matrix, \(t\) the times, and \(y\) one component of the original
currents. At fixed injections Kirchhoff conservation gives
\(dy=C^{\mathsf T}dI\), where \(I\) consists of independent loop currents.
Differentiating \(C\operatorname{diag}(t)y=0\) yields
\[
 C\operatorname{diag}(y)\,dt
 =-C\operatorname{diag}(t)C^{\mathsf T}dI .
\]
The two holomorphic blocks therefore cancel the inverse square of
the Gram determinant in the original density. The shear has determinant
one. For each holomorphic component the current differential in the first
row is \(dZ-u\,dY\). In the product with the preceding form its
\(du\) term drops out, leaving \(u\,dM-dm_1\).
Consequently the two components together supply
\[
 [pq]\,dm\wedge dn
 \begin{cases}
 u^2 &(1,3),\\
 -u(1-u)&(2,2),
 \end{cases}
\]
where \([pq]\) is the determinant of the momenta. The remaining
forms can no longer use either tail differential. All other dependence
on the tails agrees for equal \(M\) and \(p+q\).
The finite extra current words specified above also have this property.
The original absolute-convergence hypotheses are preserved by such
words because each original current is bounded by the finite tree
currents.

### Orientation and exact factor

Fix the projective scale on an unchanged positive edge outside the
pair. There are two signs when comparing the signed top-form densities.
With variables \((R_1,R_2,m,n)\), the two Jacobian determinants in
the table are \(R_2^2\) and \(-R_1R_2\). The change from a common
lifted cycle basis to the positive original basis also has opposite
signs. Indeed the holomorphic blocks use the square of the orientation
sign and the Pfaffian uses it once. This latter sign can be read from
the determinant of the grounded incidence rows followed by the six
cycle rows. [reduce.py](reduce.py) checks the reversal for **all 221**
single moves, expanding a common core basis in each original edge
ordering. The two sign changes cancel. No external alternating sign
or color change is applied at this step.

On \(m>n\) the remaining integral for \((2,2)\) is the one for
\((1,3)\) times the signed share ratio. On \(m<n\) exchange \(m,n\)
and \(p,q\) simultaneously. This preserves \(M\) and \(p+q\), and
reverses \([pq]\). The signed share ratio is
\[
 \frac{-\int_0^1 \sqrt{u(1-u)}\,du}
 {\int_0^1 u^2\,du/\sqrt{u(1-u)}}
 =\frac{-\pi/8}{3\pi/8}=-\frac13 .
\]
This proves the displayed identity, including the collinear case.
Before integrating, the ratio of the two original signed scalar
densities on \(m>n\) is exactly
\(-((1-u)/u)(R_2/R_1)=-1\).
On \(m<n\) the ratio to the exchanged density is \(+1\).
[test_local.py](test_local.py) compares the nineteen-edge grounded
currents and original Pfaffian construction through the resulting
scalar densities. It checks the Gram determinant and these signs in
**62 nonzero comparisons** across all 26 core and move-count cases,
including both exchanges for double moves.
The [records](test_local.json) list the original and target graph IDs.

## Reassembling the detector

The complete census has 211 graphs with one such move and 5 with two.
Each target after both possible moves already occurs in the census
with the same oriented vertex labels. The
[exact reduction receipt](reduction.json) lists all replacements.
On the integrated [ladders](../ladders/README.md), both replacements
agree independently with the old geometric integrals on all 24
permutations of a balanced input with no zero bracket.

Start with the [signed source orbits](../../../../notes/reviews/2026-12-13-six-loop-orbits.md)
and omit graphs 0, 1 and 2 already integrated. Multiply the old
polynomial weights by the source orbit size divided by the **original**
automorphism order. For every move distribute these weights with
multipliers \(-1/3,+1/3\) to the two target assignments. A second
move makes four terms. Bring each assignment to its target representative
using the signed geometric automorphism and the determinant-six source
exchange. The target automorphism order does not divide this coefficient
again. Exact addition gives 103,823 nonzero rational rank coefficients.
Every redistributed term lands among the previously required requests.
All 41,434 surviving requests have a nonzero combined polynomial weight.
The individual remaining geometric periods may still vanish.

Run from the repository root with the project Python dependencies.

```sh
python explore/five-d-cs-costello/order-six/bubbles/test_local.py
python explore/five-d-cs-costello/order-six/bubbles/reduce.py --emit /tmp/six-loop-requests.jsonl
```

The second command rebuilds the original stream, verifies its hash,
checks all replacements and compares [reduction.json](reduction.json).
Omit the output option for verification alone. Each compact output line
contains the original target graph index, the ordered source permutation,
and a list of pairs of rank exponent and signed rational coefficient.
The heat factor and the final determining divisor remain external.
