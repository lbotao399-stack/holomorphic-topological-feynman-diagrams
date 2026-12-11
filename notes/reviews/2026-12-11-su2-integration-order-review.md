# Independent review of the exact su(2) integration rearrangements

This internal AI review was performed separately from the implementation
on 11 December 2026. It concerns the two new integration modules
[`suffix_w_integrated.py`](../../explore/physics/6d-nilpotency/matrix_cycle/order_five_su2/suffix_w_integrated.py)
and
[`suffix_triangle_integrated.py`](../../explore/physics/6d-nilpotency/matrix_cycle/order_five_su2/suffix_triangle_integrated.py),
their wrappers, and their relationship to the unchanged original
`calculate.py`, `path_sum.py` and `path_integral.py`. It gives no external
peer-review or score credit.

## Moving the local integral in w

The original conditional suffix depends on the advanced left source
\(uX+vb\), on the remaining source labels and on the remaining jet
columns. It is independent of the local variable \(w\). The whole
\(w\)-dependence therefore lies in the original local density

\[
-(1-w)^2\det(X,b,Y),
\]

the specified finite monomial in the original incoming current
\(wY+uX+vb-X-b\), and the original spoke-jet factors in
\(-(1-w)Y\).
The new module expands in the same incoming-current powers and integrates
each local coefficient over \(0<w<1\) before multiplying the suffix.
This is exact linearity and Fubini for a finite polynomial on the
original compact integration region. The sign, Jacobian factor,
current powers and limits are unchanged. The subsequent integration
over \(0<u<v<1\) is the original one.

## Integrating the full triangle by homogeneous degree

For a suffix polynomial homogeneous of degree \(h\) in the original
left source, substitution of \(uX+vb\) gives \(v^h\) times its
evaluation on \((u/v)X+b\). The degree-\(k\) part in \(X\) after
translation by \(b\) consequently carries \(u^kv^{h-k}\).
Multiplication by the local triangle monomial \(u^rv^s\) gives exactly

\[
\int_0^1dv\int_0^vdu\,
u^{k+r}v^{h-k+s}
=\frac1{(k+r+1)(h+r+s+2)}.
\]

All degrees are nonnegative, with \(0\le k\le h\), so both denominators
are positive integers. The implementation retains every homogeneous
degree and every translated degree, and multiplies the entire local
coefficient polynomial afterwards. The full left-source polynomial
is retained until the same source evaluations prescribed by the
original physical functional. The bounded caches change storage only;
the full moment cache and all unique transfer keys are retained.

The reviewer independently compared this transfer with the literal
two-variable antiderivative in the original triangle. The controls use
all 84 source monomials of degree at most six, all sixteen pairs
\(0\le r,s\le3\), and the three source vectors in the receipt:

\[
84\cdot16\cdot3=4032.
\]

All 4,032 full polynomial identities passed over exact rational
arithmetic. This replay was run during review; it does not merely
read the author's Boolean certificate. The arbitrary-degree statement
is the displayed homogeneous identity, rather than extrapolation
from these finite controls.

## Complete permutations, colors and physical assembly

Both modules have the same source-choice recurrence as the original
`path_sum.py`: source label 0 stays at its designated output, while every
other remaining source label is chosen with its deletion parity.
Every unused original jet column is chosen with its deletion parity
at the same alternating spoke. At order five this is the entire

\[
6!=720\quad\text{source assignments},\qquad
5!=120\quad\text{jet-column assignments}
\]

for each surviving placement. The special spoke, the terminal source,
the original path orientation and the final source-order parity are
unchanged. Exact zero local integrals do not discard a source or jet
assignment.

The wrappers replace only the scalar integrator imported by the
unchanged physical `calculate.py`. That file still performs both
original color contractions, the component signs, rooted weights and
the full composition assembly. The new fourth-order JSON objects were
compared in full against the original `order4.json`; both are exactly
equal, including all 44 composition entries and every retained field.
This review compared those complete objects without rerunning the
long fourth-order scalar calculation.

The completed w-first fifth-order archive has all 148 compositions,
4,116 exact physical-color checks and 240 component-sign checks. Its
two surviving G5.28 placements have the same fully alternating scalar
integral

\[
-\frac{5354719408911241855561}{10452908777472000000000}.
\]

Their original colors, component signs and rooted factors give

\[
Q_0Q_5=
\frac{5354719408911241855561}{10452908777472000000000},
\qquad
Q_5Q_0=
-\frac{5354719408911241855561}{10452908777472000000000}.
\]

The reviewer independently checked the arithmetic of every archived
composition and their zero sum, the two placement records, and their
720/120 permutation counts. After the separate complete fifth-order
triangle-order integration finished both placements, the reviewer
compared the two full archives byte for byte. They are identical,
including all 49 graph rows, all 148 compositions and all retained
placement statistics. Every source and archive hash in the separate
`integration_order_comparison.json` receipt was also checked.
Their common SHA256 is
`7b858bc2a8005abd277ab6a3d7026ee71193c142de1f15d039b44d0a20c3333f`.
The reviewer ran the bounded 4,032-polynomial transfer comparison
and the full archive comparison; the separate full scalar integrations
were run by the implementing agent.

## Scope

The rearrangements are exact implementations of the unchanged physical
functional and retain all its original source and input-jet assignments.
The result is the complete fifth-order square on the specified real
su(2) soft-ghost functional. It is additional direct physical-color
evidence; it is not a universal direct evaluation for all finite jets
or all Lie algebras. It does not settle the separate ten-dimensional
anomaly-class problem, and it does not close all of B4 or B5.

Reviewed integration-module SHA256 values:

```text
suffix_w_integrated.py        bff38ec9f0e8fda2b63af6c88a025d80b898d439a22b448e0838ebabd9aec072
suffix_triangle_integrated.py 4af749f119561c9fb09e134cb34a9de51f957a20a89e75be189ad0dfb9034fd9
```
