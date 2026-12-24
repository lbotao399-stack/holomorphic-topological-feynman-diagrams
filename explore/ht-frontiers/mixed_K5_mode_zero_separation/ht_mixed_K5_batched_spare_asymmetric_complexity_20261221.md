# Asymmetric height floors and one analytic spare batch break the cubic count

Physical fixed mixed scalar 2244343341, projected moving mode zero:
ordinary xy/xu and half yu. This note uses the already-verified
[positive spare-tail certificate](../mixed_K5_matched_spare_enclosure/ht_mixed_K5_finite_spare_ideal_split_two_sided_proof_20261221.md), the [quantitative expansion](../mixed_K5_matched_spare_enclosure/ht_mixed_K5_physical_spare_linear_quantitative_remainder_20261221.md), and the [asynchronous site box proof](ht_mixed_K5_asynchronous_intrinsic_cubature_20261221.md). It gives an
asymptotic count of outer evaluation locations, with one independently
replayed benchmark for the finite spare batch. It does not change an
archive endpoint or assert an explicit finite-tolerance global solve.

## Disjoint decomposition with two different floors

Use retained floor \(\epsilon_R\) at x and y and spare floor
\(\epsilon_S\le\epsilon_R\) at u. First batch the **entire** spare
region \(R_u<\epsilon_S\), with no retained restriction; then charge
the retained exterior \(R_u\ge\epsilon_S,\min(R_x,R_y)<\epsilon_R\)
by the already-certified positive retained rim bound (using the full
spare as its upper). Finally apply the disjoint accepted/rejected
compact chart partition only when all three separate floors hold.
This ordering is essential: a spare batch taken over all x,y is
not to be added to a compact integral or retained exterior which
already contains that spare region. No estimated difference of
overlapping uppers is used.

Use the new common cutoff profile
\(b(s)=a\min(1,(\epsilon_R/s)^\beta)\), \(0<\beta<1/4\).
Its logarithm is Lipschitz in \(\log R\) and any close pair has a
retained endpoint. For every rejected leaf, the existing proof
locates a pair at intrinsic distance \(O(b(R_i))\), where i was
its wider endpoint. Reassign the collision witness for the **charge**
to a retained endpoint in that pair, changing the radius by a
fixed constant via logarithmic height Lipschitz. (No two-spare
pair occurs.) The conditional positive ball charge is therefore
bounded by a constant times
\(\int_{\epsilon_R}^1 b(s)^2 ds/s\le a^2/(2\beta)\)
irrespective of the smaller spare height floor. Analytic accepted
charts and positive exponential-order quadrature as before.

Let \(A_R=\epsilon_R^{-1}\), \(A_S=\epsilon_S^{-1}\).
Initial triples and the set with no near pair cost \(O(A_R^2 A_S)\),
by the same chart-area argument at the different floors.
For each near pair in the asynchronous leaf count, choose the retained
site as the first conditioning endpoint; the other may be spare.
Cylinder radii are intrinsic distances, so the nearest pair and its
two b values are comparable even when only one of those sites has
the higher floor. With the exact third-site angular disc calculation
from the cold overlap audit, the third-site real-area integral is at
most \(C(A_k+1+\log(1/r))\) where k is the **actual** third site.
The exact pair radial comparison then gives per retained endpoint
\(C b(R_i)^{-2}(A_k+1+\log(1/b(R_i)))\).
Its area integral is
\(O(A_R a^{-2}(A_k+1+\log(1/a)+\log(1/\epsilon_R)))\).
There are only three candidate pair witnesses; the largest third
area \(A_k\) is \(A_S\) (the retained xy pair). Thus the total
outer cell count is bounded by
\[
 O\bigl(A_R^2 A_S+
 A_R a^{-2}\{A_S+1+\log(1/a)+\log(1/\epsilon_R)\}\bigr).
\]
The asynchronous last-split argument itself is unchanged: it compares
ancestor box diameters and local heights, not global floors.
Simply omitting the spare with its O(epsS) charge already yields
\(O(\tau^{-5/2}\sqrt{1+\log(1/\tau)})\) visited cells via
\(\epsilon_S\asymp\tau,\epsilon_R\asymp
\sqrt{\tau/(1+\log(1/\tau))}\), and \(a\asymp\sqrt\tau\).
This uses the true retained \(O(\epsilon_R^2\log(1/\epsilon_R))\)
bound rather than the limiting common-floor barrier.

## Batch the spare, then use the stronger asymptotic count

The separately proved physical spare expansion is
\(I_S(e)=8\pi\sqrt\pi e B+O(e^{19/13}(1+\log(1/e)))\),
with a finite geometric remainder constant. This gives a two-sided
mathematical approximation, not an omission; approximate full B to
error \(\tau/(C e)\), where C includes the fixed prefactor and a
chosen split of the tolerance. Take \(L=1+\log(1/\tau)\) and
\(\epsilon_S\asymp(\tau/L)^{13/19}\).
For a fixed valid sufficiently small multiple, the analytical
remainder is \(O(\tau)\). The other choices \(\epsilon_R,a\)
are as above. The larger contribution to the cell count is then
\(A_R a^{-2}A_S\), of order
\(\tau^{-83/38}L^{45/38}\), rather than the coarse product
\(A_R^2A_S\). Include at most \(O(L^6)\) Gauss outer locations per
accepted triple.

The B term is not a six-dimensional oracle. Its genuine integrand
is the two retained balanced profiles \(\nu_{3/2}\) and one ordinary
distance damping. Its rim is \(O(e_B^2\log(1/e_B))\) and its positive
intrinsic collision guard works as above. On the separated chart
its positive factor \(e^{-d}\) has uniform relative complex bounds:
for \(D=\cosh d\) use \(e^{-d}=1/(D+\sqrt{D-1}\sqrt{D+1})\);
the earlier \(O(dr+r^2)\) near-center and \(O(e^dr)\)
far estimates preserve the positive square-root branches for
complex perturbations smaller than c times the pair distance.
A two-site asynchronous count has coarse \(O(A_B^2)\), and
near-pair \(O(A_B a_B^{-2})\), since no third-site inverse radius
factor occurs. With two-site target \(t=\tau/\epsilon_S\),
\(A_B\asymp\sqrt{(1+\log(1/t))/t}\), \(a_B\asymp\sqrt t\),
and high-order quadrature, this gives only
\(O(t^{-3/2}(1+\log(1/t))^{9/2})\) outer locations,
strictly lower in its tolerance exponent than the compact triples.
Thus the combined certified asymptotic outer count is
\[
      O\!\left(\tau^{-83/38} L^{\,6+45/38}\right).
\]
The estimate is not an operational finite-\(\tau\) runtime bound:
the earlier matched spare remainder establishes finite constants
but does not package a sharp explicit universal outward constant.
Use finite directed spare enclosures (below) or choose independently
verified outward constants when actually allocating errors. Angular
kernel and bit work at individual outer locations are still separate.

## Small, rigorous finite batch benchmark (cold performed)

Pinned physical two-sided source
[two-sided replay](../mixed_K5_matched_spare_enclosure/ht_mixed_K5_finite_spare_two_sided_replay_20261221.cpp),
SHA 29da7614bc1f06781d3590b97c85275e42ba03dd01dc54ba7104a53c02326bd0.
Compiled unchanged with g++ -O3 -std=c++17 -fno-fast-math,
no arguments, EXIT0. For e=.0005 its reported physical directed
endpoints were .00028855393154781186 and .00038587001453232474.
Using deliberately outward decimal endpoints
[.0002885539315478,.000385870014534], the whole spare batch has
width .0000973160829862, about four times narrower than the same
certificate's omission-only interval [0,.000385870014534].
Moreover any omission-only width at this same cutoff is greater
than .0002885539315478 by the positive lower, so for a spare
allocation of .0001 the batch meets the budget while omission
cannot. This is an actual one-batch benchmark with exact full
retained support, not a central-slice extrapolation or a result
for an evaluated compact complement. No period endpoint changes.
