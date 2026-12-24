# Actual vertex support and interior-ray witness

At the zero vertex O of the imaginary-ray split cube, the row exponents (i,j,k,l,m,n,p,q) are attached to (ax,by,z,a(1-x),b(1-y),1-z,U,V). Since U is exactly homogeneous quadratic and V(O)=T=-iE is nonzero, radial order of a literal row is i+j+k+2p. A hash-pinned scan of the 15,842 full rows gives minimum nine, attained by 332 rows, all with p=0. Thus the actual numerator has radial order at least nine irrespective of signed cancellation. This is enough for vertex radial integration after angular extension; there is no vertex radial pole at the evaluation point.

At the three spherical octant corner axes, the angular vanishing orders are at least the respective minima of j+k+p, i+k+p, i+j+p, all equal to five. Each U angular normal zero is simple there. The resulting absolute angular integrability needs no angular subtraction on those three directions. These are lower bounds for the actual numerator, not claims of exact order after summation.

At A=1,E=1/2, h=2/3, the interior U-zero ray is (1,h,1) before normalization. The exact literal signed degree-nine coefficient there is P+Q M, where M is the same fixed angular Euler master, and
```
P = 1873/737280 - (7673/5160960)i
Q = (-6799 + 1957 i)/1720320 .
```
To reproduce, evaluate each of the 332 degree-nine rows by a^(i+l)(bh)^j b^m T^q times its signed coefficient and project its channel onto the rational and master coefficients. The change from this ray representative to a unit direction only multiplies the degree-nine coefficient by a nonzero positive factor. Both P,Q are algebraic and Q is nonzero. The earlier compatible-branch Hermite–Lindemann argument for M=sqrt(T) asinh(1/sqrt(T)) at T=-i/2 proves M transcendental. Therefore the actual order is exactly nine radially and zero in the angular normal direction at this ray and anchor. For each sufficiently small fixed positive radius the numerator is nonzero there, and the unweighted absolute angular integral diverges. This is not a universal statement of zero angular order at all parameter choices.

In the interior angular patch use the transported branch and exact homogeneous normal coordinate U(omega). It is independent of r. Separate angular Taylor subtraction against a smooth localized test gives possible angular poles lambda=7/2-k, k a nonnegative integer; none is at zero. The radial measure after factoring the numerator order is r^(m-9+2lambda) dr for |U|^lambda, m>=9, so it is locally integrable near lambda=0. The independent common chart and the smooth bounded V factor permit the angular continuation before radial integration with no log residue from the vertex radius itself. The same local argument applies after complement reflection with suitably exchanged regulator and transported branch. No statement about global scalar branch or a chosen physical contour follows.

Replay:
```sh
python ht-h2-vertex-angular-support-replay.py ht-h2-full-T-edge-signed-rows-2026-12-22.tsv
```

Use the authenticated plain TSV obtained by decompressing the sibling full numerator certificate's `full_T_signed_rows.tsv.gz`. Independent replay passed both the literal row support summaries and exact interior-ray projection.
