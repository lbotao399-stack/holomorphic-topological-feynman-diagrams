# Strict top-pair order for the original q=5/2 Schwinger periods

Write E,B,A for physical J/4 of 1344344331, 2334343332 and
canonical 2244343341 respectively. On the verified positive centered
physical carrier r=(2,5/2,5/2), set Y=s_u−s_y. The moving y/u
reflection pairs the B tilt to cosh(Y/2) and the E tilt to cosh(3Y/2).
Exactly,
 cosh(3Y/2)−cosh(Y/2) = cosh(Y/2)[exp(Y)+exp(-Y)−2].
The bracket is even and nonnegative. Consequently E−B may be integrated
as the original unsymmetrized B weight times that bracket. The same
statement holds for each physical spectral mode, because the reflection
preserves the actual ordinary/ordinary/half-edge paired angular kernel.
This is a new positive difference, not a reused estimate of the old B
integral. A lower of mode zero alone is a lower of the full difference.

In the signed rational t chart, exp(s)=(1+t)/(1-t). For t-bin indices
a≤b out of N, the lower endpoint of the larger exp(s) divided by the
upper endpoint of the smaller is num/den where num=b(N-a-1),
den=(N-b)(a+1). Both indices are those of the y,u pair; their θ/ψ
partner bins are left untouched. If num≤den no sign-separated weight
is claimed and zero is assigned to the bin. Otherwise R+1/R−2 is
increasing for R≥1, so the exact weight lower is (num−den)²/(num den).
This bin factor is independent of subsequent conditional moment
averaging and can multiply its nonnegative kernel lower downward.
The Node generator checks the pinned source hash, uses actual B rows
(2,2),(3,2),(2,3), uses the pure J/4 prefactor, and inserts the
factor only at the physical y-u pair in a separately named outer
side variable. No signful expression is fed into the positive dot.
The baseline cell median and directed Jensen machinery are unchanged.

Replay:
  python3 ht_mixed_K5_top_pair_exterior_positive_gap_generate_20261222.py selected.cjs
  timeout 30s node selected.cjs 24 10 1

Generated SHA 8618848333bb68cceff4d948715b50057e3e759e9d105fd81471ca4dbe2d8fd9.
Generator SHA c9b3be8d1c1a08fd4e8736f6e7cbfb2976e0383c012d4047af1d68ad4dde7a93.
Run EXIT0, 5.854 s observed, raw mode binary64 .00039074669601490633.
The Fraction replay of outward physical conversion gives E−B>.55700627637485.
Add this only once to the existing B lower .565838237718020;
E>1.122844514092870. The original Gamma-factor ratio E/A is 4/π,
and A<1.324806965306444191. Thus I_E>I_A strictly (π<22/7 suffices).

Together with the previous centered moment and conformal comparisons,
the four distinct pinned original Schwinger orbits are strictly ordered:
  I(2334343332) < I(3234342342) < I(2244343341) < I(1344344331).
No ordering of the two corresponding normalized top position periods is
asserted from this recomposition.
