# Adjacent actual K5 label with one changed moving angular kernel

In doubled Schwinger edge order 01,02,03,04,12,13,14,23,24,34,
start from 2244343341 at q=5/2, and let b=5−a. Make the degree-preserving
switch +1 on b_13 and b_04 and −1 on b_01 and b_34. The result is
a=3243333342, b=2312222213. The switch keeps every old doubled
degree eight; complete with b_i5=2. It changes only the half
moving edge yu=(1,3) to an ordinary edge; xy=(2,1) and xu=(2,3)
are still ordinary. In the fixed 0,e,∞ chart the A0-A3 spoke between
the two anchors does not contribute a moving angular factor; all
changed remaining powers modify only site weights. Exact strict proper
Schwinger and completed collision cut margins are respectively 1,2,
by the lightweight census below. With the earlier position
normalization the exact Schwinger factor is π^(3/2)/3 times J.

For the actual fixed chart, let h_ij be the hyperbolic shape distance
between moving planar sites, z_ij=exp(-h_ij), and µ the normalized
surface measure on transverse S³. Up to the shape-only factors
discussed separately below, the three genuine pair angular kernels
are now K_z(t)=(1-2zt+z²)^(-1), t=ω_i·ω_j. No beta phase identity
from the mixed half-edge case is reused. The Gegenbauer generating
series gives K_z(t)=sum_{k≥0} z^k U_k(t) at z<1. The S³ addition
theorem says U_k is the projection kernel of degree-k harmonics
divided by k+1: dimension (k+1)² and U_k(1)=k+1 fix the constant.
The exact integrated angular triple is therefore
  ∫ K_zxy(ω_x·ω_y) K_zxu(ω_x·ω_u) K_zyu(ω_y·ω_u) dµ³
     = Σ_{k≥0} n^k/(k+1) = −log(1−n)/n,
  n=z_xy z_xu z_yu.
Here the value at n=0 is 1. The operator trace follows by multiplying
the three commuting spherical projections and summing their ranks.
For a fixed separated shape all z<1 and the series converges uniformly
in angular positions, justifying the computation. Pair coincidences
have zero shape measure; the assigned original integral is convergent
by the strict completed cuts, not by formally setting n=1. The resulting
nonnegative series also permits monotone summation over the shape
domain. If angular factors are presented in the form
(cosh h_ij−ω_i·ω_j)^(-1), the shape factor for that edge is exactly 2z_ij,
since cosh h=(z+1/z)/2; the other position-to-hyperbolic site factors
are kept in the carrier. This is an exact angular elimination for an
actual adjacent label, not a claim that the remaining three-site shape
integration is elementary or already evaluated.

Finite check: python3 ht_mixed_K5_adjacent_all_ordinary_20261222.py
