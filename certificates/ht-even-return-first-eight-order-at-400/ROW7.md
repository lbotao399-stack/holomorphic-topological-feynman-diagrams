# Completed row-seven response strip and comparison with row eight

For the same shared direct36 monomial error vector of radius 10^-9 (thus the common physical 20-coordinate max-radius 10^-1089), the actual row-seven positive upper branch satisfies 5<dXi(7,z−δ)/dδ<13 throughout z in [3.63151,3.86287] and δ in [0,1/300]. Eight closed equal adjacent cells give exact coverage without interpolation. the edge stage certifies cells 0 and 7; the interior stage certifies 1,2,3,5,6; the central stage, from the separate CENTRAL_CHECK.py, certifies 4. All three runs exited zero under their separate deadline and memory limits. Bracket, F_v, and both signed polynomial guards passed in every cell. Row eight's independently completed strip proves dXi(8,z−δ)/dδ<13 on the same physical parameter domain, with identical affine inputs and own-count tilt for that row.

## Signed finite comparison

Fix a common integer s>=400 and write y_(r,s)=1/g_(r,s), calling U_(r,s) the actual common raw source at the unique transverse upper-positive crossing. Row eight's crossing has δ=z−y_(8,s)<(5/4)/(s−16)<=5/1536<1/300 by the verified cap: the high source exceeds A+sδ and the row-eight source is below A+5/4+16δ on the relevant domain. The limiting raw gap Xi(7,z)−Xi(8,z)>27/1000 was verified by the fixed-gauge gap replay. By integrating the two signed slope bounds over [0,δ],
  Xi(7,y_(8,s))−Xi(8,y_(8,s)) > 27/1000−8δ > 23/24000.
Let D(y)=Xi(s,y)−Xi(7,y). It is strictly decreasing on the common positive interval, with |D'|<7s/6 by the verified high reciprocal-gauge chart and low negative slope. Since D(y_(8,s)) < −23/24000, its zero y_(7,s) is strictly smaller, with y_(8,s)−y_(7,s)>23/(28000s). Their positive product is less than z²<15, so
  g_(7,s)−g_(8,s) > 23/(420000 s).
Along the same high branch Xi_y(s,y)<=−s, hence
  U_(7,s)−U_(8,s) > 23/28000.
This is a shared-parameter comparison of raw source coordinates, not signed amplitude values. No row-six inference and no claim for s<400.

The mathematical dependencies are the completed row-eight strip, the fixed-y derivative gap replay (its 27/1000 row-seven/eight inequality), the cap replay for Xi(8,z)<A+5/4, the earlier verified existence and branch-slope properties, and the signed high chart pinned at 48f814dfd11c47401e56006f31d0c5fc4a0899c6.
