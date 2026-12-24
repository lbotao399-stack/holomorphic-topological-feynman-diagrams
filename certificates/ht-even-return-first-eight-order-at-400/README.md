# Completed row-six response strip and first-eight finite crossing order

All statements share the same direct36 monomial errors of radius 10^-9 and hence the same physical 20-coordinate max-radius 10^-1089. On z in [3.63151,3.86287] and δ in [0,1/300], row six satisfies dXi(6,z−δ)/dδ>5 on the actual positive upper branch. The exact replay covers all eight adjacent closed z cells: edges 0 and 7, interiors 1,2,3,5,6, and the independent central check for cell 4. All stages exited zero. Every cell verifies the upper-root opposite faces, F_v<0, and the strict lower signed response control. The previously completed row-seven both-sided strip gives dXi(7,z−δ)/dδ<13 on the same parameter strip.

Fix common integer s>=400, let y_(r,s)=1/g_(r,s), and let U_(r,s) be the common raw source at the unique transverse positive upper crossing. At the row-seven crossing let δ=z−y_(7,s)>0. There Xi(s,y)>A+sδ from positive high curvature at z and the uniform high slope Xi_y<=−s. On the early branch the cap Xi(7,z)<A+5/4 and slope Xi_y in (-14,0) give Xi(7,y)<A+5/4+14δ. Hence δ<(5/4)/(s−14)<=5/1544<1/300.

At the limiting entry the independent exact comparison gives Xi(6,z)−Xi(7,z)>3/100. Integrate the signed strip slope bounds from 0 to δ to get
  Xi(6,y_(7,s))−Xi(7,y_(7,s)) > 3/100−8δ > 79/19300.
The signed difference Xi(s,y)−Xi(6,y) is strictly decreasing on the relevant common positive branch, with derivative magnitude below 7s/6. It is below −79/19300 at the row-seven crossing, so its zero y_(6,s) is smaller and
  y_(7,s)−y_(6,s) > 237/(67550s).
Positive y_(6,s)y_(7,s)<z²<15 and the high raw branch slope at most −s now give
  g_(6,s)−g_(7,s) > 79/(337750s),
  U_(6,s)−U_(7,s) > 237/67550.

Join this new neighboring pair to the independently completed 7>8 result and the published first-six chain. For each common integer s>=400, the first eight mixed crossings are strictly ordered both in gauge and in common raw source:
  g_(1,s)>g_(2,s)>g_(3,s)>g_(4,s)>g_(5,s)>g_(6,s)>g_(7,s)>g_(8,s),
and identically for U. The U values are actual shared raw crossing coordinates, not signed amplitudes. This joins results under one common perturbation; it gives neither s<400 nor additional fixed-row or arbitrary pair orders.

Dependencies: published first-six chain 15919167442e6ebe074949e9b1aca49c270deb8a; high signed chart 48f814dfd11c47401e56006f31d0c5fc4a0899c6; count-seven/eight early endpoint proof, the fixed-y modulus gap replay and cap125 replay; the companion row-seven and row-eight proofs in this package.

Replay in each of the three row directories: `python3 -B CENTRAL_CHECK.py 1/1000000000`, `python3 -B check.py 1/1000000000 edges`, and `python3 -B check.py 1/1000000000 interior`. The proof asserts the exact signed guards; printed decimal approximations are not used. Each stage was independently replayed. The [row-seven comparison](ROW7.md) and [row-eight upper strip](ROW8.md) close the last adjacent pair.
