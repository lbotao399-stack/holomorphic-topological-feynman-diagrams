# Completed direct shared 7/8 pair-response strip

For the same shared direct36 coefficient perturbation of radius 10^-9 (hence the common published physical twenty-coordinate max-radius 10^-1089), the exact two-row direct gate proves
  d/dδ [Xi(8,z−δ)−Xi(7,z−δ)]<7
throughout z in [3.63151,3.86287], δ in [0,5/1336], at the actual positive upper source roots. Eight closed adjacent equal z cells cover the full box. EDGE.log covers 0,7; CENTRAL.log from CENTRAL_CHECK.py covers 4; INTERIOR.log covers 1,2,3,5,6. All stages exited zero. Each cell verifies both rows' opposite bracket faces, strict negative F_v, and strict negativity of the common two-row numerator. The numerator is evaluated with one shared affine coefficient and parameter box, not as independent perturbations on the two rows. See SCOPE.md for the own-row tilts and the analytic 350 endpoint replacement.

## Crossing-order consequence, only for rows seven and eight

For s>=350 the verified full high chart gives Xi_s,y<=−s and, at z, A<Xi(s,z)<A+15/s with 41/4<A<62/5. In particular the high entry is below 3.86287+(62/5+15/350)/350<3.9 and the high-minus-early function for either fixed low row is positive at y=2, negative at z, and strictly decreasing throughout the common physical interval. Thus both crossings exist uniquely and transversely with y<z. This is a replacement for the prior 1/400 axis guard, not extrapolation of that boxed guard.

At the 8/high crossing, δ<(5/4)/(s−16)<=5/1336 follows from the exact cap Xi(8,z)<A+5/4, low slope magnitude <16, and high source Xi(s,z−δ)>A+sδ. The fixed-gauge early gap is >2709/100000. Integrating the directed pair response over [0,δ] shows
  Xi(7,y_(8,s))−Xi(8,y_(8,s)) > 2709/100000−35/1336 = 14903/16700000.
The high-minus-row-seven difference has slope magnitude <7s/6 on the interval between crossings, by the high chart and negative early slope. Hence the ordered reciprocal gauge gap exceeds 6/(7s) times this margin. Positive reciprocal gauges have product <z²<15; their gauge gap therefore exceeds 2/(35s) times this margin. Along the high branch the raw source slope is at most −s, so its common raw value gap exceeds 6/7 times the margin:
  g_(7,s)−g_(8,s)>14903/(292250000s),
  U_(7,s)−U_(8,s)>44709/58450000.
This holds for common physical integer s>=350 only. U is the common raw source, not a normalized source nor an amplitude. No r6/7 comparison or full first-eight order below 391 is asserted by this certificate.

Dependencies: published high chart/curvature in 48f814dfd11c47401e56006f31d0c5fc4a0899c6, the prior analytic endpoint replacement, exact row-seven/eight early endpoints and positivity, fixed-gauge limiting gap fraction, and the cap125 replay.
