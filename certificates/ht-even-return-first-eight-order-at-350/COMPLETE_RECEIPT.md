# Completed direct 6/7 pair strip and first-eight order for s>=350

For one shared direct36 monomial error vector of radius 10^-9, and hence the common physical twenty-coordinate perturbation radius 10^-1089, the direct paired checker proves d(Xi7−Xi6)/dδ<7 at the actual two positive upper roots throughout z in [3.63151,3.86287] and δ in [0,5/1344]. Exact closed adjacent equal z cells cover the full domain: EDGE.log covers 0,7; CENTRAL.log via CENTRAL_CHECK.py covers 4; INTERIOR.log covers 1,2,3,5,6. Only the preauthorized stages were run, all exited zero, and every cell passed both physical root face signs, both negative F_v guards, and the strictly negative shared affine numerator. See SCOPE.md for the exact own-row tilts and common primitive/coordinate treatment.

## High endpoint replacement and low-only first-six contrasts

The first-six finite comparison checkers use only (v,z,δ), with the two low row counts fixed. Their exact δ intervals are [0,15/394] for (1,2),(2,3), and [0,15/388] for (3,4),(4,5),(5,6). They have no high inverse count 1/s axis. Do not extrapolate the old fixed-three diagonal high-entry check, which did have a 1/400 axis. Instead use the published direct36 full tilted high chart with t<=1/64 and y in [2,4.2], and its h_t and h_tt local controls at y=z for t<=1/160.

In this chart the high raw source Xi(s,y)=s[h(1/s,y)−y] has Xi_y<=−s. At z, A<Xi(s,z)<A+15/s with 41/4<A<62/5. For every integer s>=350 the actual high entry thus obeys
  y_H <= z+Xi(s,z)/s < 3.86287+(62/5+15/350)/350 <3.9.
For the last inequality, 15/350<1/20 and (62/5+1/20)/350=249/7000<9/250; hence the bound is smaller than 3.86287+.036=3.89887. The low branches' individually verified endpoints and slopes apply throughout y in [2,3.9] and give Xi(r,z)<15 for r in {1,...,8}. At y=2 high exceeds A+s(z−2) while low is below 15+16(z−2), and at z high is below A+15/s<A+2/25 while low is greater than A+2/25 (indeed stronger for the first three). The difference is strictly decreasing over the common positive domain by high slope <=−s and low slope >−2r, with the high branch absent beyond its axis. Hence each such physical mixed crossing exists uniquely, is transverse, and lies below z. At the crossing, with δ=z−y,
  δ < (15−41/4)/(s−16) <= 19/1336,
which lies strictly inside both verified low contrast strips. Evaluating each low-only contrast at the target branch crossing proves all five first-six adjacent comparisons with no need to enlarge any earlier Bernstein tensor.

## Quantified last two comparisons

For row-seven and row-eight target crossings use the separately verified exact caps Xi(r,z)<A+5/4. The high and low slope comparison gives δ<(5/4)/(s−2r). Thus for r=7, δ<5/1344 and for r=8, δ<5/1336 at every s>=350. Integrate the completed direct two-row slopedifference bound <7 from zero to each target δ. This gives the strict early gaps at the respective comparison target:
  Xi(6,y_(7,s))−Xi(7,y_(7,s)) > 3089/100000−35/1344 = 2909/600000,
  Xi(7,y_(8,s))−Xi(8,y_(8,s)) > 2709/100000−35/1336 = 14903/16700000.
For each adjacent pair, the high-minus-lower-index difference is strictly negative at the target zero of the larger index; its absolute derivative is <7s/6 there and between the crossings, by the high chart |h_y|<1/6 for t<=1/160 and negative early derivative. Hence the reciprocal gap exceeds 6/(7s) times its early gap. Since reciprocal products are positive and less than 15, the gauge gap exceeds 2/(35s) times that early gap, and high raw monotonicity gives the common raw gap greater than 6/7 times the early gap. In particular:
  g_(6,s)−g_(7,s)>2909/(10500000s),    U_(6,s)−U_(7,s)>2909/700000,
  g_(7,s)−g_(8,s)>14903/(292250000s),  U_(7,s)−U_(8,s)>44709/58450000.

Together the first six and these two adjacent comparisons establish strict first-eight order in both physical gauge and common raw source for every common integer s>=350. No order for lower common s or additional fixed rows is claimed. U is an unnormalized crossing source, not a signed amplitude. Distinct rows are not independently perturbed.

Dependencies: published first-six low comparisons 15919167442e6ebe074949e9b1aca49c270deb8a and its first-three component; published quantitative high ratio-free and local curvature chart 48f814dfd11c47401e56006f31d0c5fc4a0899c6; fixed-row early endpoint and strengthened side checks; cap125 and exact fixed-gauge gap replays; the separately frozen complete 7/8 direct response receipt and its stage logs.
