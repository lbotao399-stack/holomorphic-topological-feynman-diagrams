# No-triples and strict crossing order from count 240

For the fixed-exterior physical family, every pair s>r≥240 has its unique transverse upper-source crossing in a common narrow critical-gauge strip. For any three counts r<s<q in this range, the reciprocal crossing gauges obey y_(r,s)<y_(r,q)<y_(s,q), with reverse order in g. In particular no three such branches meet in g∈(.2,.5). The broader ratio-free uniqueness cutoff 64 is unchanged; no convexity assertion is made for 64≤r<240.

Use the spontaneous upper root h(t,y) of the affine source polynomial H, with t=1/r, y=1/g, z=z_H and raw continuation Xi(r,y)=r[h(1/r,y)−y]. Work on |y−z|≤eta=1/3000 and t≤tau=1/240. The already accepted count-64 chart provides a unique analytic simple h over a larger y range, indexed by a continuous auxiliary count which is physical only at integer values. The local fourth-derivative argument below proves h_tt>0.25268 on the stated strip. Since Xi_rr=t³ h_tt, this is the positive raw count curvature needed at crossing.

At t=0 and h=z, substitute the exact limiting root relation for A7 after multiplication by z^7. Carry y=z+e as the same exact affine z symbol plus |e|≤eta, and keep all named accepted signed source primitives. Sixty-four exact z cells bound h_t, h_tt, h_ttt by implicit derivatives and an affine reciprocal, with initial intervals (10.53966,12.10989), (13.82306,23.71972), and (−551.30274,82.07931), respectively. No separate A/F input transcript is used.

## Signed local Gronwall majorant

Bootstrap v=h_t in (10.25,12.4) and j=h_tt in (0,38). Since h begins at z, these v bounds force h in the tilted local chart h=x+lambda t, lambda=(10.25+12.4)/2, with x∈[z_lo−(lambda−10.25)tau,z_hi+(12.4−lambda)tau]. Every H partial is differentiated in original coordinates before that substitution. Exact Bernstein bounds the denominator −H_h there strictly away from zero. In the fourth implicit derivative identity, retain the following signed polynomials in v before bounding:
  G(v)=H_tttt+4H_ttth v+6H_tthh v²+4H_thhh v³+H_hhhh v⁴,
  J(v)=6(H_tth+2H_thh v+H_hhh v²),
  K(v)=4(H_th+H_hh v).
The numerator is G + J j + 3H_hh j² + K k for k=h_ttt. The checker transforms signed coefficient intervals to Bernstein in v on [10.25,12.4] and bounds the three groups, then combines with 0≤j≤38. In particular it retains the cancellation in K rather than adding absolute coefficient magnitudes. These give |k'|≤M+c|k|. The exact rational degree-20 exponential Taylor polynomial with a geometric tail yields the integrated bounds
  |j(t)−j(0)| ≤ |k(0)|(exp(ct)−1)/c + M(exp(ct)−1−ct)/c².
The resulting strict bounds are 0.25268<j<37.29010 and 10.38133<v<12.26822. A first-exit argument closes the putative caps uniformly. The float transcript is diagnostic; all decisions use rational signs.

For a pair secant the exact divided difference is z−y−tu D, with D a nested positive average of h_tt and 0<D<19 on each strip face. Hence |tu D|<19/240²=19/57600<eta, which gives opposing signs at the strip faces. The count-64 theorem ensures the pair secant has only one zero on the common-gauge chart. At this localized crossing y<z and h_t>0, so both sources are strictly positive. All pair crossings for these counts lie in the one convexity strip. At a fixed y, strict convexity of Xi in real count orders short secants and makes the long secant their strict weighted average. As the secants decrease in y and have their unique zeros in the same strip, this proves the strict order and excludes triple meetings.

Replay: PYTHONDONTWRITEBYTECODE=1 python3 certified.py | cmp witness.log -
Standard-library portable exact affine JSON, no raw grid, moment build, external transcript, or quadrature.
