# Exact full four-terminal ratio strip through t=39/100

Frozen for independent replay, no publication from this package. The new
closed band [19/50,39/100] meets the published previous closed global strip
at t=19/50, pin b37d7c071e9cd86da471bf648823facc78095916. No previous
density or source sign is transported past that edge.

- Physical ratio 1<b<=6/5. Scaled chart 0<delta=1-1/b<=1/26
  uses five fresh density leaves with edges 0,1/200,1/100,7/400,1/40,1/26.
  The canceled delta=0 analytical endpoint is not a physical claim.
  Both actual scaled source rectangles were freshly checked, with closed
  delta=7/400 seam. Their weight losses use the strengthened time-free
  tilted moment factors 61/40 and 31/20 rather than 8/5.
- Finite b in [26/25,6/5] uses all twelve adjacent closed density leaves
  with actual xL denominators (c<=1989/1625; no xL<=1 assumption).
  The source cover uses phase 18 through b=23/20, phase 12 thereafter,
  both closed at crossover, unchanged exact coefficients with new .57
  omission error proof. Smallest finite retained source lower >7708.
  The chart seam b=26/25 is shared exactly: 1-25/26=1/26.

The exact signed two-turn/Laplace argument
(e326245e52f32d3572334ba478e526bc3104806e), with both negative mass
dominances freshly established, gives G''<0 for G=exp(-xi)F.
The negative F(0) certificate
(1dccdb035e4f880cab302945e2853e5a2245a747) and eventual negative
right tail (d6904950635a75ce40f195b038f2db35d93fe335), together
with a strictly positive physical witness, give exactly two simple
positive real roots on each parameter point of the new band, and
no other real roots. The closed global previous/new time union
excludes the first real finite discriminant through 39/100 inclusive.
The first event is attained by the compact first-event theorem
(d6904950635a75ce40f195b038f2db35d93fe335; time cap 41/50), so the
lower bound is strict: T_*>39/100. The earlier independent upper
T_*<.8153 (2b123aae3b8222da25f0b8df1320835f7e4f2446) is unchanged.
No first-pin, local multiplicity or complex-root classification.

Receipt-only exact checks: audit_scaled.py, density_cover.py,
source_cover.py. Each checks its immutable log inputs. For independent
mathematical replay see the staged runner provenance.

Independent replay: all eleven fresh source, density, and omission checks exited zero and exactly matched the included receipts apart from wrapper EXIT lines. Each coverage audit passed. To replay, use the earlier SHA-pinned phase12/18 and scaled raw JSON files, and the SHA-pinned U polynomial for the finite error guard. The stand-alone checker scripts in this package receive those artifacts as path arguments. All phase signs are recomputed on the new closed bands.
