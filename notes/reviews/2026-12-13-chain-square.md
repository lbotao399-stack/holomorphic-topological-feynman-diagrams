# Deleted chain and exterior square on graph 112

The [independent test](2026-12-13-chain-square.py) checks both
reductions in [the exterior square](../../explore/circuit-general/bulk3-angular/chain_boundary.md).
The identity $m_e m_f=Bp_{ef}-Aq_{ef}$ follows by differentiating
the bilinear inverse entry of the metric along the single chain
column. The derivative is the negative of its product through
that column. For a second check of the two factors in the square,
the middle resistance fraction has second moment $15/28$.
The remaining scale integral is
$$
      \int_0^\infty\frac{R^8\,dR}{(A+BR)^{10}}
                       =\frac1{9AB^9}.
$$
This gives $5/84$ on $(Bp-Aq)/(AB^9)$.
Restoring the $R$ integral on the first term gives $10/21$
since $\int R^7(A+BR)^{-9}\,dR=1/(8AB^8)$ on the same range.

For the interior term the [Euler recurrence](2026-12-13-cube298-euler.md)
on all 14212 plane rows gives
$$
 -\frac{215867883804241}{73213026376089600000}
 -\frac{223104712969}{28245766348800000}\zeta(3)
 +\frac{1345039}{112086374400}\zeta(5).
$$
For the boundary start from all 81622 terms after the first star.
The two degree-two vertices 6 and 7 merge slots $(3,5)$ and
$(4,6)$ by the ordinary beta integrals, giving slots 10 and 11.
The resulting wheel has hub 3 and rim $1,2,5,4$. Cross the
successive rim edges and the spokes to their second endpoints,
then use the [dual wheel computation](2026-12-13-twistor-wheels.md)
at level nine. The 1245 histograms give
$$
 -\frac{31880483188867}{2815885629849600000}
 -\frac{657391747}{21727512576000}\zeta(3)
 +\frac{1387931}{30177100800}\zeta(5).
$$
The [receipt](2026-12-13-chain-square.json) compares the individual
channel triples and their final signed combination. Pass the same
directory as in the main computation.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B 2026-12-13-chain-square.py "$archive" | cmp - 2026-12-13-chain-square.json
~~~
