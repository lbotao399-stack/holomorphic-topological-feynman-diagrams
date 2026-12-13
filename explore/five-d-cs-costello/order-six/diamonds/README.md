# Exact six-loop periods for two diamonds

The eight original graphs **418–425** exhaust the terminal graph made of two tetrahedra missing one edge each, joined by the two links between their degree-two vertices. The [assembly](assembly.py) checks this against the full 4,420-graph census. All eight geometric coefficients are integrated for arbitrary balanced sources. The [original square formula](direct.md) gives 418, and the [left contraction](left.md) and [right determinant](right.md) give 419–421. The other four follow from [parallel-pair exchange](../bubbles/README.md). All scalar periods reduce to [products of two completed tetrahedra](scalar.md).

## Physical contribution

In the normalization of the [order-six checkpoint](../README.md), the eight original graphs add the following coefficients after the determining divisor 64 and removal of the common heat factor $(\epsilon\pi\nu)^3$. Write $N$ for the defining representation dimension.

| Power of $N$ | Rational part | Coefficient of $\pi^2$ | Coefficient of $\pi^4$ |
|---:|---:|---:|---:|
| 0 | $13403/628689600$ | $-3727/558835200$ | $233/510935040$ |
| 2 | $42797417/150885504000$ | $-23672669/402361344000$ | $74771/24524881920$ |
| 4 | $903643/150885504000$ | $-3930433/3218890752000$ | $37/594542592$ |
| 6 | $0$ | $0$ | $0$ |

[The exact receipt](assembly.json) adds this table to the finite channels of the [six-vertex checkpoint](../six-core/assembly.json). The coefficient at $\pi^4$ is nonzero in this partial sum. The remaining graphs can change it. The full sixth-order counterterm remains open.

For 419 in the normalized frame of [the integration](right.md), the polynomial has the form $a(c^4+2c^3d)+bc^3$ with $a,b$ in the span of $\pi^3,\pi^5,\pi^7$. For 420 and 421 only $bc^3$ remains. Exchanging the first two slots sends $(c,d)$ to $(-c,d+c)$ and reverses each polynomial. The bracket product on 418 also reverses. Consequently every split graph $i+4$ for $418\le i\le421$ has geometric value $-2/3$ times that of $i$ at the same sources. The original color weights still belong to the individual graphs.

The tables for [418 and 422](scalar.json) and [the other six graphs](right.json) include all 192 original assignments. Their signed trace sum, with each original automorphism divisor applied once, passes 1,296 signed automorphism checks and equals the sum on the seven sparse placements. Subtracting those seven from the [reduced support](../color-spans/flags.md) leaves **37,755 requests on 4,131 targets**, with 96,557 nonzero rational coefficients, outside the mixed series. Including the [eight mixed requests on three targets](../six-core/two_series.md), **37,763 requests on 4,134 targets** remain pending finite evaluation.

Independent checks use a [second tetrahedral evaluation](../../../../notes/reviews/2026-12-13-diamonds.md) and [an alternate right determinant and tail integration](../../../../notes/reviews/2026-12-13-other-diamonds.md).

## Replay

Run from this directory with the repository Python dependencies and a C++17 compiler for the density rank checks. The first three commands reconstruct the archived sparse stream and may be omitted when that stream is available.

~~~sh
python -B ../bubbles/reduce.py --emit /tmp/htf-bubbles.jsonl
python -B ../color-spans/verify.py /tmp/htf-bubbles.jsonl --emit /tmp/htf-cut.jsonl
python -B ../color-spans/flags.py /tmp/htf-cut.jsonl --emit /tmp/htf-sparse.jsonl
python -B direct.py > /tmp/htf-diamond-direct.json
cmp /tmp/htf-diamond-direct.json direct.json
python -B left.py > /tmp/htf-diamond-left.json
cmp /tmp/htf-diamond-left.json left.json
python -B scalar.py --stream /tmp/htf-sparse.jsonl
python -B right.py --stream /tmp/htf-sparse.jsonl
python -B assembly.py /tmp/htf-sparse.jsonl --emit /tmp/htf-after-diamonds.jsonl
~~~

The final optional output contains the 37,755 surviving requests outside the mixed series, each retaining its original graph index, input placement and rank weights.

## Possible extension

The [assembly check](assembly.py) also finds 76 targets with four separately marked chains and a two-link cut placing two marks on each side. Closing the smaller side gives a tetrahedron. Closing the other yields 51 prisms, 18 complete bipartite graphs on two triples and seven graphs with a parallel closing edge. The two-link scalar factorization applies when the completed indices obey its strict inequalities. Extending the exterior contraction and verifying the scalar support of those 76 targets remain separate tasks.
