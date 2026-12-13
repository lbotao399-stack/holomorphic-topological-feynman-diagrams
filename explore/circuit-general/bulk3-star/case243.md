# A smaller determinant for graph 243

The earlier signed symmetry gives zero for the bare integral on graph
243. Its full first-current calculation still requires four independent
integrals. The [case record](graph_243.json) retains all 48 original
coefficients, including those determined by the source and automorphism
equations.

The determinant budget depends on the spanning tree. Choose original
edge indices
$$
0,1,2,4,7,8,9,10,11,13,15 .
$$
After matching the 24 rows to columns, the largest diagonal block in
the [sparse expansion](minor.py) has size 14. No coefficient vanishes
by a resource cutoff. The full numerator has 210,816 monomials.
The two original grounded-Laplacian checks and the zero bare integral
supply independent controls on the tree calculation.

The nonsingleton chains have ordered edge lists $(4,15,6)$, $(7,13)$
and $(8,14)$. The power of the Kirchhoff polynomial in the denominator
is $q=8$ for a bare term or $q=9$ for a first-current term. Each
surviving chain power is strictly smaller than $q$. Its Dirichlet factor
has denominator dividing $(q-1)!$. For an inserted segment resistance
the exponent of its chain increases once, giving the same factorial
bound at the increased denominator power. The script explicitly
checks every coefficient after multiplying by $((q-1)!)^3$.

The unsourced stars at vertices 0, 4 and 5 are eliminated in that
order. Each private triangle uses [the same perimeter division](transport.py)
as the other cases. The first and last moves each give a parallel pair.
For its positive integer powers $a,b$ with $a+b>q$, the multiplier
$$
(q-1)!\,B(q-a,q-b)
=\frac{(q-1)!(q-a-1)!(q-b-1)!}{(2q-a-b-1)!}
$$
is integral since $2q-a-b-1\le q-2$. Here $B$ denotes Euler's beta
function. The [small-memory evaluator](case243.py) combines the
parallel powers as soon as a complete triangle polynomial is divided.
The omitted common denominator $((q-1)!)^5$ is restored when summing
weighted periods on the complete five-vertex graph.

| Original edge | Source vertex | Chain-integrated numerator terms |
|---:|---:|---:|
| 12 | 9 | 1,527,344 |
| 12 | 10 | 1,351,180 |
| 14 | 9 | 1,920,061 |
| 15 | 10 | 402,599 |

All 142 original source and symmetry rows pass. Exactly 41 of the
48 coefficients are nonzero by the rational bounds in the audit.
Changing the cycle tree by replacing edge 10 with edge 12 and using
the original rational transfer in reverse star order gives the same
coefficient of source 10 on edge 15,
$$
\frac{245283866497}{677898392371200000}
+\frac{36226079}{36212520960000}\zeta(3)
-\frac{37577}{24908083200}\zeta(5).
$$

Use the same [dependencies](requirements.txt) and original level-eight
and level-nine period tables as the other cases. The commands below
recompute the full tensor and independently check the bare result by
reversing the stars.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -B case243.py
python -B case243.py --check-current
python -B review.py 243
```
