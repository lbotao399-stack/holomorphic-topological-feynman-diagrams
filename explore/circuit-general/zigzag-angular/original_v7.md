# Complete historical inputs on seven vertices

[original_v7.py](original_v7.py) reconstructs the scalar input polynomials
for the three seven-vertex cores. Each of the eleven edges is an original
edge. There is no series simplex to integrate. Each archived pair
$[\alpha,c]$ contributes

$$
 c\,\frac{\prod_{e=0}^{10}t_e^{\alpha_e-1}}{U(t)^7},
 \qquad \sum_{e=0}^{10}\alpha_e=35,\qquad 1\le\alpha_e\le5.
$$

The [historical census](../fiveloop/source_rank/check.py) generates the
two source components with seed $1000+\mathrm{index}$ and uses the last
vertex as root. The replay regenerates the ordered edges independently
via the sorted network conversion, checks the root and singleton chain
order, and records an explicit isomorphism from each
[listed skeleton](../fiveloop/skel5.json) to the historical graph.
In the labels of the actual census the following decompositions apply.

| Graph | Hubs | Ladders in path order and their centres | Other edges |
|---:|---|---|---|
| 66 | $6,1,4$ | $1$–$3$–$2$–$4$ with centre $6$, $1$–$5$–$0$–$6$ with centre $4$ | $1$–$6$ |
| 67 | $4,0,1$ | $0$–$3$–$2$–$1$ with centre $4$ | independent stars at $5,6$, each joining all three hubs |
| 68 | $0,3,6$ | $3$–$1$–$4$–$6$ and $3$–$2$–$5$–$6$, both with centre $0$ | $3$–$6$ |

A ladder includes its two edges from the centre to the internal path
vertices. All powers are preserved in the original edge order in the
archives, regardless of any subsequent choice of hubs.

## Reconstruction and exact checks

Use the [reciprocal polynomial](../series-fibres/RECIPROCAL.md) of degree
twenty in eleven conductances. Its per-edge degree is four. The
[linear minor](../twistor-linear-height/README.md) supplies the strict
height bound for every coefficient. With the gauge exponent restored by
homogeneity, the resistance powers are five minus the corresponding
conductance exponents. Hence the degree of the resistance numerator is
$11\cdot4-20=24$.

| Graph | Interpolation nodes | Nonzero coefficients | Largest absolute coefficient |
|---:|---:|---:|---:|
| 66 | 3,274,035 | 921,867 | 3,114,024 |
| 67 | 3,588,753 | 1,148,861 | 6,141,344 |
| 68 | 3,832,529 | 779,612 | 996,072 |

The full reciprocal lower set is sampled in blocks of 100,000 points.
The multivariate Newton conversion still uses the entire lower set.
The three residue arrays are kept as signed 32-bit entries, each in
$[0,p-1]$ for its prime $p<2^{31}$. Reconstructing only the union of
indices occupied in one or more arrays loses no nonzero coefficient.
Indeed the modulus

$$
 2147483647\cdot2147483629\cdot2147483587
 =9903519940736477367306812281
$$

exceeds twice every proved height bound in the [receipt](original_v7.json).
An integer in that range with zero residue at every prime must vanish.
The replay checks the complete support, evaluates the polynomial at a
fresh conductance point for each prime, and compares with an original
current sample. It also checks the strict convergence margin on every
proper cyclic subset for every nonzero scalar monomial.

Two grounded-Laplacian evaluations test the current minor prefactor.
A further test on an entire affine line uses the receipt's base and
slope resistances. Since the current minor has 24 rows with homogeneous
linear entries, its restriction to this line has degree at most 24.
The original determinant including its exact prefactor equals the
reconstructed polynomial at all integers from zero through 24. This
proves equality everywhere on the line. The full multivariate result
uses the complete interpolation and the height inequality.

## Replay

From this directory with the dependencies of the reciprocal sampler, run

~~~sh
python -B original_v7.py --output /tmp
~~~

This rebuilds each input, checks the full receipt and writes one compressed
JSON file per graph if absent. The optional argument --index 67 selects
a single graph. The optional --checkpoint argument takes a temporary
directory for local intermediate residue arrays. Checkpoint paths include
the geometry, sampling and interpolation fingerprint. The replay verifies
the stored array digests and off-grid values. Omit that argument to
regenerate every sample. The portable archive digests use SHA-256 of
the uncompressed JSON in sorted-key compact form.
