# Verification of the streamed seven-point periods

[Calculation](../../explore/circuit-general/bulk3-angular/wagner/double.md) ·
[Verifier](2026-12-13-wagner-stream.py) ·
[Receipt for 398](2026-12-13-wagner-stream-398.json)

## Checks on the input and the complete terminal stream

I used the [two inverse charts](2026-12-13-wagner-bare.md) on
the original ordered graphs. At two rational resistance assignments
the powers from the scalar archive give the same value as the fibre
integral computed from the original current determinant. I checked
the input charge sum, the strict cyclic subgraph inequalities,
the signs of the two powers at infinity and every multiplicity of
the sorted four spectator powers.

The solver eliminates the interior rows by rational divergence
equations. This review starts again at the terminal boundary of
that elimination. It verifies the system and residual counts, reads
each uncompressed row including its weight and newline into the
corresponding digest and reconstructs its symmetric seven-vertex
matrix. Every incident sum is sixteen. Every pair has power below
eight and every sum on a triple of vertices is below sixteen.
The check visits all 35 triples per row.

For zero link power I repeated the simultaneous four-anchor change
on the spectator and the two leaves, including the resulting
powers on the two variable distances. I evaluated every triangle
by the reflected coordinate or by exact Gaussian integration when a
power is nonpositive. The sums agree with the product plane at
two independent formal assignments. For a positive link and a
vacancy opposite a positive power I used the
[Gaussian endpoint expansion](2026-12-13-wagner-signed.md).
The three pin powers on both sides, including infinity, determine
one common order. I stored all contributions in temporary files,
retaining the complete 11-byte label. Within each file I summed
identical labels and compared the exact rational coefficient of
every resulting path. All remaining coefficients vanish.
The full bucket Laurent polynomials are also summed over the
rationals and compared with the final plane input.

## Independent integration of the squared and fourth powers

Let the fixed points be $0,e,\\infty$ with $|e|=1$.
A vacancy opposite $-m$ leaves a weight $|Y-Z|^{2m}$,
where $m$ equals zero, one or two. Write $x,r$ for the component of
$Y$ along $e$ and the length perpendicular to $e$. Use $y,s$
for $Z$. For each $m$ I took the scalar values
$$
 \\frac{((x-y)^2+(r+s)^2)^m+((x-y)^2+(r-s)^2)^m
 +28((x-y)^2+r^2+s^2)^m}{30}.
$$
These are the averages over the signed coordinate axes of the
15-dimensional transverse space. They have the same first two
angular moments as the continuous rotation average. I obtained the
shift coefficients by inverting an interpolation matrix over the
rationals, independently of the polynomial routine in the solver.
The monomials have degree $m$ in each of
$$
 (x^2+r^2,(x-1)^2+r^2,1),\\qquad (y^2+s^2,(y-1)^2+s^2,1).
$$
Each matrix uses the integer points $0\\le x\\le m$,
$1\\le r\\le m+1-x$, likewise for $y,s$. Invertibility is checked
by the exact inverse. Each monomial decreases the three direct
powers by the corresponding exponent vector.

For each resulting scalar factor I permuted the pins and exchanged
the integrated points to choose a positive triangle where possible.
I integrated that triangle and used the real Euler equations for
the second point. A zero link gives two beta integrals. When no
positive triple is available and the missing pins agree, the
Gaussian polynomial of a rational triangle leaves the same beta
integral. The common divisor $\\Gamma(8)$ is used once after the
two answers are multiplied.

## Two real Euler calculations per graph

I used the [additional cubic calibration](2026-12-13-wagner-cascade.md)
and the existing [real Euler verification](2026-12-13-wagner-bare.md).
For products and paths separately the linear combinations of
calibration equations must reconstruct every Laurent order before
evaluation. All negative orders must vanish. The finite coefficients
are compared with the total plane coefficients from the production
integrator. Finally I add the independently computed two-point
values and check all five channels.

This check uses the output of the divergence elimination and the
per-bucket Laurent polynomials. The intermediate sparse elimination
steps and the individual endpoint Laplacian steps are outside its
scope.

## Verified archives

Each record below counts all terminal contributions before combining
repeated labels. The last column is the exact floor after multiplying
the signed bare period by $10^{28}$ using the
[rational zeta bounds](2026-12-13-path-bare.md).

| Graph | Scalar terms | Terminal rows | Path coefficients | Product plane | Path plane | Floor |
|---|---:|---:|---:|---:|---:|---:|
| [398](2026-12-13-wagner-stream-398.json) | 1,320,555 | 15,735,947 | 3,796,848 | 17,527 | 28,785 | 419700482742340967 |

For 398 the two charts require 1,250 original determinant evaluations.
The smallest strict-cut margin equals one. There are 9,956,425
triangle products, 5,774,555 path contributions and 4,967 two-point
products. After grouping, the latter reduce to 895 weighted products
of 178 distinct scalar factors. Negative orders $-4$ through $-1$ on
the product plane and $-5$ through $-1$ on the path plane vanish
separately. The sum of both finite orders and the direct contribution
agrees in all five channels with [the production value](../../explore/circuit-general/bulk3-angular/wagner/398.json).

## Reproduction

For each graph use its own directory generated by the
[streaming driver](../../explore/circuit-general/bulk3-angular/wagner/streamed.py)
and the directory containing the original scalar JSON files.
Run from this review directory.

~~~sh
index=398
python3 -B 2026-12-13-wagner-stream.py --sources "$source" "$archive" | cmp - "2026-12-13-wagner-stream-$index.json"
~~~

Both terminal and endpoint files stay compressed except while
streaming. The optional `--cache DIR` stores the results of the
initial scans. A fresh replay without this option checks every
input again.
