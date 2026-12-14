# Verification of the streamed seven-point periods

[Calculation](../../explore/circuit-general/bulk3-angular/wagner/double.md) ·
[Verifier](2026-12-13-wagner-stream.py) ·
[Receipt for 322](2026-12-13-wagner-stream-322.json) ·
[Receipt for 330](2026-12-13-wagner-stream-330.json) ·
[Receipt for 334](2026-12-13-wagner-stream-334.json) ·
[Receipt for 335](2026-12-13-wagner-stream-335.json) ·
[Receipt for 336](2026-12-13-wagner-stream-336.json) ·
[Receipt for 354](2026-12-13-wagner-stream-354.json) ·
[Receipt for 357](2026-12-13-wagner-stream-357.json) ·
[Receipt for 363](2026-12-13-wagner-stream-363.json) ·
[Receipt for 368](2026-12-13-wagner-stream-368.json) ·
[Receipt for 370](2026-12-13-wagner-stream-370.json) ·
[Receipt for 375](2026-12-13-wagner-stream-375.json) ·
[Receipt for 378](2026-12-13-wagner-stream-378.json) ·
[Receipt for 383](2026-12-13-wagner-stream-383.json) ·
[Receipt for 392](2026-12-13-wagner-stream-392.json) ·
[Receipt for 393](2026-12-13-wagner-stream-393.json) ·
[Receipt for 396](2026-12-13-wagner-stream-396.json) ·
[Receipt for 398](2026-12-13-wagner-stream-398.json) ·
[Receipt for 400](2026-12-13-wagner-stream-400.json) ·
[Receipt for 405](2026-12-13-wagner-stream-405.json)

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

Let the fixed points be $0,e,\infty$ with $|e|=1$.
A vacancy opposite $-m$ leaves a weight $|Y-Z|^{2m}$,
where $m$ equals zero, one or two. Write $x,r$ for the component of
$Y$ along $e$ and the length perpendicular to $e$. Use $y,s$
for $Z$. For each $m$ I took the scalar values
$$
 \frac{((x-y)^2+(r+s)^2)^m+((x-y)^2+(r-s)^2)^m
 +28((x-y)^2+r^2+s^2)^m}{30}.
$$
These are the averages over the signed coordinate axes of the
15-dimensional transverse space. They have the same first two
angular moments as the continuous rotation average. I obtained the
shift coefficients by inverting an interpolation matrix over the
rationals, independently of the polynomial routine in the solver.
The monomials have degree $m$ in each of
$$
 (x^2+r^2,(x-1)^2+r^2,1),\qquad (y^2+s^2,(y-1)^2+s^2,1).
$$
Each matrix uses the integer points $0\le x\le m$,
$1\le r\le m+1-x$, likewise for $y,s$. Invertibility is checked
by the exact inverse. Each monomial decreases the three direct
powers by the corresponding exponent vector.

For each resulting scalar factor I permuted the pins and exchanged
the integrated points to choose a positive triangle where possible.
I integrated that triangle and used the real Euler equations for
the second point. A zero link gives two beta integrals. When no
positive triple is available, put a nonpositive power of the
first triple at infinity. The missing pins of the two triples
are necessarily distinct. Indeed if both powers at infinity
were nonpositive, the two sums at the finite pins would total
at least $32-2h$, exceeding the strict bound $30-2h$ from the
two triples containing the link of weight $h$.

In this case write the first triple as $(a_0,a_1,-m)$ and the
other as $(b_0,b_1,b_2)$. The Gaussian polynomial of the first
triangle gives powers $a_i+h-8-j_i$ added to $b_i$ for $i=0,1$,
where $j_i\ge0$ and $j_0+j_1\le m$. The strict cuts give
$b_i+a_i+h-8-j_i\le7$. The two final exponents sum to at least
$16-b_2\ge9$, so both are positive and the remaining beta integral
converges. The common divisor $\Gamma(8)$ is used once after the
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
| [322](2026-12-13-wagner-stream-322.json) | 95,490 | 1,838,250 | 463,783 | 16,461 | 23,192 | 11111157491026041 |
| [330](2026-12-13-wagner-stream-330.json) | 275,794 | 8,869,314 | 2,230,808 | 16,792 | 30,323 | −344596099041957274 |
| [334](2026-12-13-wagner-stream-334.json) | 107,983 | 5,328,927 | 1,358,516 | 17,115 | 28,717 | 149259098759465452 |
| [335](2026-12-13-wagner-stream-335.json) | 101,834 | 4,994,396 | 967,070 | 17,505 | 22,984 | −3935130565123377 |
| [336](2026-12-13-wagner-stream-336.json) | 275,931 | 10,436,154 | 2,321,198 | 17,397 | 28,725 | 109195044877219712 |
| [354](2026-12-13-wagner-stream-354.json) | 1,253,715 | 16,900,464 | 4,340,151 | 17,479 | 30,184 | −68955874431958346 |
| [357](2026-12-13-wagner-stream-357.json) | 293,028 | 3,117,466 | 510,196 | 16,554 | 29,332 | −23632171555821648 |
| [363](2026-12-13-wagner-stream-363.json) | 239,219 | 23,920,693 | 4,993,456 | 17,262 | 32,101 | −220167311316585366 |
| [368](2026-12-13-wagner-stream-368.json) | 168,188 | 3,672,700 | 813,029 | 16,799 | 37,422 | −163805863010076216 |
| [370](2026-12-13-wagner-stream-370.json) | 103,604 | 5,027,305 | 973,437 | 17,505 | 22,984 | 2534800792856620 |
| [375](2026-12-13-wagner-stream-375.json) | 480,257 | 10,801,254 | 2,587,449 | 16,795 | 30,325 | 31076684424002291 |
| [378](2026-12-13-wagner-stream-378.json) | 112,279 | 7,438,368 | 1,426,058 | 16,225 | 35,280 | 104632315453731843 |
| [383](2026-12-13-wagner-stream-383.json) | 77,561 | 2,731,075 | 660,404 | 16,640 | 32,463 | −72348333381906084 |
| [392](2026-12-13-wagner-stream-392.json) | 1,760,889 | 34,227,726 | 9,504,807 | 17,559 | 28,885 | −110140158454598979 |
| [393](2026-12-13-wagner-stream-393.json) | 321,477 | 23,522,139 | 5,183,740 | 17,225 | 34,739 | −37706909785086194 |
| [396](2026-12-13-wagner-stream-396.json) | 1,817,415 | 16,561,977 | 4,477,872 | 16,857 | 38,115 | 61359042216329315 |
| [398](2026-12-13-wagner-stream-398.json) | 1,320,555 | 15,735,947 | 3,796,848 | 17,527 | 28,785 | 419700482742340967 |
| [400](2026-12-13-wagner-stream-400.json) | 317,979 | 2,459,736 | 403,484 | 16,583 | 22,283 | 203100962939939319 |
| [405](2026-12-13-wagner-stream-405.json) | 1,359,627 | 21,712,468 | 5,551,434 | 17,580 | 28,624 | −35370774509739150 |

For 322 placement one, the two charts pass in 2,500 original
determinant evaluations. The minimum strict-cut margin is one.
I checked all 463,783 path coefficients, 2,062 fourth moments
and 15,763 second moments. Together with the 49,004 ordinary
two-point terms the direct sector has 15,103 grouped products
on 441 distinct factors. Negative orders $-4$ through $-1$ on
products and $-5$ through $-1$ on paths cancel separately.
With the direct addition the five finite coefficients agree with
[the production value](../../explore/circuit-general/bulk3-angular/wagner/322.json).

For 330 the two charts pass at 2,500 original determinant evaluations.
The 15 spectator classes have minimum strict-cut margin one,
as do the terminal records. All 2,230,808 path coefficients agree.
The ordinary two-point terms and signed-axis moment calculations
give 21,994 grouped products on 386 distinct scalar factors.
Independent real Euler integration cancels the orders $-4$ through
$-1$ on the products and $-5$ through $-1$ on the paths. Their
finite orders and the direct products sum to the
[reported value](../../explore/circuit-general/bulk3-angular/wagner/330.json)
in all five channels.

For 334 the two charts pass at 2,500 original determinant evaluations.
The 11 spectator classes have minimum strict-cut margin one,
as do the terminal records. All 1,358,516 path coefficients agree.
The ordinary two-point terms and signed-axis moment calculations
give 11,194 grouped products on 373 distinct scalar factors.
Independent real Euler integration cancels the orders $-4$ through
$-1$ on the products and $-5$ through $-1$ on the paths. Their
finite orders and the direct products sum to the
[reported value](../../explore/circuit-general/bulk3-angular/wagner/334.json)
in all five channels.

For 335 both charts pass in 2,500 original determinant evaluations.
The 17 spectator classes contain 432 terms with paired sum $-1$.
The minimum strict-cut margin is one. All 967,070 collected path
coefficients pass. The 18,050 ordinary two-point terms and
2,025 second moments yield 3,066 products on 226 factors.
The real Euler equations cancel orders $-4$ through $-1$ on
products and $-5$ through $-1$ on paths separately. Including
the direct terms gives [the production value](../../explore/circuit-general/bulk3-angular/wagner/335.json)
in all five channels.

For 336 the two charts pass at 2,500 original determinant evaluations.
The 18 spectator classes have minimum strict-cut margin one,
as do the terminal records. All 2,321,198 path coefficients agree.
The ordinary two-point terms and signed-axis moment calculations
give 13,217 grouped products on 406 distinct scalar factors.
Independent real Euler integration cancels the orders $-4$ through
$-1$ on the products and $-5$ through $-1$ on the paths. Their
finite orders and the direct products sum to the
[reported value](../../explore/circuit-general/bulk3-angular/wagner/336.json)
in all five channels.

For 354 the two charts require 1,250 original determinant evaluations.
Both the input and terminal strict-cut margins have minimum one.
The terminal rows split into 10,510,804 triangle products, 6,384,631
path contributions and 5,029 two-point products. The last sector
gives 934 grouped products with 178 different factors. All 22
compressed path buckets agree coefficient by coefficient. The
product and endpoint Euler equations cancel negative orders
$-4$ through $-1$ and $-5$ through $-1$, respectively. The five
finite coefficients, including the two-point sum, agree with
[the production value](../../explore/circuit-general/bulk3-angular/wagner/354.json).

For 357 the two charts pass in 500 original determinant evaluations.
The 293,028 inputs have minimum paired sum three and minimum
strict margin one. I recovered all 510,196 path coefficients
from 752,714 contributions. With 2,364,752 product terms these
exhaust the stream. The real Euler equations cancel orders
$-4$ through $-1$ on products and $-5$ through $-1$ on paths
and give [the production value](../../explore/circuit-general/bulk3-angular/wagner/357.json)
in all five channels.

For 363 the two charts pass at 500 original determinant evaluations.
The 25 spectator classes have minimum strict-cut margin one,
as do the terminal records. All 4,993,456 path coefficients agree.
The ordinary two-point terms and signed-axis moment calculations
give 578 grouped products on 194 distinct scalar factors.
Independent real Euler integration cancels the orders $-4$ through
$-1$ on the products and $-5$ through $-1$ on the paths. Their
finite orders and the direct products sum to the
[reported value](../../explore/circuit-general/bulk3-angular/wagner/363.json)
in all five channels.

For 368 both charts pass with 500 original determinant evaluations.
All 168,188 scalar terms have positive paired sum and the
minimum strict margin is one. The 2,463,875 products and
1,208,825 path contributions exhaust the terminal rows. The
real Euler integrations cancel orders $-4$ through $-1$ on products
and $-5$ through $-1$ on paths. The finite orders sum to
[the production value](../../explore/circuit-general/bulk3-angular/wagner/368.json)
in all five channels without a separate two-point contribution.

For 370 the two charts pass at 2,500 original determinant evaluations.
The 17 spectator classes have minimum strict-cut margin one,
as do the terminal records. All 973,437 path coefficients agree.
The ordinary two-point terms and signed-axis moment calculations
give 3,066 grouped products on 226 distinct scalar factors.
Independent real Euler integration cancels the orders $-4$ through
$-1$ on the products and $-5$ through $-1$ on the paths. Their
finite orders and the direct products sum to the
[reported value](../../explore/circuit-general/bulk3-angular/wagner/370.json)
in all five channels.

For 375 the two charts pass at 2,500 original determinant evaluations.
The 18 spectator classes have minimum strict-cut margin one,
as do the terminal records. All 2,587,449 path coefficients agree.
The ordinary two-point terms and signed-axis moment calculations
give 23,248 grouped products on 402 distinct scalar factors.
Independent real Euler integration cancels the orders $-4$ through
$-1$ on the products and $-5$ through $-1$ on the paths. Their
finite orders and the direct products sum to the
[reported value](../../explore/circuit-general/bulk3-angular/wagner/375.json)
in all five channels.

For 378 the two charts pass at 1,000 original determinant evaluations.
The 28 spectator classes have minimum strict-cut margin one,
as do the terminal records. All 1,426,058 path coefficients agree.
The ordinary two-point terms and signed-axis moment calculations
give 815 grouped products on 190 distinct scalar factors.
Independent real Euler integration cancels the orders $-4$ through
$-1$ on the products and $-5$ through $-1$ on the paths. Their
finite orders and the direct products sum to the
[reported value](../../explore/circuit-general/bulk3-angular/wagner/378.json)
in all five channels.

For 383 placement one, the two charts require 1,000 original
determinant evaluations. The seven spectator classes contain
290 terms with paired sum $-1$. The minimum strict margin is one.
All 660,404 collected endpoint coefficients pass. The 14,037
ordinary two-point products and 2,435 second moments yield
2,851 products of 362 distinct factors. The real Euler equations
cancel orders $-4$ through $-1$ on the products and $-5$ through
$-1$ on the paths. All five finite coefficients after the direct
addition agree with [the production value](../../explore/circuit-general/bulk3-angular/wagner/383.json).

For 392 the two charts require 1,250 original determinant evaluations.
The input and terminal strict-cut margins have minimum one.
The 18 spectator classes include 841 original terms with paired
sum $-2$, of which 185 have two negative powers. All 7,192
fourth-moment contributions and 51,881 second-moment contributions
pass the signed-axis interpolation test. With 194,004 ordinary
two-point products these yield 23,594 grouped products of 411
distinct factors. All 22 compressed path buckets pass coefficient
comparison. The real Euler equations eliminate orders $-4$ through
$-1$ on products and $-5$ through $-1$ on paths. All five finite
coefficients agree after the direct addition with
[the production value](../../explore/circuit-general/bulk3-angular/wagner/392.json).

For 393 the two charts pass at 500 original determinant evaluations.
The 28 spectator classes have minimum strict-cut margin one,
as do the terminal records. All 5,183,740 path coefficients agree.
The ordinary two-point terms and signed-axis moment calculations
give 1,040 grouped products on 204 distinct scalar factors.
Independent real Euler integration cancels the orders $-4$ through
$-1$ on the products and $-5$ through $-1$ on the paths. Their
finite orders and the direct products sum to the
[reported value](../../explore/circuit-general/bulk3-angular/wagner/393.json)
in all five channels.

For 396 both charts pass with 1,250 original determinant evaluations.
The 18 spectator classes include 1,083 original terms with a
zero paired sum. The minimum strict-cut margin is one. The
9,836,170 triangle products and 6,721,455 path contributions
give two real Euler integrations. All 22 path buckets pass
coefficient comparison. The product and path integrals cancel
negative orders $-4$ through $-1$ and $-5$ through $-1$ respectively.
The remaining 4,352 two-point terms give 698 grouped products
of 177 distinct factors. After this direct addition all five
finite coefficients agree with
[the production value](../../explore/circuit-general/bulk3-angular/wagner/396.json).

For 398 the two charts require 1,250 original determinant evaluations.
The smallest strict-cut margin equals one. There are 9,956,425
triangle products, 5,774,555 path contributions and 4,967 two-point
products. After grouping, the latter reduce to 895 weighted products
of 178 distinct scalar factors. Negative orders $-4$ through $-1$ on
the product plane and $-5$ through $-1$ on the path plane vanish
separately. The sum of both finite orders and the direct contribution
agrees in all five channels with [the production value](../../explore/circuit-general/bulk3-angular/wagner/398.json).

For 400 the two charts pass in 500 original determinant evaluations.
The fifteen spectator classes have minimum input paired sum three.
The terminal records have minimum paired sum one and minimum
strict margin one. All 403,484 collected endpoint coefficients
agree. The two real Euler integrations cancel orders $-4$ through
$-1$ on products and $-5$ through $-1$ on paths, and their finite
orders sum to [the production value](../../explore/circuit-general/bulk3-angular/wagner/400.json)
without a separate two-point correction.

For 405 both charts pass with 1,250 original determinant evaluations.
The least strict-cut margin of either the scalar inputs or the terminal
rows is one. The sixteen spectator classes contain 333 input terms
with paired sum $-2$, including 73 with both powers negative.
For the direct sector I checked all 1,894 fourth moments and
17,704 second moments by signed-axis interpolation. Together with
82,634 ordinary two-point products they reduce to 14,397 groups
on 412 distinct factors. Every endpoint coefficient in all 22
buckets agrees. Negative orders $-4$ through $-1$ on the product
plane and $-5$ through $-1$ on the path plane cancel separately.
The five finite coefficients after the direct addition agree with
[the production value](../../explore/circuit-general/bulk3-angular/wagner/405.json).

## Eleven and twelve input powers

The independent [packing replay](2026-12-13-wagner-packing.py)
loads the full JSON and compares it to each streamed record in
input order within its spectator class. A 20-byte record has
twelve power bytes and a signed eight-byte coefficient. Each
power belongs to $1,\ldots,7$, so the last byte is zero precisely
for an eleven-power input. The checks cover both signed limits,
overflow in both directions, incorrect widths, powers zero and eight,
and missing or excess final delimiters.

For the seven vertices I reconstructed all finite weights as
$8-\alpha$ on supplied edges, zero elsewhere, and the six powers
at infinity by imposing all incident sums equal to sixteen. The
weight before divergence reduction includes the integer input
coefficient times $\prod_e(7-\alpha_e)!$. Every ordered seed agrees
with the unpacked solver result. This covers 168,188 rows of graph
368 and 77,561 rows of 383 in each of its two placements, hence
323,310 checks. Only placement one of 383 is used for the period.
The [receipt](2026-12-13-wagner-packing.json) records counts and
packed digests by spectator class. From the directory of this note
with both scalar files in the source directory run

~~~sh
python3 -B 2026-12-13-wagner-packing.py "$source" | cmp - 2026-12-13-wagner-packing.json
~~~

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
