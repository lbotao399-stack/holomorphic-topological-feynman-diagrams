# Five full signed periods and a zero on the marked triangle core

In the [folded five-loop decomposition](fold.md) take core three
and the coefficient of the sixth power of the matrix size. Among
the 58 placements exactly five survive the bracket. Include all
orientation signs, denominators and the position factor $\pi$.
Leave out the common $1/(6\pi^3)$. Denote the resulting eleven-fold
projective integrals by $J_j$ in placement order.

The three negative and two positive integrals satisfy
$$
 \begin{aligned}
 -(J_{204}+J_{286}+J_{292})&>
   \frac{101925803722264360608150}{10^{30}}\pi,\\
 J_{232}+J_{295}&>
   \frac{4899345452549114616831}{10^{30}}\pi .
 \end{aligned}
$$
Each individual sign holds throughout the open cone. The sum of
the five densities changes sign, even after averaging over graph
automorphisms. Its sign change is simple on the explicit slice below.
The separate bounds alone do not determine the sign of the integral
of that sum.

## Signed polynomial certificate

Use the same [integer polynomial convention](cube_sign.md#two-integer-polynomials)
with edges now ordered
$$
 05,\ 06,\ 07,\ 14,\ 16,\ 17,\ 23,\ 25,\ 27,\ 34,\ 35,\ 46.
$$
An edge index starts at zero. For section $T_s=1$, marked set
$M$ and distinguished edge $d$, each density is
$$
 \frac{\pi\sqrt{T_d}\prod_{i\in M}T_i}
 {1596672000\,U^{15/2}}Q_j(T)\prod_{i\ne s}dT_i,
$$
where $U$ sums the 336 cotree monomials. The following counts
come from the [reconstruction](triangle_sign.json).

| $j$ | $s$ | $M$ | $d$ | Nonzero coefficients | Least nonzero | Greatest nonzero |
|---:|---:|---|---:|---:|---:|---:|
| 204 | 1 | 3,6,8 | 8 | 1,827,036 | −107673429600 | −257400 |
| 286 | 1 | 3,6,8 | 6 | 1,819,983 | −98713533600 | −257400 |
| 292 | 4 | 3,5,6 | 6 | 1,623,013 | −94162068000 | −257400 |
| 232 | 0 | 9,10,11 | 9 | 310,968 | 480600 | 3959722800 |
| 295 | 0 | 9,10,11 | 10 | 296,094 | 831600 | 6442464600 |

For the enumeration the [script](triangle_sign.py) computes both
side brackets on every input and checks equality before combining
three times one side with the direct bracket. It then swaps edge
$s$ with edge 11. Each surviving placement has three distinct marks,
a constant inserted column and the same three position weights
as on the cube. All edges occur on trees. Thus the cube proof of
homogeneity, integrality and degree applies verbatim. In particular
each $Q_j$ has total degree 22 and degree at most four in each edge.
The absolute sum of the determinant coefficients is 288 over
36 curvature choices, except at 292 where it is 512 over 60 choices.
The absolute signed prefactor is at most $3/16$ with denominator
dividing 32 in every case.

The [same field calculation](cube_sign.md#exhaustive-interpolation-and-uniqueness)
therefore gives the uniform grid bound
$$
 1596672000\cdot\frac3{16}\cdot512\cdot3\cdot(336\cdot5^5)^5 .
$$
Adding $2^{47}5^{33}$ still gives less than the product of the
three primes. The reconstructed coefficient streams coincide at
all three primes. This proves the signs of all 5,877,094 nonzero
integer coefficients. The script separately verifies the value at
unit lengths by the original rational position formula and the
[beta moment bound](cube_sign.md#a-quantitative-bound-over-the-whole-domain)
with $|Q_j|$ and section $s$ in each row. The two displayed
inequalities sum the corresponding lower integer floors.

## Exact sign change after symmetry

Set $T_0=T_1=T_5=T_8=x^2$ and all other lengths to one.
Each of the four graph automorphisms fixes this setting. Work in
the common section $T_9=1$. Removing the common positive density
$\pi/(1596672000\,U^{15/2})$ leaves the polynomial
$$
 P(x)=\sum_j Q_j(T)\sqrt{T_{d_j}}\prod_{i\in M_j}T_i
     =\sum_{i=0}^{27}c_i x^i .
$$
Here $x>0$. The [receipt](triangle_sign.json) records all 28
integer coefficients in ascending order, from $60250348800$
to $-2421355420800$. In particular $P(1)=-3378076672284720$.

To prove uniqueness by integer arithmetic, every coefficient of
$(2+2t)^{27}P(t/(2+2t))$ is positive. The constant coefficient of
$2^{27}P((1+t)/2)$ is positive and every higher coefficient negative.
The replay checks these statements by binomial expansion. Thus
there is no zero through $x=1/2$, and the second polynomial decreases
strictly on $t\ge0$. Rational substitution gives
$$
          P(96/173)>0>P(5/9).
$$
The unique positive zero is simple. Both signs persist on open
subsets of the full projective domain by continuity, also for the
averaged density.

## Replay

With the [folded stream](fold.md#replay-and-rank-scope), run from
this directory. The first command evaluates $15\cdot5^{11}=732421875$
grid points. The second uses the five cached streams, checks their
digests, and repeats the sign, moment and polynomial tests.

~~~sh
OMP_NUM_THREADS=2 python3 -B triangle_sign.py /tmp/fold.jsonl --cache /tmp/triangle | cmp - triangle_sign.json
python3 -B triangle_sign.py /tmp/fold.jsonl --cache /tmp/triangle --verify-cache | cmp - triangle_sign.json
~~~
