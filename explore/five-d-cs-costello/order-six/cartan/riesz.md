# Upper bound on the full six-interior term

Use the [one-corner normalization](disk_map.md). The coefficient in
the original interaction is recovered by the [triangle equation](../planar/triangle/README.md#disk-formula).
All signs in this calculation refer to the orientation **before**
taking absolute values.

**Result.** The leading powers of rank at orders six and seven
in the original cubic are both strictly negative. In the
[phase convention](../planar/README.md#1-the-coefficient-multiplying-one-cyclic-word),
$$
 \boxed{\quad
       10^{12} k_6^{\rm top}<-113651759,\qquad
       10^{12} k_7^{\rm top}<-25429483 .
       \quad}
$$
These signs are for the two full coefficients. No finite evaluation
of the last periods or sign for the lower powers of rank is implied.

The [integer calculation](riesz.json) uses 32,206,715 positive
and 88,337,340 negative terms after collection, on the 32 disks
below. It bounds their sum from above by $113224889/10^{14}$,
with every negative term on these disks discarded. Restoring
the other 65 supported disks gives
$$
 10^{20}T_6(1)
   < 10^6\cdot113224889 -25381732263765
       -10^7(1942+3141+2980+13730+4602)
   =87579206736235.
$$
Insert this into the [lower-order assembly](../planar/triangle/README.md#disk-formula)
and the [all-order odd identity](../planar/README.md).
$$
 \begin{aligned}
 k_6^{\rm top}
   &=T_6(1)/6 -\frac{3261482016059593}{1482902733312000000}
       +\frac{101866583257931}{482061079019520000}\pi^2,\\
 k_7^{\rm top}
   &=k_6^{\rm top} +\frac{50851}{40824000}
       -\frac{130727}{1114767360}\pi^2 .
 \end{aligned}
$$
Both collected coefficients of $\pi^2$ are positive, so substituting
$355/113$ for $\pi$ in each **collected** expression and rounding
up proves the displayed signs.

## Terms still needed

The [support and sign census](signs.md) leaves 97 disks. Of these
the [45 cut disks](height_upper.md) together satisfy
$$
         10^{20}\sum_{\mathrm{cut}} T[i]<-25381732263765 .
$$
On the 52 elementary disks we use the fifteen pointwise negative
signs and the following five proved upper bounds on full periods.

| Disk | Upper bound on $10^{13}T[i]$ |
|---|---:|
| [1153](signed64.md) | −1942 |
| [1333](signed1095.md) | −3141 |
| [1783](signed1095.md) | −2980 |
| [1151](signed1196.md) | −13730 |
| [1213](signed1196.md) | −4602 |

This leaves fourteen positive and eighteen changing densities.
The [integer lifts](atlas.md) give on each of these 32 disks
$$
 T[i]=\frac{1}{512\pi^3}\int\!
 \frac{\prod_{j=0}^5 r_j^2\,\mathcal F(D)}
      {(\det D)^{15/2}}\,d\Omega(r,H),\quad
 D_{jj}=r_j+\sum_{k} H_{jk},\quad D_{jk}=-H_{jk}\quad(j\ne k).
$$
Here we lowered the six vertex labels by three. In the matrix
$D$ the $e$ undirected edges of the interior graph have variables
$H_{jk}=H_{kj}>0$, with zero on nonedges. Give the additional
six edges to ground 6 the variables $r_j>0$. The projective
volume means ordinary Lebesgue measure with one variable fixed
to one. The determinant is the tree polynomial of this network.
All monomials of the collected numerator are integrable separately
by the [dilation argument](factorial.md#integrating-the-spoke-columns).

## Diagonal substitution and symmetries

Use $d_i$ for the independent diagonal entries of the matrix in
the lifted polynomial. First partition the monomials by their
six exponents on the ground edges, omitting the uniform increment
two. For a target vector $b$ and an input term
$c H^u\prod_i d_i^{k_i}$ the contribution at $b$ is
$$
 c H^u\prod_{i=0}^5
      \binom{k_i}{b_i}\left(\sum_j H_{ij}\right)^{k_i-b_i}.
$$
Skip a term if some $k_i<b_i$. The [implementation](riesz_orbit.cpp)
stores the lists of $(u,c)$ in a tree indexed by
$k_0,\ldots,k_5$. At a fixed level $i$ use Horner evaluation
in $\sum_j H_{ij}$, going from $k_i=4$ down to $b_i$. Multiply
the accumulated polynomial by this sum before adding the next
child times its binomial coefficient. This merges many terms
with opposite signs before expanding the other diagonal powers.

The group of vertex permutations preserving the interior edge
set acts on $H,r$ and fixes $\det D$, the volume and the common
factor $\prod_j r_j^2$. Thus *within a signed integral* one may
combine all coefficients on an orbit. An individual permutation
need not preserve the signed numerator. Find the group by testing
all $6!$ permutations. Use as targets only lexicographic minima
$r_*$ of ground-exponent orbits. For each group element $g$ form
$b_i=(r_*)_{g(i)}$, processing each distinct $b$ once. Relabel
the resulting interior polynomial by $g$. Finally sum on the
orbits of the stabilizer of $r_*$. Different permutations sending
$b$ to $r_*$ differ on the left by that stabilizer, proving
independence of the choices. A missing vector $b$ contributes
zero. Each nonzero orbit gives one signed integer and the value
of a representative integral. Retain only the positive integers
for the upper bound.

Five bits per interior exponent suffice since the total degree
in $H,d$ is $27-e\le18$. Hash collisions are resolved by comparing
the full keys. Let
$$
         V=\sum_{u,k}|c_{u,k}|\prod_i(1+\deg_H(i))^{k_i}.
$$
This is the sum of absolute coefficients on complete expansion
before any cancellations. All partial integer coefficient sizes
are bounded by $V$, since each retained monomial continues with
at least one term and every binomial coefficient is positive.
The implementation computes $V$ in signed 128 bits and checks
$V<2^{61}$ before expansion. This also bounds the absolute total
at the final collection, hence every signed coefficient calculation
fits in 64 bits. As a second check the positive coefficient sum
minus the negative magnitude sum agrees with the [independent
unit-length cubature](factorial.md#two-checks) on each disk.

## Positive integrals

On a retained monomial add one to every ordinary exponent to
obtain powers $a_e$ in logarithmic volume. The sum is
$(27-e)+12+(e+6)=45$. Apply the [Riesz inequality](riesz_mesh.md#the-bounds)
with $q=15/2$ to this monomial. For clarity the precise
tests used by the [integer recursion](riesz.cpp) are as follows.

* At a vertex with positive incident powers $a_i$, put
  $T=\sum_i a_i-q$. Require $0<T<q$. On pairs of neighbours
  choose $\beta_{ij}\ge0$, with sum $T$ and each
  $r_i'=a_i-\sum_j\beta_{ij}>0$.
* Delete the vertex, adding $\beta_{ij}$ to the power between
  each pair. Each positive new power must be below $q$. The new
  total decreases by $q$.
* At three vertices the powers $a,b,c$ are positive, strictly
  below $q$ and sum to $2q$. The final factor is
  $\prod_{x=a,b,c}\Gamma(q-x)/\Gamma(x)$, with repetitions
  counted. Indeed the last eliminated vertex has incident powers
  $a,b$ and a single pair of weight $T=q-c$. Its residual shapes
  are $q-b,q-a$.

A zero share just discards its summand in the denominator before
applying the arithmetic-geometric mean inequality. Thus the
unscaled bound is
$$
 \frac{\prod_{e}\Gamma(a_e)}{\Gamma(q)}
 \prod_{\text{first four deletions}}\!
 \left[
 \frac{\Gamma(T)}{\Gamma(q-T)}
 \prod_i\frac{\Gamma(r_i')}{\Gamma(a_i)}
 \prod_{\beta_{ij}>0}(\beta_{ij}/T)^{\beta_{ij}}\right]
 \prod_{x=a,b,c}\frac{\Gamma(q-x)}{\Gamma(x)} .
$$
Here the first product is over the original edges of the
seven-vertex network. The incident powers in brackets are taken
afresh at each deletion. No rule about the choice of the pairs
is needed beyond the displayed tests.

### Finding short certificates

All powers in the recursion are integers in units $2^{-10}$.
Try vertices in order of increasing incident sum, with pair
shares proportional to $a_i a_j$. For integer weights $w_j$
with sum $W$, round the cumulative sums of $T w_j/W$ to the
nearest grid point, then difference. If no order succeeds,
permit transfers of mass from a saturated star or vertex-subset
constraint to its complement. These preserve the sum by
distributing integral excess first by cumulative proportions
on the violating set and then uniformly on the complement.
Failing to find a valid chain of splits aborts the calculation.

For exceptionally large bounds a second search uses the
[electrical construction](riesz_mesh.md#why-a-simultaneous-choice-exists).
Specifically, if the upper base-two logarithm before the common
normalization, with the bit length added for the integer coefficient,
is at least $-26$, try seven iterations of
$c_{ij}\leftarrow a_{ij}/(qR_{ij})$. If the best logarithm is
still at least $-27$, use forty iterations and take the minimum
over successful deletion orders. The counts of these calls are
listed separately. For each step find resistance reciprocals by
star elimination, then renormalize all conductances together.
All are integer proposals. At a deleted vertex $v$ use positive
weights $1+\lfloor c_{iv}c_{jv}/C_{ij}\rfloor$, with $C_{ij}$
the proposed effective conductance for the pair. No convergence
of these iterations or accuracy of the resistance estimates
is assumed. Only the directly tested shares enter the bound.

### Directed arithmetic

With $N=2^{16}$, tabulate lower and upper integers enclosing
$N\log_2\Gamma(x)$ by 128-bit Arb, for the positive grid
points through $q$. For the entropy terms use the upper integer
for $N x\log_2 x$, assigning zero at zero. Subtract for
$N T\log_2 T$ its upper integer minus two, checked to be a
lower bound at every grid point. The equality of the shares'
sum with $T$ is tested in integers. Thus additions and
subtractions of the directed entries give an upper integer $y$
for $N$ times the base-two logarithm. Each entry has magnitude
at most $24N$, fewer than 200 occur, and all signed additions
fit in 32 bits.

Put $y=kN+j$, $0\le j<N$. Use the [upper power table](holder.py)
$P_j\ge2^{48+j/N}$ built by repeated upward square roots and
multiplications. For a positive coefficient $c$ accumulate
$\lceil c P_j\,2^{k+48}\rceil$, an upper bound in units $2^{-96}$.
The product before shifting fits in 110 bits. Every left shift
and accumulation is checked below $2^{120}$. The final integer
for a disk is divided by $2^{96}\cdot512(314159/100000)^3$
and rounded up to units $10^{-14}$. The rational inequalities
$314159/100000<\pi<355/113$ follow, for example, by bracketing
$16\arctan(1/5)-4\arctan(1/239)$ between consecutive partial sums
of the two alternating series through exponents 11 and 13.

## Replay

Use the [atlas](atlas.md) output directory with the compressed
factorial tables. The [driver](riesz.py) checks each uncompressed
digest and the signed unit value. A C++17 compiler with 128-bit
integer support, Python FLINT and the Zstandard command are needed.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B riesz.py /tmp/direct | cmp - riesz.json
~~~
