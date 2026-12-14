# A mixed-parity wheel on core 32

For the [undeformed paired detector](periods.md#1-combined-answer)
we evaluate 66 distinct monomials on core 32 through all four
position and fourteen length integrations. In the ordered basis
$1,\pi^2,\pi^4$ their [combined answer](mixed_wheel.json) is

| Contribution | 1 | $\pi^2$ | $\pi^4$ |
|---|---:|---:|---:|
| $\Delta c_2$ | $-237205237/14159661516000000$ | $1874146572131/206215017136128000000$ | $-4359377/5862630359040000$ |
| $\Delta c_4$ | $-103711609/84957969096000000$ | $174636712171/206215017136128000000$ | $-182953/2512555868160000$ |
| $\Delta c_6$ | $-121/185177664000000$ | $-483479537/105176962695168000000$ | $1192213/2532656315105280000$ |

The signs are $+,+,-$. The contribution to the normalized cubic
is positive at integer ranks 2 through 16 and negative at every
integer rank at least 17. Indeed the [replay](mixed_wheel.py) bounds
each number multiplied by $10^{40}$ strictly between the recorded
integer and its successor using the alternating Machin estimates
in [leading.py](leading.py). After dividing by $N^2$ the scaled
contribution exceeds $9089595029909805806583664902721$ at rank
16 and is below $-6445362931060590690389648321822$ at rank 17.
The quadratic in $N^2$ has roots of opposite signs.

These are terms of the full core numerator. Remove the recorded
monomials from that numerator when using this table separately.
The rest of the core, including the other powers on the same face,
is still present in the initialized formula.

## The two layers

For ordinary exponents $\nu$ take the minimum dot product with
$$
 (3,0,0,0,0,0,3,3,-1,-4,-3,3,-4,3,0).
$$
Of the eighteen words on core 32, the two words each on 250, 253
and 256 give the minimum $-51$. All others are bounded below by
$-50$. The [minimum-cost determinant expansion](stars.md#1-exponents-and-signs)
retains every tie. Here exactly eight partitions per contributing
word reach the minimum. Polynomial division by the sixth power of
the leading cotree polynomial and the section variable is exact.
The respective supports per word have sizes 521, 484 and 625,
with union size 886. Take the two layers $\nu_3+\nu_{14}=0,1$.
Every one of the 66 exponents is weighted by the sum over **all**
words contributing to it in the [shifted list](smaller.jsonl).
The field 'terms' gives each such vector of weights with the
logarithmic exponents $a_i=\nu_i+1$.

Put $q=15/2$ and fuse lengths $0,1,2,5$ as in
[the six-vertex calculation](stars.md#2-a-six-vertex-network).
The following table gives the dual links and their logarithmic powers.
Write $(f,g,h)=(a_3,a_4,a_{14})$, $S=f+g+h$.

| Variable | Fused | 3 | 4 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Link | 02 | 12 | 01 | 34 | 04 | 03 | 25 | 35 | 23 | 45 | 24 | 14 |
| Power | $27/2-S$ | $f$ | $g$ | 1 | 1 | 4 | 6 | 5 | 1 | 5 | 1 | $h$ |

Expanding each tree by the fusion rule gives the original 1,053
cotrees once each. Group the detector weights multiplied by the
fusion factor divided by $\pi$.

| $(f,g,h)$ | $N^2$ | $N^4$ | $N^6$ |
|---|---:|---:|---:|
| $(1,5,2)$ | $39/100$ | $761/25200$ | 0 |
| $(1,6,1)$ | $58/525$ | $91/10800$ | 0 |
| $(1,6,2)$ | $283/3600$ | $601/100800$ | 0 |
| $(2,5,1)$ | $239/1050$ | $283/9450$ | $-121/302400$ |
| $(2,6,1)$ | $283/1200$ | $601/33600$ | 0 |

The remaining normalization is $\pi^{-2}$.

## A three-leg complement

[Eliminate vertex 5](stars.md#3-elimination-of-a-triangle-and-the-value-of-i_4).
Its power sum is 16. The three terms of $\Delta$ give the permutations
$(j,k,l)$ of $(0,1,1)$, with new powers $5/2+j,5/2+k,3/2+l$
on links $23,24,34$. Merge each with the original power one, taking
the product $D$ of the three beta factors. Call the remaining nine
powers $b_e$. The corresponding tree integral becomes
$\prod_e\Gamma(b_e)/\Gamma(q)$ times the position integral by
[the Gaussian identity](../cartan/riesz_mesh.md#proof-of-the-two-bounds).
Fix vertex 0 at zero and vertex 2 at a unit vector. Each free
point has measure $d^{15}x/\pi^q$ and each link gives its distance
to power $-2b_e$.

The three powers at vertex 3 mix integer and half-integer orders.
Instead of evaluating this triangle, complement the powers at
vertex 1. The following identity applies at any three distinct
fixed points. Write $b_i$ for the leg powers, $d_{ij}$ for the
squared separation of endpoints $i,j$, $S=\sum_i b_i$.
Assume $0<b_i<q$ and $q<S<2q$. Change the three powers to $q-b_i$,
add $b_i+b_j-q$ to each outer power on $ij$ and multiply by
$$
 L=\frac{\Gamma(S-q)\prod_i\Gamma(q-b_i)}
         {\Gamma(2q-S)\prod_i\Gamma(b_i)}.
$$

Indeed the point integral equals $\Gamma(S-q)/\prod_i\Gamma(b_i)$
times the integral in projective log volume of
$$
 \prod_i x_i^{b_i}
 \left(\sum x_i\right)^{S-2q}
 \left(\sum_{i<j}d_{ij}x_ix_j\right)^{q-S}.
$$
This follows by a Gaussian integral and exact integration of
the common scale. Put $x_i=r_i/y_i$ with $r_ir_jd_{ij}=1$.
The change has absolute logarithmic Jacobian one. Now
$r_i=d_{jk}/\sqrt{d_{12}d_{23}d_{13}}$ for the complementary
pair $j,k$, using temporary labels $1,2,3$.
The quadratic becomes $\sum y_i/\prod y_i$ and the linear form
becomes $\sum_{j<k}d_{jk}y_jy_k$ divided by
$\sqrt{d_{12}d_{23}d_{13}}\prod_i y_i$.
Collecting terms gives the same expression for the complementary
powers and the factors $\prod d_{ij}^{q-b_i-b_j}$.
The stated gamma quotient follows. All changes up to this point
apply to nonnegative convergent integrals.

Apply the identity to the endpoints $2,0,4$ with powers $f,g,h$.
Use vertex 0 as hub and the rim order $(2,3,4,1)$. The doubled
rim and spoke powers are now
$$
 2\beta=(7+2j,5+2l,15-2h,15-2f),\qquad
 2\gamma=(12-2h,8,2g+2h-13,15-2g).
$$
The diagonal 24 gives the squared distance raised to the
**nonnegative** power $H=4-k-f-h$. The other diagonal is absent.
This is why the two layers close.

## Radial sums with two pole lattices

Use the [angular transfer and radial residues](../aligned/README.md#angular-transfer)
with $\lambda=q-1=13/2$, $D_i=\lambda-\beta_i$ and
$$
   s=n+\lambda,\qquad
   M(s)=\frac{2s}{13!}\prod_{r=1,3,\ldots,11}(s^2-r^2/4).
$$
This is the dimension of degree $n$ spherical harmonics,
obtained by subtracting the dimensions of homogeneous polynomials
of degrees $n$ and $n-2$ in fifteen variables. Use the same four
transfer moves for the diagonal. The doubled cut margin for all
fourteen proper rim cuts and both extreme radial shifts is at
least four in every row. Also $\sum D_i\ge5$. The absolute large
degree estimate in that proof, even without taking a diagonal
difference, is $O(s^{13-4-2\sum D_i-3})=O(s^{-4})$ or better.
The bounded transfer shifts preserve the estimate. Thus the
integrated harmonic sums converge absolutely.

With the notation $L,R$ for the two lists of radial nodes at
the linked calculation, the new spokes have **mixed** parity.
Subtract their common minimum and divide by two, retaining
half-integers. The largest possible difference of a left and a
right rescaled node is $11/2$. In particular no radial residue
term has a pole at an actual $s$, including terms multiplied by
a zero from lowering beneath degree zero. The radial powers of
two cancel as in the linked computation, since the rescaling
still uses two. Including all factors after fusion, the multiplier
of the series with multiplicity $M$ is
$$
 \frac{D\,L}{\pi^2}\prod_e\Gamma(b_e)
                  \prod_{i=0}^3\frac{D_i!}{\Gamma(\beta_i)}.
$$
Here $D$ is the product of merge factors. The $1/\Gamma(q)$
from the Gaussian formula and the three normalized angular
measures give $8/\Gamma(q)^4$ before the radial calculation.
The four transforms supply $\Gamma(q)^4$, as in the aligned
formula. The replay checks all half-integer counts, making this
multiplier rational.

The rational function of $s$ after summing transfers and
multiplying by $M$ is even. On all fifteen inputs the code checks
this identity, degree at most $-2$, and full factorization into
poles $r/2$ with $|r|\le11$ and orders at most four. In summing
a partial fraction of order $m$, subtract the finite initial
terms from its lattice of positive integers or positive
half-integers to start at $(13-r)/2$. The coefficients of each
odd order cancel separately on each lattice by evenness. This
applies also to simple poles by using a common upper cutoff,
since the finitely shifted tails tend to zero. The remaining
orders two and four give $\zeta(m)$ on the integer lattice and
$(2^m-1)\zeta(m)$ on the other. The constant terms from the
initial subtractions must be kept.

For a check take $a=(1,1,7,2,5,4,1,1,4,6,5,1,5,1,1)$.
The scalar before the detector weights, including the fusion
and $\pi^{-3}$, is
$$
 \frac{11}{146966400000}
 +\frac{483479537\pi^2}{918211579084800000}
 -\frac{108383\pi^4}{2010044694528000}.
$$
The [receipt](mixed_wheel.json) gives each of the fifteen normalized
wheel values and the combined result. An [independent check](../../../../notes/reviews/2026-12-14-wheels.md)
uses the nineteen-segment determinant and the 24 ordered radial chambers.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B mixed_wheel.py | cmp - mixed_wheel.json
~~~
