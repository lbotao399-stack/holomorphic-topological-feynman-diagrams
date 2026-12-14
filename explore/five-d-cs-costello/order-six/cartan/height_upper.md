# A strict negative subtotal on all 45 supported disks with cuts

Use the [oriented disk normalization](disk_map.md) including $\pi^{-3}$.
For each trivalent class $j$ write $S_j$ for the sum of $T[i]$ over
its member disks. The eight positive disks among the [31 additional
signs](height.md) belong to five classes. Here are strict upper bounds
on their **full periods**.

| $j$ | Disks | Monomials after position integration | Upper bound on $10^{11}\pi^2 S_j$ |
|---:|---|---:|---:|
|1077|505, 1508|191,863|13,717|
|1867|486, 568|135,742|2,132|
|2129|661|99,082|744|
|797|2057|534,263|4,261|
|1094|1073, 2263|710,782|4,464|

By [the marked subtotal](holder.md), the **negative** of the sum over
the twelve marked disks, multiplied by $10^{35}\pi^2$, exceeds
$244940050512641742485146905928$. Subtract the sum of the five
upper bounds times $10^{24}$. All 23 other one-plus-five disks are
negative. Hence on the set $\mathcal C$ of 43 supported disks with a
triangle on one side of a cut,
$$
               -10^{35}\pi^2\sum_{i\in\mathcal C} T[i]
                     > 219622050512641742485146905928.
$$
The [three-plus-three disks](three_lower.md) add
$-T[1055]>116825872196/10^{20}$ and
$-T[1385]>303044260/10^{16}$ by the [exact value](disk_map.md).
Using $\pi<22/7$, the 45-disk subtotal therefore satisfies
$$
 \boxed{\displaystyle
    -10^{20}\!\sum_{i\in\mathcal C\cup\{1055,1385\}}T[i]
      > 25381732263765.}
$$
The remaining thirteen classes, comprising 52 irreducible disks,
are outside this estimate.

## Monomial bounds using the common factor

Read the [common polynomial](height.md#polynomial-factorization)
$W$ on quotient 232 and the actual [triangle stream](star.md).
For each of the five classes set $c=|D|/1728$, with $D$ its
signed denominator. In table order $c=1,1,2,2,1$.
For the first three classes form the product of $W$, the signed
area polynomial $[J_i,J_j]/U$ using the outward flags, and the
single nonzero arm factor $[w_l,A_v]$. For the last two use
$W\sum b_e t_e Z_e$. In each case include the sign of $D$ and
divide by 1728. The [calculation](height_upper.py) checks that the
two multiplied polynomials separately have positive coefficients
with this choice of signs. Denote the resulting product by $P$.

Use [core three](triangle_sign.md) in its original zero-based order
$$
 05,06,07,14,16,17,23,25,27,34,35,46.
$$
The paths $9,10,11$ are split at the three marks. A split has
segment lengths $T(1-x),Tx$. In all cases integrate with denominator
$U^{15/2}$ and the usual radial measure. The following bounds
already include the normalization for $\pi^2 S_j$.

* With three flags, choose any other flag $s\ne l$. By the
  [simplex identity](star.md#the-three-moments),
  $$
   M+M_l < 4\sqrt{t_s}\int\xi_l\sqrt{\xi_s}\,d\lambda
        =4\sqrt{t_s}\,
         \frac{\Gamma(3/2)\Gamma(1)\Gamma(1/2)}{\Gamma(3)}
        =\pi\sqrt{t_s}.
  $$
  Strictness holds because the minimum is achieved by another
  index on an open set. Thus use $P\sqrt{t_s}/(16c)$ as numerator.
  For 1077 choose the upstream segment of path 10. For 1867 and
  2129 choose the unsplit paths 1 and 0 respectively.
* For a terminal pair choose either endpoint. A unit current
  across its two incident segments spends at least
  $T x(1-x)$ in energy there, by minimizing over the split of the
  unit current. Thus $r\ge T x(1-x)$, and we may bound the numerator by
  $$
             \frac{128 P}{45045 c\pi\sqrt{T x(1-x)}} .
  $$
  Use path 9 on 1094. On 797, select path 11 except when the powers
  of paths $6,9,10$ in a monomial of $P$ sum to ten. In those
  monomials use path 10. Each monomial is nonnegative, so this
  separate choice is valid. Keeping 11 in those cases would give
  total exponent $15$ in logarithmic measure on those three edges,
  exactly $15/2$ times their cycle rank two. The comparison would
  diverge on simultaneous scaling. The replacement makes the
  exponent strictly smaller. The integer cotree test below certifies
  convergence for every monomial in all directions.

## Eliminating positions and bounding each projective period

For exponents $i,j$ on the successive segments the position
integrals are the following rational numbers. Include the $1/\pi$
on the selected pair path in this table.
$$
\begin{array}{c|c|c}
 \text{weight} & \int_0^1 (1-x)^i x^j\,\text{weight}\,dx
                         &\text{common denominator}\\\hline
 1 & i!j!/(i+j+1)! &60\\
 \sqrt{1-x}& 2^{j+1} j!/\prod_{k=0}^j(2i+3+2k)&3465\\
 1/(\pi\sqrt{x(1-x)})&
 \binom{2i}i\binom{2j}j/(4^{i+j}\binom{i+j}j)&256
\end{array}
$$
These follow by the beta recurrence. Total split degree is at most
five, at most four for the middle rule. The Jacobian adds one power
at each marked path. Collect terms by total exponents $k_e$ in $P$.
After adding the Jacobian and logarithmic measure the doubled
exponents of the twelve-variable comparison integral are
$$
  a_e=2+2k_e+2\mathbf1_{e\ge9}\pm\mathbf1_{e=m},
$$
where $m$ denotes the selected path and the minus sign is for a pair.
Their sum is 75.

The [integer contraction](height_upper.cpp) stores the twelve
exponents as base-six digits, path 0 least significant. The script
checks the two support maxima sum to at most five on every path,
so adding the two codes needs no carries. The two coefficients
are positive 32-bit integers. All weight products and additions
to a merged coefficient are checked in unsigned 64-bit arithmetic.
Apply the [sequential Hölder estimate](holder.md#sequential-hölder-inequality)
with the same 336 cotrees and $q=15/2$. The solver checks a positive
integer law, its mass and all twelve prescribed marginals afresh
for every exponent tuple. It gives upward bounds in units $2^{-100}$
by the directed logarithm calculations in that proof. Check each
product and addition into the unsigned 128-bit total before summing.
Restore the moment denominators, $c$ and the remaining constant
$1/16$ or $128/45045$ with unrestricted integers, rounding upward
in units $10^{-11}$.

## Replay

After the [three-field height check](height.md#reconstruction-and-replay),
recover its coefficient array in the first field and check its
digest against that certificate. Use a C++17 compiler and the
triangle stream.

~~~sh
python3 -B height_upper.py /tmp/star.jsonl | cmp - height_upper.json
~~~
