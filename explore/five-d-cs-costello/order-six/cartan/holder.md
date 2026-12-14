# Conditional cotree probabilities and the sign of the full marked subtotal

In the [folded Cartan expansion](fold.md) take the coefficient at
the sixth power of the matrix size. Sum the **149 marked placements**
over all four five-loop cores. Use their signed denominators, their
factors $\pi$ and all eleven projective integrations in each
placement. Call this subtotal $J$, leaving the factor $1/(6\pi^3)$
outside. Then
$$
 \boxed{\displaystyle
 244940050512641742485146905928 < -10^{35}J/\pi
 < 1604448744018306629512076873819.}
$$
In particular the marked subtotal is strictly negative. This includes
the [sign-changing integrand on core three](triangle_sign.md#exact-sign-change-after-symmetry).
The 1,143 six-loop placements and the finite part of the shifted
equations are separate.

## Support and sign

For each placement put $p$ equal to the momentum of its distinguished
mark and $x,y,z$ equal to the three vectors of its last input row.
The [marked position formula](fold.md#five-loops-with-a-distinguished-square-root)
uses the two equal side brackets $[x,p]=[y,p]$ and has the single
multiplier $[3x+z,p]$. The [support check](holder_sum.py) starts
from the verified folded stream, checks equality on all 149 rows and
evaluates this multiplier in the original labels.

| Core | Placements | Nonzero labels | Multipliers divided by 5184 |
|---:|---:|---|---|
| 0 | 29 | none | |
| 1 | 17 | 97, 106 | −1, −1 |
| 2 | 45 | none | |
| 3 | 58 | 204, 286, 292, 232, 295 | 1, −1, −1, −1, −1 |

The signs of the full densities also depend on orientations,
denominators and harmonic determinants. The integer reconstructions
on the [cube](cube_sign.md) and [triangle core](triangle_sign.md)
give negative signs for the first five surviving labels in the table,
positive for 232 and 295. The following upper bounds settle the
cancellation on the triangle core.
$$
         0<J_{232}/\pi<26280/10^{11},\qquad
         0<J_{295}/\pi<32080/10^{11}.
$$
The [Gaussian lower calculation](gaussian.md) gives
$$
 \begin{aligned}
 -10^{35}(J_{204}+J_{286}+J_{292})/\pi
     &>251741243053357622337153588897,\\
 -10^{35}(J_{97}+J_{106})/\pi
     &>51558807459284120147993317031.
 \end{aligned}
$$
Subtracting $58360\cdot10^{24}$ from the first right side gives
$193381243053357622337153588897$. Adding the second gives the
announced lower bound on the magnitude.

For completeness the [full replay](holder.json) covers every one
of the 8,827,327 nonzero monomials. In placement order
$204,286,292,232,295,97,106$ the upper integers on
$10^{11}|J_j|/\pi$ are
$$
      694022,\quad407417,\quad207725,\quad26280,\quad32080,
      \quad185445,\quad121496.
$$
The first three sum to 1309164 and the last two sum to 306941.
The Gaussian lower integer on $10^{35}(J_{232}+J_{295})/\pi$
is 11656255981693370487923126181. Subtracting this amount from
$(1309164+306941)10^{24}$ gives the announced upper bound.
The [joint receipt](holder_sum.json) records the two endpoints
on each core in the same units. See also the
[independent interval checks](../../../../notes/reviews/2026-12-13-cartan-interval.md).

## Sequential Hölder inequality

The upper estimate works for any homogeneous multiaffine polynomial
$U(t)=\sum_C\prod_{i\in C}t_i$ with distinct monomials of coefficient
one. The set of variables is ordered $1,\ldots,n$. Here $C$ runs
through the cotrees, each of size five. For the general estimate fix
$q>0$, a probability law $w$ on the monomials with every mass positive
and exponents $\alpha_i=q\sum_{C\ni i}w_C$. Thus the integrand
$$
 F=\int_{t_n=1}\frac{\prod_{i=1}^n t_i^{\alpha_i}}{U(t)^q}
                \prod_{i=1}^{n-1}\frac{dt_i}{t_i}
$$
has degree zero in simultaneous scaling. Its value is independent
of the choice of last edge by unit Jacobian in logarithmic variables.

Encode each $C$ by the binary word of memberships in edge order.
For a prefix $s$ of length $i-1$ let $w_s$ be its total mass.
Define
$$
 h_i=q\sum_{s:\,w_{s0}w_{s1}>0}
           \frac{w_{s0}w_{s1}}{w_s},\qquad
 H=-\sum_C w_C\log w_C.
$$
Thus $h_i/q$ is the mean conditional variance of the next bit.
If $h_i>0$ for $1\le i<n$, then
$$
 \boxed{\displaystyle F<e^{-qH}
   \prod_{i=1}^{n-1}\sqrt{\frac{2\pi}{h_i}}\,
                      \exp\!\left(\frac1{12h_i}\right).}          \tag{1}
$$
Here and below the strict version assumes $n\ge2$. The bound itself
proves integrability.

**Proof.** For each nonempty prefix class let $U_s$ be the sum
of its suffix monomials. Initially the sole denominator is
$U^q$. At step $i$ there is one denominator $U_s^{q w_s}$ per
class. In the $t_i$ integration assign the numerator power
$q w_{s1}$ to class $s$. For a forced bit the powers of $t_i$
cancel and we pass directly to the unique child. Otherwise write
$$
  U_s=U_{s0}+t_iU_{s1},\qquad
  p=w_{s1}/w_s,\qquad
  \lambda_s=q w_s p(1-p)/h_i.
$$
The $\lambda_s$ over these branching prefixes are positive with
sum one. Hölder with reciprocal exponents $\lambda_s$ reduces this
step to the product of powers $\lambda_s$ of the separate integrals
$$
 \int_0^\infty \frac{t_i^{a}}{(U_{s0}+t_i U_{s1})^{a+b}}
        \frac{dt_i}{t_i}
   =\frac{\mathrm B(a,b)}{U_{s1}^a U_{s0}^b},\quad
 a=\frac{q w_{s1}}{\lambda_s}=\frac{h_i}{1-p},\quad
 b=\frac{q w_{s0}}{\lambda_s}=\frac{h_i}{p}.
$$
This gives precisely the next child denominators. After $n-1$
steps each remaining suffix monomial is one at $t_n=1$. Nonnegative
integrands justify the iteration.

For $u>0$ write $r(u)$ for the logarithmic remainder in
$\Gamma(u)=\sqrt{2\pi}\,u^{u-1/2}e^{-u}e^{r(u)}$.
By the gamma recurrence
$$
 0<r(u)-r(u+1)=
 \sum_{k\ge1}\frac{(2u+1)^{-2k}}{2k+1}
 <\frac1{12u(u+1)} .
$$
Telescoping with the Stirling limit gives $0<r(u)<1/(12u)$.
Thus, since $a/(a+b)=p$ and $1/a+1/b=1/h_i$,
$$
 \mathrm B(a,b)<
 p^a(1-p)^b\sqrt{2\pi/h_i}\,\exp(1/(12h_i)).
$$
The first two factors raised to $\lambda_s$ give
$(w_{s1}/w_s)^{q w_{s1}}(w_{s0}/w_s)^{q w_{s0}}$.
They telescope in the product down the prefix tree to
$\prod_C w_C^{q w_C}$, since the last bit is forced by
homogeneity. This proves (1).

## Exact upper certificates

Use $q=15/2$. For each polynomial monomial of exponents $k_i$
restore the marked and measure powers by
$$
 a_i=2\alpha_i=2+2k_i+2\mathbf1_{i\in M}+\mathbf1_{i=d}.
$$
The sum is 75. In the [solver](holder.cpp) a trial law is obtained
by Newton iteration on the eleven free logarithmic lengths with
cotree weights proportional to their monomials. The derivative of
the vector of marginals is the covariance matrix of the first
eleven bits. The numerical search only chooses a candidate.
With $B=2^{48}$ round the masses to integers $v_C$ in units of
$1/(15B)$. Balance their sum on the largest entry and correct each
of the first eleven marginals by exchanging that edge with the
twelfth in two cotrees differing only in those bits.
**Check from scratch** that every $v_C>0$, their sum is $15B$ and
$\sum_{C\ni i}v_C=B a_i$ for all twelve edges.

Select a trial order among 45 permutations and merge sibling
prefixes from the bottom up. No tightness property of the chosen
order is required. With $v_s$ denoting integer prefix masses, use
$$
 \underline h_i=\frac1{2B}\sum_s
    \left\lfloor\frac{v_{s0}v_{s1}}{v_{s0}+v_{s1}}\right\rfloor
      \le h_i.
$$
The proof checks that every numerator is at least $B/4096$.
Both factors in (1) decrease with $h_i$. For the base-two logarithm
of the first factor $e^{-qH}$ take the upper estimate on
$$
 \frac{\sum_C v_C\log_2 v_C-15B\log_2(15B)}{2B} .
$$
Use $2\pi<44/7$, equivalently the strict positivity of
$\int_0^1 x^4(1-x)^4/(1+x^2)\,dx=22/7-\pi$.
For $1/(12\log 2)$ use the lower bound
$2\sum_{j=1,3,\ldots,31} 3^{-j}/j$ on $\log 2$ in the denominator.

All binary logarithms are bounded in units $1/N$, $N=2^{16}$.
The [driver](holder.py) starts at two, takes sixteen successive
square roots rounding down and up in units $1/B$ and multiplies
outward to enclose $2^{j/N}$ for $0\le j\le N$. For a mantissa
in $[1+i/N,1+(i+1)/N)$ the largest upper power below or equal to
the left endpoint bounds its logarithm from below by that index
divided by $N$. The first lower power at least the right endpoint
gives the opposite bound, with one always a valid logarithm ceiling.
This uses monotone tables of integers. The final upper logarithm
is converted by the upper power table, rounding the result upward
to units $2^{-100}$.

Mass products are below $2^{104}$. Weighted logarithm sums in
units $1/N$ are below $2^{52}\cdot52 N$. All are computed in
128-bit integers. Each final upper integer is checked below
$2^{88}$ and each absolute coefficient below $2^{38}$. Every
addition to the 128-bit total is checked for overflow. The last
division by $1596672000\cdot2^{100}$ and rounding upward in
units $10^{-11}$ use unrestricted integers. The polynomial input
digests are checked against the signed reconstructions. Different
floating-point trial choices can affect tightness alone.

## Replay

The short command computes just the two positive upper bounds.
Supply the five cached polynomial streams for [core three](triangle_sign.md#replay)
and optionally the two [cube streams](cube_sign.md#replay).
The full command also evaluates the upper bound on every negative row.

~~~sh
OMP_NUM_THREADS=2 python3 -B holder.py /tmp/triangle
OMP_NUM_THREADS=2 python3 -B holder.py /tmp/triangle /tmp/cube | cmp - holder.json
python3 -B holder_sum.py /tmp/fold.jsonl | cmp - holder_sum.json
~~~
