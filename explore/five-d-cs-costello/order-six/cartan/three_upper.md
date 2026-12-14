# An upper bound for the magnitude of disk 1055

Use the [three-loop cut](three_cut.md) and let $A_i=Ug_i$.
In the normalization of that calculation,
$$
               0<-T[1055]<\frac{1657}{10^{11}} .
$$
This estimate uses all seventeen integrations and either of the
two directed representatives after their common integral is
written as their average. It applies to the complete placement
618 in the sixth power of matrix size.

## Separation

Use the two independent nine-edge sets with last lengths one.
After integration of the scale in (2) the positive integral for
$-T[1055]$ is
$$
 \frac{1}{8\pi^3}
 \int\frac{D(s)}{U(s)^{11/2}}\,
       \frac{(H_0(t)+H_1(t))\Delta(t)^3}{V(t)^{15/2}}\,
       \min_{i=0,1,2}\sqrt{\frac{t_iU(s)}{A_i(s)}}\,d^8s\,d^8t .
$$
The factor two from the scale integral cancels the factor one half
from averaging. Bound the minimum by the geometric mean. Thus
$-8\pi^3 T[1055]$ is bounded above by the product
$$
 \begin{aligned}
 L&=\int
 \frac{D(s)}{U(s)^5 (A_0(s)A_1(s)A_2(s))^{1/6}}\,d^8s,\\
 R&=\int
 \frac{(H_0(t)+H_1(t))\Delta(t)^3(t_0t_1t_2)^{1/6}}
      {V(t)^{15/2}}\,d^8t .
 \end{aligned}
$$
Only the 331 and 648 numerator monomials are expanded. The 979
terms are positive. The [receipt](three_upper.json) certifies
$L<34576/10^6$ and $R<11884/10^8$.

## A product version of sequential Hölder

Use logarithmic differentials, so the vector of exponents $\alpha$
adds one on **every** edge, with another $1/6$ on the first
three outer edges. Each term has nine variables and denominator
$\prod_j F_j^{q_j}$ with the $F_j$ homogeneous multiaffine and
every nonzero monomial coefficient one. Each $F_j$ has a list
of indicator vectors $b$ for its monomials. Find strictly positive
masses $w_{j,b}$ with
$$
     \sum_b w_{j,b}=q_j,\qquad
     \sum_{j,b} b\,w_{j,b}=\alpha .
$$
The second identity also proves invariance under change of section.
Choose the edge to fix at one last.

At any stage restrict each list to each pattern of bits on the
eliminated edges and erase those bits. Group the remaining lists
having exactly the same set of monomials. Their denominator
polynomials agree, so add their powers and their masses at each
monomial. This grouping is consistent with further elimination,
since two identical lists split identically by the next bit.
It is independent of the order used on the already removed set.

For the next length $z$, a group has denominator
$(F_0+zF_1)^{x+y}$ with $x,y$ its masses on the two bits, and
receives numerator $z^y$. Forced bits cancel directly. For
groups with $xy>0$, take reciprocal Hölder exponents
$$
          \lambda=\frac{xy/(x+y)}
            {\sum_{\rm branching\ groups}xy/(x+y)}.
$$
Each step has a branching group. The
[one-variable identity](holder.md#sequential-hölder-inequality)
gives
$$
 \left(\int_0^\infty
  \frac{z^{y/\lambda}}{(F_0+zF_1)^{(x+y)/\lambda}}\,
  \frac{dz}{z}\right)^\lambda
 =\frac{\mathrm B(x/\lambda,y/\lambda)^\lambda}{F_0^x F_1^y}.
$$
Thus Hölder leaves the indicated two new denominator powers per
group and one beta factor. After eight eliminations the last bit
is forced in every group by homogeneity. The product of beta factors
bounds the full positive integral of this monomial.

## Certificate

The [replay](three_upper.py) uses trial masses proportional to
monomial values within each list and solves the first eight
marginal equations by Newton iteration. Round masses to multiples
of $1/(6\cdot2^{36})$, correct totals at the first monomial in
each list, then correct the first eight marginals by exchanging
the corresponding bit against the ninth in the first list.
Check every strict positivity, total and marginal by integers.
The initial unsigned integers are at most $45\cdot2^{36}$.
There are at most 140 entries. The first corrections use at most
this many units per list up to rounding of trial totals. More
directly, correcting a total by changing just the first entry
at most doubles the sum of absolute entries plus the target.
Each subsequent exchange fixes a separate marginal, unaffected
by the other exchanges. Even taking eight times twice the sum
of these absolute values stays below $2^{63}$.

A dynamic program on subsets chooses one elimination order for
each term. At each candidate step it adds
$\log(2\pi/h)/2+1/(12h)$ to the remaining cost, where $h$ is
the denominator in the formula for $\lambda$. This and the
Newton iteration only choose trials. Check the chosen bits in
order, starting with the exact integer masses and rebuilding
the grouped lists. The beta products use log gamma values in
128-bit ball arithmetic. The sums and the final bound after
division by $8\pi^3$ are compared with rational endpoints by
strict interval inequalities.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B three_upper.py /tmp/cartan-six.jsonl | cmp - three_upper.json
~~~
