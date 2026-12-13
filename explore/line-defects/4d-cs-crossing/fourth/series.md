# Exact coefficient and error calculations for the two trees

The [evaluator](series.py) sums the projective sectors in the
[path](path.md) and [interleaved exchange](paired.md) calculations.
Every returned scalar includes all normalizations except color and
$\hbar^4/z^4$. Write $c=\cos\theta$ with $-1<c<1$, and use
$\sigma=\sqrt{1-c^2}>0$. The integer endpoints are the local extreme
indices in the two calculations. In particular the path uses the
center-first indexing of the bulk points.

| Function | Value |
|---|---|
| `path_value(i,j,tau,m,n,c,depth)` | path summand with Taylor indices $m,n$ |
| `paired_value(i,j,r,t,l,m,n,c,depth)` | mixed summand with Taylor indices $l,m,n$ |
| `path_depth_tail(i,j,m,n,c,after)` | bound on absolute error omitting depths greater than `after` for this Taylor index, either $\tau$ |
| `paired_depth_tail(i,j,r,t,l,m,n,c,after)` | same for the mixed graph |
| `path_tail(i,j,c,after)` | bound on absolute error omitting $m+n>$ `after` |
| `paired_tail(i,j,r,t,c,after)` | bound on absolute error omitting $l+m+n>$ `after` |

In the first two rows sum **depth** from zero to infinity first.
Then sum the Taylor indices by increasing total degree. An optional
`order` tuple in those two rows restricts the answer to a single
increasing ordering of the edge indices. Without this option the
answer includes all $7!$ or $6!$ orders. For a finite sum the total
absolute error is bounded by the angular error plus the sum of the
depth errors for all retained Taylor indices. The bounds can be loose.
They give a finite prescription for arbitrary positive absolute error
by choosing the angular cutoff first and the depth cutoffs second.

## Summing all orders

After expanding a fixed Taylor factor into its finitely many monomials,
each term is a constant times
$$
 (\prod_e e^2)\,N(e)\prod_a P_a(e)^{-b_a}
$$
in projective log volume. Here $e$ ranges over conductances,
$N$ is a polynomial, the $P_a$ are sums of distinct spanning tree
monomials and the $b_a$ are positive integers or half-integers.
In the path terms we use $\omega=\nu G/(DB)$.
In the mixed terms $\eta=abcd Z/G$. The evaluator cancels the
common factors $D,G$ as appropriate before forming the denominator list.

In an increasing order each consecutive ratio corresponds to a
nonempty proper prefix $S$ of small conductances. Let $d_S(P)$ be
the least number of factors from $S$ occurring in any monomial of $P$.
The greedy tree constructed from largest to smallest gives a monomial
$L_a$ attaining these minima simultaneously on all prefixes, since it
takes a maximal forest on every complement. For $m_a$ terms in $P_a$,
write $Q_a=P_a/L_a$. Then $1\le Q_a\le m_a$. The depth-$d$ coefficient
is the coefficient of $z^d$ in
$$
 \prod_a m_a^{-b_a}
 [1-z(1-Q_a/m_a)]^{-b_a}
$$
times the prefactor with each $P_a$ replaced by $L_a$.
For the computation factor out $(1-z)^{-\sum b_a}$ and expand
each remaining power in $z Q_a/[m_a(1-z)]$.
Write $(b)_j=b(b+1)\cdots(b+j-1)$ and $(b)_0=1$.
For each nonnegative list $k_a$ of total $t\le d$ this gives
$$
 (-1)^t\frac{(\sum b_a+t)_{d-t}}{(d-t)!}
 \prod_a\frac{(b_a)_{k_a}}{k_a!\,m_a^{b_a+k_a}},
$$
with numerator $N\prod P_a^{k_a}$ and denominator $\prod L_a^{b_a+k_a}$.
Finite polynomial expansions are combined inside each depth.

For a numerator monomial of exponent vector $\alpha$, put
$$
 w(S)=2|S|+\sum_{e\in S}\alpha_e-\sum_a(b_a+k_a)d_S(P_a).
$$
This is the exponent of the ratio for $S$ in log volume. It is
strictly positive by the face and support checks. The added powers
$P_a^{k_a}$ can only increase the exponent relative to $k_a=0$.
Thus the integral in this order is the product of $1/w(S)$ over its
nonempty proper prefixes. With $E$ the set of all edges, evaluate the
sum over orders by
$$
 T(\varnothing)=1,\qquad
 T(S)=\frac{\sum_{e\in S}T(S\setminus\{e\})}{w(S)}
 \quad(\varnothing\ne S\subsetneq E),\qquad
 \sum_{e\in E}T(E\setminus\{e\}).
$$
The recursion groups orders by the largest element of the current
subset. It uses the same degree data in every ordering.

## Error bounds

Denote by $\mathcal B(N\prod P_a^{-b_a})$ the sum just computed
at $k_a=0$ with each numerator coefficient replaced by its absolute
value, without the $m_a^{-b_a}$ factors. This bounds the absolute
integral since $Q_a\ge1$. It always includes $\prod_e e^2$ in log volume.
For the depth error of one term let $M=\max m_a$, $r=(2M-1)/(2M)$.
Every factor in the original depth generating function has nonnegative
coefficients at fixed ratios. Evaluating at $z=1/r$ and using
$1-Q_a/m_a\le1-1/m_a$ gives the bound beyond depth $d$
$$
 r^{d+1}\prod_a\left(\frac{2M-1}{2M-m_a}\right)^{b_a}
 \mathcal B(N\prod P_a^{-b_a}).
$$
Multiply by the absolute constant of the term and add over terms.
This estimate is applied before expanding a depth into its signed
polynomial contributions.

For the angular errors choose $h=1+(1-|c|)/4$,
$\delta=1-h|c|-(h-1)>0$ and weight the absolute Taylor terms by
$h$ to their total angular degree. The two Gaussian estimates in
[path.md](path.md) and [paired.md](paired.md) bound the resulting
exponential by $\exp(-\delta\sum x_a^2)$ in the normalized positive gaps.
The estimates apply before expanding powers of the mixed quadratic
terms into individual monomials.

For the path, collection by powers of $c$ can shift the total degree
by one or two due to the numerator. The absolute numerator bound after
the weighting is
$$
 (1+2(1+h^2c^2) Z^2)(|u|x+|v_*|y)+2h|c|\omega Z
$$
using $0<\omega<1$. Integrating $x$ against the three-variable Gaussian
on the octant gives $\pi/(8\delta^2)$. An extra $Z^2$ costs a factor
$1/(2\delta)$. Thus the angular error beyond degree $a$ is bounded by
$$
 \frac{3\sigma h^{-a-1}}{64\pi^2\delta^2}
 \left[
 \left(1+\frac{1+h^2c^2}{\delta}\right)
 \sum_{(v,w)=(i,j),(j,i)}
 \mathcal B\!\left(\frac{D F_v}{G^3R_v\sqrt{R_w B}}\right)
 +2h|c|\,
 \mathcal B\!\left(\frac{\nu}{G^2B\sqrt{R_iR_j}}\right)
 \right].
$$

For the mixed graph the gap-independent term and each product of
one gap in each group have Gaussian integrals $\pi^2/(16\delta^2)$
and $\pi/(16\delta^3)$. Write $H=\sqrt{A_{ii}A_{jj}B_{rr}B_{tt}}$.
Here the angular index counts only powers from the exponential.
The bound is
$$
\frac{3\sigma h^{-a-1}}{2\pi^3}
\left[
 \frac{|c|\pi^2}{32\delta^2}
 \mathcal B\!\left(\frac{DG}{Z^3H}\right)
 +\frac{\sigma^2\pi}{16\delta^3}
 \sum_{\substack{v\in\{i,j\}\setminus\{2\}\\
                 w\in\{r,t\}\setminus\{2\}}}
 \mathcal B\!\left(\frac{Dabcd}{Z^2 H\sqrt{A_{vv}B_{ww}}}\right)
\right].
$$

## Checks

The [exact output](series.json) includes 54 comparisons to the
normalized Gaussian matrices at unequal conductances, full
order sums at the first angular index, single-order tests with
$c=3/5$ and positive binomial depth, and both kinds of error bound.
The additional simplex test uses the denominator $(\sum e)^{2|E|}$.
With the largest variable fixed to one, the remaining unit cube
integrates each finite depth independently by polynomial moments.
All eight comparisons with the subset recursion agree, as do the
single-order answers multiplied by $|E|!$.

~~~sh
python -B series.py | cmp - series.json
~~~
