# The top residue vanishes on all three eight-vertex families

For V8_2, V8_3 and V8_4 the arbitrary-level scalar bound is **weight eight**
in the alternating Euler sums of the [residual calculation](../residual.md).
This applies to every bare and original-current coefficient transferred to
these graphs. In particular the 127 residual bare cases and all 139
residual current cases obey this bound, with no dependence on word length.
No new physical value or independence of the constants is claimed here.

[Exact controls](weight_eight.py) · [Receipt](weight_eight.json) ·
[Independent checks](../../../../notes/reviews/2026-12-13-wagner.md)

The input is the ordered hyperlogarithm reduction beginning with a trivalent
star. For V8_2 and V8_3 use the [two orders](../residual.md#linear-orders-starting-with-these-three-arms).
For V8_4 use the [Wagner reduction](README.md). In each case three
integrations produce rational functions and single logarithms, followed
by eight integrations with rational letters. We will rule out the full
growth of one unit of weight at every remaining step.

## The logarithm coefficients split

Let $q$ be the positive integer pole order. The three arm times $x_i$
have integer powers $1\le a_i<q$, in the convention $x_i^{a_i-1}dx_i$.
Their sum $a=\sum_i a_i$ is below $2q$ by the strict inequality on
the nine exterior edges. The total power on all twelve edges is $5q$.
Fix an exterior time at one. Write $A$ for the coefficient of $x_1x_2$
in the tree-complement polynomial $U$. The [arm identity](../residual.md#three-resistances-in-one-step)
reads
$$
 U=A\sum_{i<j}(x_i+u_i)(x_j+u_j),\qquad u_i=B_i/A .
$$
Here $A$ and the three shifted arm numerators $B_i$ are homogeneous
polynomials in the exterior times, of degrees three and four respectively.
All four are positive on the integration region.

Make the substitutions $s_i=1/(x_i+u_i)$, $L_i=1/u_i$. Reversing the
three limits cancels the three negative signs. The star integral is
$$
 A^{-q}\int_{0<s_i<L_i}
 \frac{\prod_i s_i^{q-a_i-1}(1-u_i s_i)^{a_i-1}}{(s_1+s_2+s_3)^q}
 \prod_i ds_i .
$$
Choose integers $1\le h_i\le a_i$ in the binomial expansion, so the
multiplier is $A^{-q}\prod_i\binom{a_i-1}{a_i-h_i}(-u_i)^{a_i-h_i}$.
The remaining numerator is $\prod_i s_i^{n_i-1}$ with $n_i=q-h_i$.
Put $M=\sum_i n_i-q=2q-\sum_i h_i>0$. Each $n_i<q$, hence
$$
 M<n_i+n_j\qquad(i\ne j).
$$

The following corner primitive is from the
[independent check](../../../../notes/reviews/2026-12-13-wagner.md).
Let $T=\sum_i s_i$ and let $f_r$ be successive primitives of $T^{-q}$,
with $f_0=T^{-q}$ and zero integration constants. Then
$$
 \sum_{0\le k_i<n_i}(-1)^{\sum_i k_i}
 \left(\prod_i\frac{(n_i-1)!s_i^{n_i-1-k_i}}{(n_i-1-k_i)!}\right)
 f_{3+\sum_i k_i}(T)
$$
is a triple primitive by telescoping after each differentiation.
The coefficient of $\log T$ in $f_r$ is zero for $r<q$, and otherwise
$(-1)^{q-1}T^{r-q}/((q-1)!(r-q)!)$. The origin contributes zero since
each term there is bounded by a constant times $T^M(1+|\log T|)$.
One can therefore evaluate first on boxes with a common positive
lower limit and then let it tend to zero.

At a nonempty corner $S\subseteq\{1,2,3\}$ put $s_i=L_i$ on $S$ and
zero elsewhere. Write $j_i=n_i-1-k_i$ and $J=\sum_i j_i$. Then $j_i=0$
off $S$. Write $L_S=\sum_{i\in S}L_i$. The coefficient of $\log L_S$
including the corner sign, before the binomial multiplier, is
$$
 \frac{(-1)^{|S|+M+1}\prod_i(n_i-1)!}{(q-1)!}
 \sum_{\substack{0\le j_i<n_i,\ j_i=0\ {\rm off}\ S\\J\le M}}
 \frac{(-1)^J L_S^{M-J}}{(M-J)!}
 \prod_i\frac{L_i^{j_i}}{j_i!}.
$$
For a monomial $\prod_{i\in S}L_i^{r_i}$ of total degree $M$ the
coefficient in the sum is exactly
$$
 \prod_{i\in S}\left(\frac1{r_i!}
 \sum_{j=0}^{\min(r_i,n_i-1)}(-1)^j\binom{r_i}{j}\right).
$$
Each positive $r_i$ must reach $n_i$ for this to survive. Two positive
exponents are impossible by $M<n_i+n_j$. Thus every logarithm coefficient
splits into terms with a **single** pure power $L_i^M$.

Let $b_e$ be the powers of the exterior times $t_e$. Including the
binomial multiplier, each of the resulting rational coefficients is
a rational constant times
$$
 \left(\prod_e t_e^{b_e-1}\right)
 A^{q-a}\,\frac{\prod_j B_j^{a_j-h_j}}{B_i^M}.
 \tag{1}
$$
This follows using $L_i=A/B_i$. The logarithm itself may have other
letters. Only its multiplier is being restricted. Before setting one
exterior time to one, the total degree of (1) is
$$
 (5q-a-9)+3(q-a)+4(a-\sum_j h_j-M)=-9 .
$$
Its only possible denominators are $A$ and $B_i$. All rational terms
without logarithms have weight zero and can reach at most eight
in the remaining integrations.

## Why eight consecutive simple residues are necessary

Use the [ordered hyperlogarithm procedure](https://people.maths.ox.ac.uk/panzer/paper/phd.pdf)
of Section 3.6, counting a word by its length and adding the weights
of endpoint constants. Products are expanded by shuffles.
In a variable $x$, decompose a rational multiplier $r$ as
$$
 r=\partial_x R+\sum_{\rho}\frac{c_\rho}{x-\rho}.
$$
Here $c_\rho$ are ordinary rational residues, including zero when it
is a pole. Polynomial terms and all higher poles have rational
primitives. In the reductions used here each root $\rho$ is rational
in the remaining variables. Suppose the accompanying pure iterated
integral $H$ has weight at most $m$.

* The part $\partial_x R$ gives the regularized endpoints of $RH$
  and the integral of $-R\partial_x H$. The endpoints have weight
  at most $m$. For a Laurent coefficient of a pure word at an endpoint,
  the nonconstant Taylor coefficients follow from differentiating
  the word, and the constants obey the tangential weight bound.
  No rational prefactor changes this upper bound. The derivative of
  $H$ has weight at most $m-1$ times rational functions, so its integral
  also has weight at most $m$.
* In the simple part the integral after factoring out $c_\rho$ is
  an integral against $d\log(x-\rho)$, of weight at most $m+1$.
  It is again pure. Indeed moving the letters in a word differentiates
  it into shorter words times logarithmic differentials of differences
  of letters and endpoints. Factoring rational differences gives
  logarithmic differentials with **integer** multiplicities. The
  constants of integration are the regularized base values. Thus
  the top-weight operation on the rational multiplier takes only
  residues and rational linear combinations of them.

Here are details concerning cancellation during intermediate changes
of alphabet. In each finite calculation choose a rational basis of the
finite span of actual constants adapted to the increasing weight bounds.
This is a proof of containment and does not require tests of numerical
independence. For pure iterated integrals one can equally use the
integrable tensors of logarithmic differentials of the irreducible
factors with a common tangential base point. Passing to fibre words,
changing the base point and shuffling uses rational coefficients and
products of shorter words with endpoint constants. Dropping a spurious
divisor valid on every branch requires no variable multiplier. In fact
successive differences around small meridians of the divisors isolate
each longest word coefficient times a power of $2\pi i$ by the path
concatenation formula. If a meridian of a spurious divisor occurs, this
difference vanishes, since every branch extends. The other longest
coefficients extend across that divisor. Their integrable top tensors
use only the retained factors. Subtract these pure contributions and
descend in length. This gives the same restriction as (3.6.18) of the
cited thesis. If rational coefficients need regrouping, take the
regular subspace of their finite rational span along the discarded
poles, using the basis of constants at each weight. All these operations
at **maximal** weight take rational linear combinations of the current
coefficients. Lower weights can never recover the lost unit.
This also explains why one may work with the coefficients of the
collected integrand at every stage, without integrating divergent
pieces separately as improper integrals. Tangential endpoint evaluation
is linear and gives the actual answer on the convergent sum.

Consequently after $j$ of the remaining integrations, the terms
of weight $1+j$ have rational coefficients in the rational span of
$j$ successive residues of (1), in the indicated variable order.
This follows by induction using the two cases above, starting with
the single logarithms. Rational sections may be used in the residue
of any summand, with zero assigned at a regular section. In particular
weight nine would require a nonzero **complete eightfold residue**.

## Vanishing by reduction modulo primes

After the scale choice, a coefficient (1) has the form
$P/(A^h B_i^k)$, with nonnegative $h,k$. In the eight affine variables
its numerator has total degree at most $3h+4k-9$, by the homogeneous
calculation. For any sufficiently large prime $p$, reduce the
coefficient modulo $p$ and write
$$
 \frac{P A^{p-h} B_i^{p-k}}{(A B_i)^p}.
$$
The numerator has degree at most $7p-9<8(p-1)$. In each monomial
some variable has exponent $j<p-1$. The denominator has derivative
zero and the monomial can be integrated in this variable by dividing
by $j+1$. Therefore the rational coefficient times the exterior
eight-dimensional volume form is an **exact differential** in
characteristic $p$.

A residue along $x=\rho$ of an exact form is exact, up to the ordering
sign. Use the local coordinate $x-\rho$, with the other variables held
as parameters, and take the coefficient of its logarithmic differential.
A derivative in that coordinate has zero residue, and the remaining
derivatives commute with coefficient extraction. The same argument
uses $1/x$ at infinity. After eight such steps the result is zero.
For a fixed chain of rational sections in characteristic zero, each
residue involves only finitely many Laurent coefficients and rational
operations. All specialize correctly except at finitely many primes,
by avoiding the denominators and the vanishing of nonzero leading
coefficients. Hence the rational eightfold residue is zero in
characteristic zero as well. This excludes weight nine, proving
the bound.

## Exact controls

The [test](weight_eight.py) checks the three exterior identities and
their polynomial degrees. At $q=2,\ldots,9$ it checks all 1,086 ordered
triples $1\le n_i<q$ with $M>0$ at the distinct-corner box
$(L_1,L_2,L_3)=(1,2,5)$. The direct test integrates the ordinary powers
and logarithms successively. It compares the rational part and each
corner logarithm separately against a Laplace computation, including
6,170 nonzero logarithm coefficients. There are 26,316 formal monomial
tests of the binomial cancellation and 44,550 checks of the degree
formula over the possible initial arm powers.

For the Laplace check, replace the denominator power in the box by
$q+\varepsilon$. The transform of the $i$th interval at parameter $t$
is
$$
 \frac{(n_i-1)!}{t^{n_i}}
 \left(1-e^{-L_i t}\sum_{j=0}^{n_i-1}\frac{(L_i t)^j}{j!}\right).
$$
Expand the product after splitting the $t$ integral at one. Continue
the two halves separately. The empty subset contributes zero since
the two integrals of $t^{\varepsilon-M-1}$ give opposite reciprocals.
For a nonempty subset the gamma quotient is
$\Gamma(J-M+\varepsilon)/\Gamma(q+\varepsilon)$ times
$L_S^{M-J-\varepsilon}$. The gamma recurrence gives the rational
constant and logarithm exactly. All pole coefficients sum to zero.
This checks normalization independently of the corner primitive.
The proof for arbitrary $q$ uses the algebraic identity, with no
regulator required.

~~~sh
python -B weight_eight.py | cmp - weight_eight.json
~~~
