# The central field and the ordering of D8 stacks

## When a Cartan test is sufficient

Use the [first-jet differential](README.md) in the local invariant
Chevalley–Eilenberg complex. Specialize to a product of general linear
algebras, fundamental trace on each, and a density formed from **first
jets only**, invariant under the gauge groups and $SL_4$. At arity eight
and derivative multidegree $(2,2,2,2)$ its class is zero if and only if
it vanishes on all the two-colour planes of [the theta calculation](cartan.md).

First, commuting exponential waves of total momentum zero are cycles,
so they kill any exact density or total derivative. Conversely, the
first derivatives of Cartan ghosts are odd variables valued in
$\mathfrak h\otimes(\mathbb C^4)^*$. The $SL_4$ invariant part of
their eighth exterior power has Cartan Young diagram $(4,4)$.
Indeed the alternating projector on eight paired slots couples
transposed Young diagrams on the two factors. The only $SL_4$
singlet diagram of size eight is $(2,2,2,2)$. The plane test fills
the first four slots by one Cartan vector $x$ and the last four
by $y$, once in each derivative direction. The tests span the dual
of the $(4,4)$ component. Their span is $GL(\mathfrak h)$-stable and
nonzero, since the coordinate two-plane pairs to one with the
corresponding eight-variable exterior monomial. Irreducibility gives
the assertion, also before taking Weyl invariants. If the Cartan has
dimension one the component itself vanishes.

For completeness the diagonal injection here is the odd-only case
of the [trace argument for first modes](../../../../explore/six-d-Q3/lifting/relative.md).
Every graded matrix commutator of two first jets is an exact
replacement inside a trace product by the second-jet formula.
Modulo these replacements each word in a trace is an exterior
monomial in four symbols. Contract $k$ such words against the colour
antisymmetrizer on $k$ copies of the defining representation.
The identity permutation gives their trace product. All other
permutations give fewer traces, with odd factors moved in the
original order with their Koszul signs. Induction spans trace
polynomials by these contractions. They vanish identically for
$k>N$. On diagonal matrices only distinct eigenvalue assignments
survive. Equal odd monomials cancel in pairs, and all remaining
multisets have disjoint monomial supports with nonzero multiplicity.
This proves injectivity. Apply the argument to each block separately.
The finite-degree invariant projection preserves the primitive.
No injectivity assumption on cochains involving higher jets is needed.

Consequently the single-trace tree has zero class at every $N$.
On the diagonal its gradient has entries $5x_i^4$ and the trace
Casimir pairs equal labels, giving the fourth power of a zero wedge.
The [two-term primitive](primitive.json) verifies the identity off
the diagonal. The bare sum contains distinct triples only. This
settles the single-trace $U(2)$ question, including external
$\mathbf1$ legs.

## Determining the quintic

In the [same normalization](README.md) write the coefficients of the
most general quintic with at most two traces as

$$
\mathscr P(X)=A N\operatorname{tr}X^5+
B\operatorname{tr}X\,\operatorname{tr}X^4+
C\operatorname{tr}X^2\,\operatorname{tr}X^3,
\qquad a_{\mathscr P}=\frac1{3840\pi^4}.
$$

Here $A,B,C$ are scalar coefficients. On the plane with diagonal
entries $x_i,y_i$ write $u_i=(x_i,y_i)$ for the pair at label $i$.
For two such pairs $[u_i,u_j]=x_i y_j-y_i x_j$. The bracket pairs
the two polarized fourth powers $u_i^4,u_j^4$ to $[u_i,u_j]^4$,
by the binomial expansion on four opposite momentum pairs.
The full $\mathscr Q^{\rm g}_{\mathscr P}$ multiplies this pairing
of the components of $\nabla\mathscr P/5$ by $120^2/2=7200$.

The contribution of label $j$ to gradient component $i$ is

$$
A u_i^4+\tfrac{4B}5 u_i^3u_j+\tfrac{3C}5 u_i^2u_j^2+
\tfrac{2C}5 u_i u_j^3+\tfrac{B}{5} u_j^4 .
$$

For a third label $k$ the three minors in cyclic order are
$\xi=[u_j,u_k]$, $\eta=[u_k,u_i]$, $\zeta=[u_i,u_j]$.
For formal scalar variables $z,t$,

$$
[u_i+zu_j,u_i+tu_k]^4=(zt\,\xi-t\,\eta-z\,\zeta)^4.
$$

The five signed coefficients $w_0,\ldots,w_4$ read from the gradient
after division by binomial coefficients and inclusion of wedge signs are
$(B/5,-C/10,C/10,-B/5,A)$. For a monomial
$\xi^r\eta^s\zeta^t$ of degree four, the first and second gradients
use respectively $4-s$ and $4-t$ slots from $j,k$. Thus the
coefficient at $i$, divided by the multinomial coefficient, is $w_s w_t$.
Cyclically averaging the ordered sum gives

$$
\frac{\mathscr Q^{\rm g}_{\mathscr P}|_C}{14400}+o'|_C
=\frac{1}{6}
\sum_{\substack{1\le i,j,k\le N\\ \mathrm{ordered\ eigenvalue\ labels}}}
\ \sum_{\substack{r+s+t=4\\ \mathrm{multinomial\ terms}}}
\frac{4!}{r!s!t!}\xi^r\eta^s\zeta^t
\left(w_rw_s+w_sw_t+w_tw_r+1\right).
$$

The ordered sum includes coincident labels. Its bare part is
$(\xi+\eta+\zeta)^4$ and vanishes on repeated labels.
For three distinct labels the three minors are independent polynomial
coordinates on a dense set. All terms involving at least two different
minors have degree positive in each of the three labels, hence cannot
cancel against another unordered triple. The part containing only one
minor is $3N$ times the sum of ordered fourth powers. It must also
vanish. For $N\ge3$ this leaves exactly four equations.

| Exponents up to permutation | Coefficient required to vanish |
|---|---|
| $(0,1,3)$ | $1-w_0^2$ |
| $(1,1,2)$ | $1-w_2^2$ |
| $(0,2,2)$ | $1+w_2^2+2w_0w_2$ |
| $(0,0,4)$ | $1+w_0^2+2w_0A$ |

It follows that $w_0=-w_2=-A$, $A^2=1$, hence
$(A,B,C)=\pm(1,-5,10)$. All four equations hold before the sum.
Keeping the $-5$ term is essential even on traceless external fields.
Its derivative can land on an internal central leg.

For example at $\mathfrak{sl}_3$, write $Y$ for a traceless matrix and
$u$ for the coefficient of $\mathbf1$. Newton identities give

$$
\mathscr P(Y)=\tfrac{25}{2}\operatorname{tr}Y^2\operatorname{tr}Y^3,
\qquad
\left.\frac{d}{du}\mathscr P(Y+u\mathbf1)\right|_{u=0}
=30(\operatorname{tr}Y^2)^2 .
$$

Using $[\mathscr Q^{\rm s}_{23,23}]=-256[o']$ from the
[traceless calculation](../D8.md), the traceless bracket contributes
$-40000[o']$ and the centre restores $+25600[o']$. The sum is
$-14400[o']$.

## Several gauge blocks

Take a direct product of unitary stacks with independent trace metrics,
no propagating bifundamental fields, and diagonal entries $x_i$ in the
union of the blocks. Use the same polynomial on the full block diagonal
matrix and add

$$
\sum_{\substack{i<j\\ \mathrm{eigenvalue\ pairs}}}
\sigma_{ij}(x_i-x_j)^5,\qquad
\sigma_{ji}=-\sigma_{ij}.
$$

The signs are constant on block pairs, zero in each block, and $\pm1$
between different blocks. The polynomial is invariant in each block.
For each $i$ the new contribution to the gradient divided by five is
the sum of $\sigma_{ij}(u_i-u_j)^4$ over neighbours $j$.

The cross bracket with the original polynomial vanishes. Pairing a
quartic with $(u_i-u_j)^4$ substitutes
$u_l\mapsto [u_l,u_i-u_j]$ in its four slots. The values substituted at
$i,j$ coincide, so the difference of the two gradient components of a
symmetric polynomial is zero. The added term squared contributes
the following coefficient to the fourth power of each triangle area,

$$
\sigma_{ij}\sigma_{ik}+\sigma_{ji}\sigma_{jk}+\sigma_{ki}\sigma_{kj}.
$$

The bare anomaly now contains only triples inside one block. The
unchanged tree was computed with the full diagonal metric, which
is also the direct sum metric. Hence the required coefficient is zero
inside one block and one otherwise.

| Labels of the triangle | Coefficient | Residual |
|---|---:|---:|
| One stack | 0 | 0 |
| Two stacks | 1 | 0 |
| Three stacks in a linear order | 1 | 0 |
| Three stacks in a directed cycle | $-3$ | $-4$ |

A term containing all three labels isolates each triangle. Thus the
master equation through order two holds precisely for transitive signs.
Indeed $i$ preceding $j$ and $j$ preceding $k$ forces $i$ to precede
$k$, since the other option creates a directed triangle. The first-jet
argument upgrades the plane calculation to all fields. This is a
statement about the indicated family of contact interactions.

In the positive branch, adding $2 n_{\rm L}\operatorname{tr}X^5$
with the mixed coefficients held fixed shifts the residual by

$$
-4 n_{\rm L}
\sum_{\substack{i<j\\\mathrm{eigenvalue\ pairs}}}[u_i,u_j]^4 .
$$

This follows by pairing $u_i^4$ with the $-u_j^4$ term of the gradient.
The contact family therefore selects $n_{\rm L}=0$ at total rank at
least two, under the [specified flux assumptions](phase.md).
[Exact replay](verify_levels.py) differentiates the full quintic by
rational interpolation, including a nonzero incoming level.
