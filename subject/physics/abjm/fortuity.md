# The first rank-dependent one-fermion classes at every rank

In the [zero-flux complex](collision.md) take one odd matter
letter, no derivatives and $2d+1$ scalars. This contributes at
$x^{d+2}$ with $x$ counting $\Delta+J_3$ in
[BSVZ](https://arxiv.org/abs/2512.04146). Work modulo boundaries and
the restrictions of trace words closed at **every** matrix size.
Here a trace word can be a linear combination of products of
nonempty traces with coefficients independent of size. This is
the ordinary mesonic notion of fortuity. It allows a rank-specific
class to factor in a baryonic description.

**Theorem.** At rank $N\ge1$ this quotient vanishes for $d<N-1$.
For $d=N-1$ it is free over $\mathbb C[[\hbar]]$ with flavour
representation
$$
 \boxed{\displaystyle
 \operatorname{Sym}^{N-1}(\mathbf 2,\mathbf 2)
 =
 \bigoplus_{j=0}^{\lfloor(N-1)/2\rfloor}
  (\mathbf{N-2j},\mathbf{N-2j}),\qquad
 \dim_{\mathbb C}\operatorname{Sym}^{N-1}(\mathbf 2,\mathbf 2)
 =\binom{N+2}{3}.}
$$
The two numbers denote representation dimensions for the two flavour
$SU(2)$ groups. For $d\le N-1$ a polynomial diagonal one-fermion
symbol with the correct brane charges and permutation symmetry lifts
to a closed matrix word **if and only if** its [collision trace](collision.md)
vanishes. This last assertion concerns the image on the diagonal.

| $N$ | order | rank-dependent multiplets | number of components |
|---|---|---|---|
| 1 | $x^2$ | $(1,1)$ | 1 |
| 2 | $x^3$ | $(2,2)$ | 4 |
| 3 | $x^4$ | $(3,3)+(1,1)$ | 10 |
| 4 | $x^5$ | $(4,4)+(2,2)$ | 20 |
| 5 | $x^6$ | $(5,5)+(3,3)+(1,1)$ | 35 |
| 6 | $x^7$ | $(6,6)+(4,4)+(2,2)$ | 56 |

The first four rows agree with BSVZ and
[Behan and de Gioia, §4](https://arxiv.org/abs/2512.23603).
[Choi, Choi and Kim, (4.46) and Appendix C](https://arxiv.org/abs/2609.19297)
give the $(N,N)$ family using two opposite baryons. We obtain all
summands from a single difference of colour determinants.
No assumption about black hole microstates or summing monopole
sectors enters this calculation.

## 1. The determinant difference

Let $t^{ip}$ be four independent scalar coefficients,
$i,p=1,2$. Form the two meson matrices and the corresponding
one-brane polynomial
$$
 L=t^{ip} A_i B_p,\qquad R=t^{ip} B_p A_i,\qquad
 q(Y)=t^{ip} A_i B_p \quad\text{on scalar entries}.
$$
For any square matrix $L$ take $e_m(L)=[u^m]\det(1+uL)$.
For a list of scalars the same notation means the elementary
symmetric polynomial, with $e_0=1$. Use
$$
 \Delta_m=e_m(L)-e_m(R).
$$
As a formal polynomial in traces this vanishes for $m=0,1$
and evaluates to zero for $m>N$ at size $N$.

We give a recursion for an odd word whose variation is
$(4\pi\mathrm i/k)\Delta_m/\det t$. In each term of
$\operatorname{Tr}L^j-\operatorname{Tr}R^j$, cycle the second
trace to start at $A_{i_1}$. The two lists of $B$ labels are
$$
 (p_1,p_2,\ldots,p_j),\qquad(p_2,\ldots,p_j,p_1).
$$
Move $p_1$ right successively. At each interchange use the word
**before** the interchange with
$$
 B_{p_1} A_{i_l} B_{p_l}\longmapsto
 \epsilon_{p_1p_l}\psi^A_{i_l},\qquad 2\le l\le j .
$$
Add all these words with the original coefficients. Divide by
$\det t$ and call the result $U_j$. This is polynomial, since
$$
 t^{i_1p_1}t^{i_lp_l}\epsilon_{p_1p_l}
 =(\det t)\epsilon^{i_1 i_l}.
$$
The telescoping differences give
$$
 \mathcal Q U_j=\frac{4\pi\mathrm i}{k}
 \frac{\operatorname{Tr}L^j-\operatorname{Tr}R^j}{\det t}.
$$
In particular $U_1=0$. Starting with $V_0=0$, take
$$
 m V_m=\sum_{\substack{j=1\\\mathrm{Newton\ recurrence}}}^{m}
 (-1)^{j-1}
 \left(V_{m-j}\operatorname{Tr}L^j+ e_{m-j}(R) U_j\right).
$$
Differentiating $\det(1+uL)$ in $u$ gives the same recurrence
for $m e_m(L)$ with summands $(-1)^{j-1}e_{m-j}(L)\operatorname{Tr}L^j$.
Subtracting the two recurrences proves
$$
 \boxed{\displaystyle
 \mathcal Q V_m=\frac{4\pi\mathrm i}{k}\frac{\Delta_m}{\det t}.}
$$
The quotient is a polynomial identity also at singular $t$.
The coefficients of $V_{N+1}$ in $t$ are the promised operators.
There are $N-1$ powers of $t$, one fermion and $2N-1$ scalars.
At size $N$ their closure follows before imposing any field
equations. [Dual-letter counting](collision.md) excludes all
higher corrections.

## 2. Where closure fails, and why no coefficient is lost

Test these same trace expressions at any larger rank with one
two-colour block and all other colours diagonal. On the two-colour
block the two traces agree and
$$
\begin{aligned}
 \det L-\det R
 &=-\tfrac12(\operatorname{Tr}L^2-\operatorname{Tr}R^2)\\
 &=-(\det t)\operatorname{Tr}(A_1 B_1 A_2 B_2-A_1 B_2 A_2 B_1).
\end{aligned}
$$
Indeed terms with equal $A$ or equal $B$ labels cancel by
cyclicity. The other two pairings have opposite signs. The
one-colour factors in the two generating determinants are
identical. Thus on this block and any number of spectators
$$
 \frac{\Delta_{N+1}}{\det t}
 =-\frac{k}{4\pi} W\,
 e_{N-1}\big(q(Y^{(3)}),q(Y^{(4)}),\ldots\big).
$$
Since $\mathcal Q V_{N+1}=-\mathrm i\delta_F W$,
the [cubic coefficient at coincidence](collision.md) gives the
exact collision trace of the lifted word
$$
 \boxed{\displaystyle \operatorname{tr} M=
 e_{N-1}\big(q(Y^{(3)}),q(Y^{(4)}),\ldots\big).}
$$
At size $N+1$ the right side is the product on $N-1$ independent
spectators. Its coefficients are independent. Assign a single
nonzero $A_i$ and $B_p$, both one, on each spectator. Each
assignment selects one monomial of degree $N-1$ in the four
entries of $t$, and every monomial occurs this way.

To use this test at size $N$ we need uniqueness of continuation
of the **diagonal symbol**. For a scalar meson monomial $f$
of bidegree $(l,l)$, $l>0$, put
$$
 p(f)=\sum_{\substack{s=1\\\mathrm{brane\ labels}}}^{N}
     f(Y^{(s)}).
$$
A diagonal vector field at the marked brane $s$ has a unique
expression for $d\le N-1$ as a linear combination of
$$
 F(Y^{(s)})\prod_{j=1}^r p(f_j).
$$
Here the $A$ components of $F$ have bidegree $(l+1,l)$
and the $B$ components $(l,l+1)$, with $l$ plus the meson
degrees of the $f_j$ equal to $d$. These are the charges under
independent relative transformations of the diagonal entries.
Use the monomial basis for each component and unordered lists
for the $f_j$. To prove uniqueness and spanning, first separate
the $s$ entry and symmetrize monomials on the $N-1$ other entries.
The product above has as its top term all $r$ factors on distinct
other entries. Distinct lists have disjoint top orbits, with
nonzero integer coefficients. The remaining terms occupy fewer
other entries. Since $r\le d\le N-1$, this change of basis is
triangular and invertible.

The continuation is thus fixed by a rank-$N$ diagonal value.
The value of a universal closed word has zero collision trace
also at size $N+1$. A boundary has zero diagonal projection
[at every order](collision.md). The product test therefore proves
independence even modulo both types of words, including over
$\mathbb C[[\hbar]]$. For $N=1$ continuation uses only the
single marked brane and the test uses the empty product at size two.

## 3. Exhaustion in the trace algebra

There is no scalar trace relation with at most $N$ pairs of
arrows. With $N+1$ pairs all relations are generated by
antisymmetrizing at **either** of the two nodes. For clarity,
polarize the $A$ and $B$ slots separately. At each node pair
the fundamental with the dual in all permutation orders. These
pairings span by invariant theory. With at most $N$ slots they
are independent by assigning distinct colours. With $N+1$ the
kernel at a node is the alternating sum. Indeed, assign equal
colours to one pair and distinct colours elsewhere. A relation
forces the coefficients of permutations differing by this
transposition to be opposite. Every transposition is obtained,
and the alternating sum vanishes by exterior degree. The kernel
of the tensor product of the two pairing maps is the sum of
their kernels tensored with the other full factor. Restoring
the two flavours by symmetrization is exact by averaging.

When one node is antisymmetrized the pairing at the other groups
the arrows into $N+1$ mesons. The alternating sum is precisely
a polarized $e_{N+1}(L)$ or $e_{N+1}(R)$. The mesons are
symmetric slots, as a simultaneous permutation conjugates the
alternation. Thus these two sets of coefficients span all
relations, including when the arrows have repeated flavours.

Now lift a rank-$N$ closed one-fermion word to traces and vary
it formally. Its scalar variation involves $d+2$ pairs. For
$d<N-1$ the variation must already vanish formally. For $d=N-1$
it is a linear combination of the two sets just described.
At **any** size the variation has zero diagonal value because
each cyclic gradient vanishes there. On $N+1$ diagonal entries
the two determinant expressions agree coefficient by coefficient,
and those coefficients are independent by the product test.
Consequently only the differences $\Delta_{N+1}$ occur.
Since $\Delta_{N+1}$ is divisible by $\det t$, the variation lies
in the span of the coefficients of $\Delta_{N+1}/\det t$.
Subtracting the corresponding combination of $V_{N+1}$ leaves
a word closed at every size. This proves exhaustion, also for
words whose diagonal values vanish. The same subtraction works
at each formal order.

The determinant of the two by two coefficient matrix is a flavour
singlet. Degree $r$ polynomials in $t$ restricted to $t^{ip}=v^i w^p$
span the symmetric powers of the two doublets separately, of
dimension $(r+1)^2$. Their kernel consists of multiples of the
determinant. Indeed the quotient by that polynomial has dimension
$\binom{r+3}{3}-\binom{r+1}{3}=(r+1)^2$. Iteration with $r=N-1$
gives the decomposition in the theorem.

## 4. Reconstructing a lift from diagonal data

Hold the $p(f)$ in §2 formally fixed. The collision trace is the
ordinary four-variable divergence of $F$ in that expansion, with
the marked brane set to $X$. In fact the first variations of any
global power sum under the opposite pair displacements cancel.
In the divergence polynomial substitute
$$
 p(f)=2 f(X)+\sum_{\substack{s=3\\\mathrm{spectator\ branes}}}^{N} f(Y^{(s)}).
$$
Before specializing the number of spectators, this is an invertible
translation in the formal power sums. Expand the spectator products
into distinct-brane sums by [inclusion and exclusion](relations.md).
At size $N\ge2$ only terms of length above $N-2$ disappear. Terms
of shorter length are independent over the polynomials in $X$
by their distinct monomial orbits. Through $d=N-1$ the only possible
missing terms are therefore at $d=N-1$, of length $N-1$ with
each factor bilinear and constant coefficient in $X$.
Precisely these are spanned by the collision traces of $V_{N+1}$.
Subtract their diagonal symbols. The remaining divergence is
identically zero in the independent power sums. At $N=1,d=0$
the missing term is the constant divergence, removed by $V_2$.

It remains to lift a divergence-free one-brane vector field.
For meson degree $l$ its $A$ components belong to the product of
a doublet with the symmetric powers of degrees $l+1,l$, and
likewise with the nodes exchanged for the $B$ components.
Splitting off the contraction with the doublet gives
$$
 (l+3,l+1)+(l+1,l+3)+2(l+1,l+1).
$$
Divergence maps onto one $(l+1,l+1)$, since
$\operatorname{div}(Y f)=(4+2l) f$ for $f$ of bidegree $(l,l)$.
The other three summands have the following universal lifts.

* Vary $A_2$ alone by $A_1(B_1 A_1)^l$. The two terms in
  $\delta_F W$ agree by cyclicity. The orbit spans $(l+3,l+1)$,
  since all scalar labels are highest weight and the variation
  differentiates the lower weight component.
* Exchange $A,B$ for $(l+1,l+3)$.
* Vary $A_i$ by $(A_1B_1)^l A_i$ and $B_p$ by
  $-B_p(A_1B_1)^l$. This is a left gauge variation and gives
  the other $(l+1,l+1)$, nonzero on the diagonal.

Each global factor lifts by any alternating trace with the
specified labels. Multiplication by these scalar words preserves
closure by the tree derivation and the one-dual-letter count.
This proves sufficiency.

For a direct diagonal representative modulo universal classes,
use $e_j(q)$ on **all** branes. At the marked brane $s$ take
$$
 \boxed{\displaystyle
 Y^{(s)}\sum_{\substack{j=0\\\mathrm{power\ series}}}^{N-1}
 \frac{(-1)^j(j+1)}{4+2j}
 q(Y^{(s)})^j e_{N-1-j}(q).}
$$
Indeed the formal divergence cancels $4+2j$. The remaining
coefficient is
$$
 [u^{N-1}]\ \frac{\prod_{s=1}^N(1+u q(Y^{(s)}))}
                         {(1+u q(X))^2},
$$
which gives the spectator polynomial at coincidence for every
size. Hence the difference from the constructed operator lifts
by the universal fields above. At $N=2$ this is
$Y^{(s)}(p(q)/4-q(Y^{(s)})/3)$. Multiplying by $-3$ gives
precisely the ratio in BSVZ (4.28).

[Exact replay](fortuity.py) · [output](fortuity.log) ·
[the complete order-$x^3$ calculation](cubic.md).
