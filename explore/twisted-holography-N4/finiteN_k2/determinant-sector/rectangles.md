# All widths and heights at one auxiliary flavour

Use exactly the original differential, endpoint variables, relative weights,
and four invariant contractions of the [width-two proof](README.md).
Let $n\ge1$ denote rectangle width and $q\ge1$ its height. The character
is $\det^n\otimes\det^n$, the partition is $(n,\ldots,n)$ with $q$ rows,
and the letter number is $nq$. For every nonnegative rank $N$, the entire
cohomology of this summand is

\[
\begin{aligned}
H^0&=\mathbb Q\quad\text{exactly when }q\le N,\\
H^{-2b-1}&=\mathbb Q\quad\text{exactly when }
1\le b\le n-1\text{ and }q\ge N+b+1,
\end{aligned}
\]

and every unlisted group is zero. Each displayed $\mathbb Q$ is one
highest-weight multiplicity, hence one copy of its left/right Schur
representation. Negative-ghost classes have exactly zero Berezin image.
This proof classifies rectangular summands. The separate
[full-module proof](all_partitions.md) computes all partitions and proves
the complete one-flavour auxiliary onset; higher flavours remain open.

## Polynomial regularity and a complete basis

Multiply the four rational $X^{-1}$-contractions by $(\det X)^n$.
The calculation at $X=\operatorname{diag}(t,1,\ldots,1)$ gives this full basis
before imposing a nonnegative power of $m$:

\[
\begin{array}{c|l}
g&\text{restrictions at }X=1\\\hline
0&u^a,\quad0\le a\le q,\\
-2b-1&z^bvu^a,\ z^bwu^a,
  \quad0\le b\le n-1,\ 0\le a\le q-1,\\
-2b&z^bu^a+a z^{b-1}vwu^{a-1},
  \quad1\le b\le n,\ 0\le a\le q-1,\\
-2b&z^bu^a,
  \quad1\le b\le n-1,\ 1\le a\le q.
\end{array}
\]

There are $1+4qn$ vectors. A zero-coefficient term with a negative exponent
is absent. At every fixed endpoint degree there are only the two even
contraction monomials, or one odd monomial for each exterior endpoint.
The odd vectors have maximum pole $b+1$. The first even combination cancels
that pole and has maximum pole $b$. These observations give the upper
ranges in $b$; the exterior relations give the ranges in $a$. Above those
ranges there is no further independent monomial that could cancel the next
pole. Equivalently, the two hook summands of
$\Lambda^a\otimes\operatorname{Sym}^b$ must fit in the width-$n$ rectangle.

The determinant is the only possible denominator. Its generic divisor
therefore detects polynomial extension, as proved in the width-two case.
Multiply $z^bu^a v^\epsilon w^\eta$ by $m^{N-a+b}$, and remove terms with a
negative $m$-exponent. This is the original charge condition, with no
localization at $m$.

## The full relative quotient

The original relative operator kills the first even combination, identifies
the two odd representatives, and kills the bottom degree $-2n$. A basis
of the quotient is

\[
\begin{array}{c|c|c}
g&\text{representative}&\text{range}\\\hline
0&m^{N-a}u^a&0\le a\le\min(q,N),\\
-2b-1&m^{N-a+b}z^bvu^a&
0\le b\le n-1,\ 0\le a\le\min(q-1,N+b),\\
-2b&m^{N-a+b}z^bu^a&
1\le b\le n-1,\ 1\le a\le\min(q,N+b).
\end{array}
\]

All even-to-odd maps vanish. For $b\ge1$, the remaining maps are exactly

\[
\begin{aligned}
\Delta(m^{N-a+b}z^bvu^a)
={}&(q-a)m^{N-a+b}z^bu^a\\
&+\frac{(N+b-a)(a+b+1)}{a+1}
m^{N-a+b-1}z^bu^{a+1}.
\end{aligned}
\]

The absent $a=0$ target is zero. For $b=0$, the target includes that
vector, and the map is

\[
\Delta(m^{N-a}vu^a)
=(q-a)m^{N-a}u^a+(N-a)m^{N-a-1}u^{a+1}.
\]

This last matrix has full column rank, with a one-dimensional cokernel
exactly when $N\ge q$. For $b\ge1$ and $q\le N+b$, the matrix is square
and its shifted diagonal is nonzero. For $q\ge N+b+1$, it has $N+b+1$
columns and $N+b$ rows. The first $N+b$ shifted diagonal entries are
nonzero, so its kernel has dimension one and its cokernel is zero. These
finite matrix formulas prove the stated cohomology at arbitrary integers;
finite checks are independent controls on that proof.

## Explicit cycles and original relative primitives

For $q\ge N+b+1$, a nonzero relative cycle is

\[
\sum_{a=0}^{N+b}(-1)^a
\binom{a+b}{b}\frac{\binom{N+b}{a}}{\binom{q-1}{a}}
m^{N-a+b}z^bvu^a.
\]

Its first coefficient is one. No even-to-odd image exists in the quotient,
so it is non-exact. At the first height $q=N+b+1$, its complete original
differential is

\[
\begin{aligned}
&\Delta\!\left(\sum_{a=0}^{N+b}(-1)^a\binom{a+b}{b}
m^{N-a+b}z^bvu^a\right)\\
&\quad=(N+2b+1)R\!\left(\sum_{a=0}^{N+b}(-1)^a
\binom{a+b-1}{b-1}m^{N-a+b}z^{b-1}vu^a\right).
\end{aligned}
\]

The minimal width is $n=b+1$. The first rectangle for this ghost degree
therefore has $(b+1)(N+b+1)$ letters and ghost number $-2b-1$. These
classes all belong to the **one-flavour** complex; that degree must not be
identified with the different conjectural degree $1-(k+1)^2$ at flavour
number $k$.

For polynomial extension, write $u,v,z$ with the inverse matrix inserted
and multiply by $(\det X)^{b+1}$. The complementary-minor identity makes
$\det(X)u^{a+1}$ polynomial. Apply $\sum_i b_i\partial_{\beta_i}$, multiply
by $(b^{\mathsf T}\operatorname{adj}(X)c)^b/(a+1)$, and obtain the polynomial
extension of each cycle summand. Replacing one adjugate factor by $\det X$
gives the primitive summand. Higher widths multiply both by the additional
power of $\det X$. Thus the dense-chart equality is a global polynomial
identity in the original variables.

Every cycle has $2b+1$ antifields and integrates to zero term by term.
The proof therefore identifies an actual kernel, including a representative
and a relative primitive of its original differential.

## Independent checks

The rational certificate compares the complete invariant matrices to
separately enumerated original highest-weight complexes, including widths
three, four and five. It checks the cycles, non-exactness, complete relative
relations, and original relative primitives. Omitting the highest cycle term
destroys closure.

The [independent original meson-engine checks](README.md#5-independent-exact-checks-and-scope)
also reach the first width-three rectangle at ranks zero, one and two,
and the first width-four rectangle at rank zero. In every case the
constructed rational class attains the separate finite-field upper bound
of one in its highest negative ghost degree. The other finite-field
dimensions are kept explicitly separate from the rational theorem.
