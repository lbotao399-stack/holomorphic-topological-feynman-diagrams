# Which M2 lines can carry finite colour?

Consider the [regular algebra](regular.md) with $K\ge2$ and
$\epsilon_1=\hbar/(4\pi^2)\ne0$. Here $K$ counts colours and
$\hbar$ is the bulk loop parameter. Work in a numerical fibre
of the polynomial algebra. The word “line” here means a module
of this mode algebra. No Hilbert-space or brane stability
condition is imposed.

## A trace obstruction for any finite state space

Let $\rho(X)=T_{0,0}(X)$ be the zero mode of a traceless
matrix $X$. Write $S_{m,n}$ for the image of the physical
identity mode $e\,t_{m,n}$, also at $e=0$. Use the
[heat commutator](jump.md) at $n=1$ and the
[linear projection](coproduct.md). For traceless $X,Y$ the
classical term is $T_{1,1}([X,Y])$, the length-one correction is
$$
 \alpha\rho(\pi\{X,Y\})+\frac eK\operatorname{tr}(XY)S_{0,0},
$$
and the length-two term has symmetrized symbol at the dual
traceless matrix $H$
$$
 \frac{\epsilon_1}2\operatorname{tr}([H,X][H,Y]).
$$
Here $\pi$ projects to traceless matrices and braces denote the
matrix anticommutator.

Take traceless Hermitian matrices $X_i$ orthonormal for the
defining trace. The completeness identity and the quadratic
Casimir in this trace convention are
$$
 \sum_{\substack{1\le i<K^2\\\mathrm{trace\ basis}}}
 X_i H X_i=\operatorname{tr}(H)1-\frac HK,\qquad
 C_2=\sum_{\substack{1\le i<K^2\\\mathrm{trace\ basis}}}
             \rho(X_i)^2 .
$$
Set $X=Y=X_i$ and sum. The commutator colour vanishes and
the summed anticommutator is scalar. The quadratic symbol
becomes $-\epsilon_1 K\operatorname{tr}(H^2)$. Therefore
$$
 \sum_{\substack{1\le i<K^2\\\mathrm{trace\ basis}}}
 [T_{1,0}(X_i),T_{0,1}(X_i)]
 =-K\epsilon_1 C_2+\frac{K^2-1}{K}[S_{1,0},S_{0,1}],
 \qquad [S_{1,0},S_{0,1}]=eS_{0,0}.
$$

On any finite-dimensional state space the trace of every
commutator vanishes. Hence $\operatorname{Tr}C_2=0$.
Unitarize the finite-dimensional zero-mode action on $SU(K)$
by averaging a positive inner product. Then each $\rho(X_i)$ is
Hermitian and $\operatorname{Tr}C_2$ is a sum of squared norms.
It vanishes only for trivial colour. Equivariance and perfectness
kill every traceless jet. With $e\ne0$ the equal-colour
commutator for $z,w^{n+1}$ and its rotations then kill every
$S_{m,n}$. With $e=0$ exactly the independent central polynomial
factor remains.

Thus a nontrivial colour requires infinitely many line states
even when its representation of the constant colours is finite.
The term enforcing this is the ordered ghost jump.

## A single finite colour type

Let the zero-mode space be $V\otimes H$, with $V$ a nontrivial
finite-dimensional irreducible colour representation and $H$
its multiplicity space. On $H$ the first transverse and second
coordinate modes require operators $p,q$ with invertible central
commutator $\beta=[p,q]$. The [highest-weight calculation](highest.md)
gives **all** possibilities for $K\ge3$. Here $\epsilon_3=-K\epsilon_1-\epsilon_2$
and $e^2=-\epsilon_2\epsilon_3$.

| $V$ | condition | $\beta$ | $S_{0,0}$ if $e\ne0$ |
|---|---|---|---|
| defining $\mathbb C^K$ | $\epsilon_2\ne0$ | $\epsilon_2$ | $e/\epsilon_2$ |
| dual defining | $\epsilon_3\ne0$ | $\epsilon_3$ | $e/\epsilon_3$ |
| $\operatorname{Sym}^m\mathbb C^K$, $m\ge2$ | $\epsilon_2=m\epsilon_1$ | $\epsilon_1$ | $e/\epsilon_1$ |
| dual symmetric power, $m\ge2$ | $\epsilon_3=m\epsilon_1$ | $\epsilon_1$ | $e/\epsilon_1$ |
| $\bigwedge^j\mathbb C^K$, $2\le j\le K-2$ | $\epsilon_2=-j\epsilon_1$ | $-\epsilon_1$ | $-e/\epsilon_1$ |

For $K=2$ the symmetric and dual symmetric rows hold for the
same colour type. The defining type admits either nonzero
root, with
$$
 (\beta-\epsilon_2)(\beta-\epsilon_3)=0 .
$$
At the double root there are [nonsplit extensions](oscillators.md#the-double-root).
The table imposes no irreducibility condition on $H$.
For $e=0$ the central modes instead act independently, commuting
with the Weyl pair. The two commutative ends
$\alpha=\mp K\epsilon_1/4$ select the defining and dual types,
respectively, both with $\beta=-K\epsilon_1$.

The [all-jet action](oscillators.md) is
$$
 T_{m,n}(X)=\rho(X)\otimes\operatorname{Sym}(p^m q^n),\qquad
 S_{m,n}=\frac e\beta\operatorname{Sym}(p^m q^n)\quad(e\ne0),
$$
where $\operatorname{Sym}$ averages the orders of the two
operators. In particular the exterior and symmetric sectors
have opposite transverse commutators at the indicated couplings.
For example, at $K=4,\ \epsilon_2=\epsilon_3=-2\epsilon_1$ the
two four-dimensional types have $\beta=-2\epsilon_1$. The
six-dimensional exterior type has $\beta=-\epsilon_1$, twice
their scalar charge.

The [full list](highest.md) allows the irreducible colour
space itself to be infinite-dimensional of highest weight.
It also explains why the finite-colour assumption matters at
the two commutative ends. A module with several different
colour types is outside this classification.

[Exact checks](modules.py) · [replay](modules.log).
