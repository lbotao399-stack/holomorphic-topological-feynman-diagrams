# What a one-fermion operator must do when two M2 branes meet

Work in the zero-flux relative bulk twist of
$U(N)_k\times U(N)_{-k}$ with $k\ne0$.
The two arrows $A_i,B_p$ go in opposite directions as in
[the scalar calculation](baryons.md). The superpotential is
$$
 W=\frac{4\pi}{k}\operatorname{Tr}
      (A_1B_1A_2B_2-A_1B_2A_2B_1).
$$
Use the scalar column $Y_I=(A_1,A_2,B_1,B_2)$ of
[Belin, Singh, Vadalà and Zaffaroni](https://arxiv.org/abs/2512.04146)
(BSVZ). Their two fermion doublets have the flavour labels
interchanged as in (2.11). In particular their contraction with
a variation $F$ of $Y$ is
$$
 \epsilon^{ij}\operatorname{Tr}
 (\psi^A_i F_{A_j}+\psi^B_i F_{B_j}),\qquad
 \epsilon^{12}=\epsilon_{12}=1 .
$$
Here $i,j=1,2$ label the doublet components. Thus, for example,
the field dual to $A_1$ in this contraction is $-\psi^A_2$.
The coefficients $F$ may include other traces.
The whole operator is invariant exactly when $F$ is an equivariant
polynomial vector field on the four matrices.

The transformation in BSVZ (2.13) is
$$
 \mathcal Q\psi^A_i=\frac{4\pi\mathrm i}{k}\epsilon^{pq}B_p A_i B_q,
 \qquad
 \mathcal Q\psi^B_p=-\frac{4\pi\mathrm i}{k}\epsilon^{ij}A_i B_p A_j .
$$
Differentiating $W$ in the four slots gives
$$
 \mathcal Q\left[\epsilon^{ij}\operatorname{Tr}
 (\psi^A_i F_{A_j}+\psi^B_i F_{B_j})\right]
 =-\mathrm i\,\delta_F W .
$$
In the [jet differential](../../../papers/unified/sections/s13_three.tex)
the corresponding odd letter maps to minus the gradient. This phase
does not change the closedness test.

## 1. A necessary condition in every degree

Restrict all four matrices to diagonal entries $Y^{(s)}$ with
brane label $s$. The resulting $F^{(s)}$ are diagonal by invariance
under simultaneous diagonal conjugations. At a pair of branes put
$Y^{(1)}=X+Z,\ Y^{(2)}=X-Z$ and keep all other entries fixed.
Let $M$ be the four by four Jacobian at $Z=0$ of
$(F^{(1)}-F^{(2)})/2$ with respect to $Z$.

**Collision condition.** Every closed operator of the indicated
type satisfies
$$
 \boxed{\operatorname{tr}M=0}
$$
as a polynomial, at each pair. The trace is over four scalar
directions, including the relative gauge direction.

**Proof.** Keep the two colours as a full matrix block. For the
standard Pauli matrices $\sigma_\alpha$, write the block as
$$
 Y_I=X_I1_2+(Z_1)_I\sigma_1+(Z_2)_I\sigma_2+(Z_3)_I\sigma_3 .
$$
Use $S=\operatorname{diag}(1,1,-1,-1)$, the generator of the
relative action on the scalars. The exact block formula is
$$
 W=-\frac{16\pi\mathrm i}{k}\det[S X,Z_1,Z_2,Z_3].
$$
Terms of order zero, one, two and four in the Pauli matrices
cancel under reversal of the trace. For four matrices this follows
from
$$
\operatorname{Tr}(\sigma_\alpha\sigma_\beta\sigma_\gamma
\sigma_\delta)=2(\delta_{\alpha\beta}\delta_{\gamma\delta}
-\delta_{\alpha\gamma}\delta_{\beta\delta}
+\delta_{\alpha\delta}\delta_{\beta\gamma})
$$
with the Euclidean
Pauli metric. The trace of three is $2\mathrm i\epsilon_{\alpha\beta\gamma}$
with $\epsilon_{123}=1$. For example the $X_{A_1}$ coefficient
uses the order $B_1,A_2,B_2$ in the first term and its reverse
in the second, giving $-4\mathrm i$ times the minor in $Wk/(4\pi)$.
Cycling gives the other three cofactors with the two minus signs in $S$.
All other colours have zero cyclic gradients.

At coincidence let $F(X)$ be the common value of the two entries.
The simultaneous $SU(2)$ of the block fixes $X$ and acts irreducibly
on its three traceless components. Equivariance makes the constant
traceless variation zero and the linear one $M Z_\alpha$ for
each $\alpha$. The diagonal splitting above reads off $\alpha=3$.
An infinitesimal gauge transformation on the left node alone with
generator $\sigma_\alpha$ sends the coincident block to a variation
$Z_\alpha=S X$. The same transformation on $F$ gives
$$
 M S X=S F(X).
$$
In the homogeneous cubic part of $\delta_F W$, the varied first
column is therefore $M S X$. Each other column is also varied by
$M$. Taking the linear coefficient in $\det(1+tM)$ gives
$$
 [\delta_F W]_{\mathrm{cubic}}=
 -\frac{16\pi\mathrm i}{k}\operatorname{tr}(M)
 \det[S X,Z_1,Z_2,Z_3].
$$
The polynomial ring has no zero divisors. This proves the condition
without any regularity requirement at $X=0$.

## 2. Why diagonal values detect formal quantum classes

In the [relative complex](isotropic.md) the gauge partners
$\mathbf B$ and the dual matter letters count as one dual
letter each. The gauge cubic, gauge coupling to matter,
Chern–Simons term and $W$ have at most one each. At $n$ loops a
unary term has $n+1$ interaction vertices and $2n+1$ contractions.
Each contraction consumes one dual letter. An insertion with one
dual letter thus leaves at most $1-n$. The one-loop term vanishes
by real Gaussian parity. All higher terms vanish on the insertion.
The same count on the curvature with $n+2$ interaction vertices
gives $1-n$ and the tree identity is gauge invariance and Jacobi.
In particular closedness here holds in the full formal graph
differential $\mathbf Q$.

For non-exactness use the following evaluation of **all** relative
jets. Set $\mathbf B$ and all its jets to zero, set matter letters
to diagonal matrices with independent odd entries and kill their
positive jets. Set the constant ghost and jets above first order
to zero. For the first ghost jet use
$$
 \partial\mathbf c=\mathsf k^{-1}\mu,\qquad
 Q_0\mathbf B=\mathsf k\,\partial\mathbf c+
 [\mathbf c,\mathbf B]-\mu .
$$
Here $\mathsf k$ is the pair of opposite gauge forms and $\mu$
is the matter moment, the coefficient of the infinitesimal gauge
action paired with the odd duals. On each brane the moments at
the two nodes are opposite, so the two entries of
$\mathsf k^{-1}\mu$ agree. Their action on either orientation
of a diagonal bifundamental is zero.

Every $Q_0$ boundary evaluates to zero. In fact the undifferentiated
cyclic gradients vanish on diagonal matrices. The differentiated
gauge action vanishes by the preceding equality, positive jets of
the moment vanish, and the ghost bracket is zero in the diagonal
Lie algebra. This checks the assertion on the generators including
the eliminated gauge sector.

Project the evaluation to one odd matter letter. The result
annihilates **every** $\mathbf Q$ boundary coefficient by coefficient.
Indeed the bulk kernel in one complex direction at $n$ loops
has source degree $n$ plus the degree of the contracted derivative
word. This follows by scaling the $n$ current differentials
containing the sources and the current word in the
[bulk formula](../../../explore/circuit-general/bulk-fourier/README.md).
Including the uncontracted derivatives, the output has at least
$n$ derivatives. Each surviving derivative must be a first ghost
jet, contributing one odd matter letter. For even $n\ge2$ this
cannot survive the projection.

Consequently any collection of the indicated closed words with
independent diagonal values spans a free submodule over
$\mathbb C[[\hbar]]$. Even multiplication by a power of $\hbar$
cannot make a nonzero combination a boundary. This extends the
classical diagonal test of [Choi, Choi and Kim, Appendix C](https://arxiv.org/abs/2609.19297)
to the bulk graph differential.

Conversely the derivative-free one-fermion part of **any** closed
relative word, after the gauge-pair projection, obeys the collision
condition. Project its variation to pure derivative-free scalars.
Only the tree cyclic gradient contributes. The substitution for a
ghost jet always gives at least one odd letter. A differentiated
matter letter either keeps derivatives or introduces an odd
letter through the moment. In the classical projection one sets
$\mathbf B=Q_0\mathbf B=0$ with all derivatives before imposing
diagonality. The ideal is $Q_0$-stable. Thus cancellation of the
pure scalar variation requires $\delta_F W=0$ on the full matrices.
The same argument applies at every formal order.

See [the first rank-dependent sector](fortuity.md) for sufficiency
and the full flavour representation through order $x^{N+1}$.
