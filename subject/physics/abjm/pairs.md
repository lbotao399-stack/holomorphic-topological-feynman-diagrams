# Protected products of the first rank-dependent ABJM operators

Use the [determinant words](fortuity.md) $V_{N+1}(t)$ themselves
in the relative zero-flux complex of $U(N)_k\times U(N)_{-k}$,
$k\ne0$. The marked product of two such words equals their
ordinary product in formal cohomology. All unordered pairs of
distinct coefficients are independent over $\mathbb C[[\hbar]]$.
At order $x^{2N+2}$ they give
$$
 \Lambda^2\operatorname{Sym}^{N-1}(\mathbf2,\mathbf2),
 \qquad
 \binom{\binom{N+2}{3}}{2}=0,6,45,190,595,\ldots
$$
starting at $N=1$. This is a subspace of the actual cohomology.
We fix the representatives because the quotient by all-rank
words used for counting one-fermion classes need not carry a
product.

## The marked graph

Let $Y$ be the full column of matrix entries of $A_i,B_p$.
An equivariant polynomial variation $F$ of $Y$ gives the
one-fermion word $O_F$ paired with $F$ in the
[dual doublet convention](collision.md). Let $G$ be a second
such variation. Assume both preserve the superpotential. Use
$DF,DG$ for their Jacobians, $\rho$ for the gauge action on
the column, and $\mathbf c$ for the ghost. The trace in this
section is on the full column. In the [marked convention](../../foundations/bv/marked/product.md)
with the [hatted two-loop coefficient](README.md#a-nonzero-graph-correction-which-disappears-on-cohomology),
the cochain answer is
$$
 \boxed{\displaystyle
 \widehat{\mathsf P}_2(O_F,O_G)=
 \frac13\operatorname{Tr}\big(
 \rho(\partial\mathbf c)\,DF\,\rho(\partial\mathbf c)\,DG
 \big).}                                                       \tag{1}
$$

Each ordinary interaction has at most one dual letter, either
a gauge partner or a matter dual. At loop number $n$ a marked
product has $n$ interaction vertices and $2n$ ordinary edges.
At most $2-n$ dual letters remain. Odd loop numbers vanish by
real parity. At two loops both vertices must supply a dual letter.
A gauge cubic would need two distinct neighbours with a gauge
leg. Neither external word has one, leaving at most one neighbour.
Thus both vertices are matter couplings. Each uses its two matter
legs, since no ghost can contract. A simple graph has just the
four edges from those two vertices to the two external words,
plus the auxiliary edge. This also follows by enumerating the
[six kernels](jets.py).

For the order $02,03,12,13,23$ with interactions at $0,1$ and
the mark at $23$, the zero-word kernel divided by $\pi$ is
$-\lambda_0\lambda_1/3$ for vertex sources $\lambda_0,\lambda_1$.
Each external dual contracts into one interaction, and the other
leg of that interaction differentiates the opposite scalar
coefficient. Denote the individual gauge matrices by $\rho_i$.
Keeping ghosts in vertex order, the two assignments give
$$
 \frac{\partial\mathbf c^i\,\partial\mathbf c^j}{6}
 \left(\operatorname{Tr}(\rho_i DF\rho_j DG)
       -\operatorname{Tr}(\rho_j DF\rho_i DG)\right).
$$
For the first trace the dual at the left input meets the scalar
at vertex zero. In the list of odd letters
$(\psi_0,\mathbf c_0,\psi_1,\mathbf c_1,\psi_L,b_{\rm aux},\psi_R)$,
where $b_{\rm aux}$ is the odd auxiliary letter, the contraction
order followed by survivors is $(5,1,3,7,6,2,4)$ in one-based
positions. Its sign is positive. Exchanging the two assignments
gives $(1,7,5,3,6,2,4)$ with negative sign. The odd left input
contributes a further minus and the interaction factorial is two.
Anticommuting the two ghost jets gives (1).

## A primitive valid before diagonalization

In an invariant trace the constant ghost action cancels. In the
remaining transformation $Q_0$, equivariance and
$Q_0\rho(\mathbf c)=\rho(\mathbf c)^2$ give
$$
 \begin{aligned}
 Q_0\,\partial(DF)&=[\rho(\partial\mathbf c),DF],\\
 Q_0\,\rho(\partial\mathbf c)&=0,\qquad
 Q_0\,\rho(\partial^2\mathbf c)=2\rho(\partial\mathbf c)^2 .
 \end{aligned}
$$
The undifferentiated Jacobians have zero remaining variation.
Therefore
$$
 \begin{aligned}
 &\mathbf Q\frac13\operatorname{Tr}\left(
 \rho(\partial\mathbf c)\,\partial(DF)\,DG+
 \frac12\rho(\partial^2\mathbf c)\,DF\,DG\right)\\
 &\quad=\frac13\operatorname{Tr}\left(
 -\rho(\partial\mathbf c)[\rho(\partial\mathbf c),DF]DG+
 \rho(\partial\mathbf c)^2DF\,DG\right)
 =\widehat{\mathsf P}_2(O_F,O_G).
 \end{aligned}                                                \tag{2}
$$
The primitive contains no dual letter. A positive-loop unary graph
would require $2n+1$ dual letters out of at most $n+1$. Thus (2)
uses the full graph differential. The tree product is closed since
the marked product is closed and its only correction is exact.

For a nonzero example take $N=2$. For the coefficient of $t^{ip}$
in $V_3$ the matrix variation in direction $A_j$ is
$$
 \tfrac12\operatorname{Tr}(A_iB_p)A_j
 -\tfrac13(A_iB_p A_j+A_j B_p A_i).
$$
Here $\operatorname{Tr}$ is a colour trace. The $B$ variation is
zero. Take $F,G$ from $t^{11},t^{22}$ and set $A_1=E_{12}$,
$A_2=E_{21}$, $B_1=B_2=1_2$, with $E_{ij}$ the matrix units.
For the two left-node generators $E_{11},E_{22}$ the two full
column traces in the preceding difference are $5/9,-1/9$.
Hence the coefficient of the ordered pair of first ghost jets
in (1) is
$$
 \frac13\left(\frac59+\frac19\right)=\frac29 .
$$
The [Wick replay](pairs.py) computes this also by explicit
marked contractions. It checks (2) on all 28 pairs of generators
from the two nodes, eight with nonzero coefficients.

## A test on separated M2 branes

Evaluate on diagonal scalar and odd matter entries, setting all
derivatives, ghosts and gauge partners to zero. In addition impose
zero moment on **each** brane. This last restriction is useful for
products. With the pairing in [the collision calculation](collision.md)
it identifies
$$
 H_s=\epsilon^{ij}\psi^{A,(s)}_i A^{(s)}_j
     =\epsilon^{ij}\psi^{B,(s)}_i B^{(s)}_j .
$$
Here $s$ labels the brane and $H_s$ is the common odd value.
Over the fraction field of the scalar entries these are independent
exterior letters. The tree differential vanishes on evaluation,
including the variation of the gauge partners, since the moment
and every cyclic gradient vanish. Every positive-loop output carries
a derivative by [bulk homogeneity](collision.md#2-why-diagonal-values-detect-formal-quantum-classes).
Hence this evaluation kills every formal boundary. It suffices to
work on the dense separated locus and then compare polynomials.

Write $m=N-1$. For $q_s=t^{ip} A_i^{(s)} B_p^{(s)}$, use $e_j$
for the elementary symmetric function on all branes and
$e_j(\widehat s)$ when omitting $s$. The coefficient of $H_s$ in
the diagonal evaluation of $V_{N+1}(t)$ is
$$
 \begin{aligned}
 \alpha_s(t)
 &=\sum_{\substack{j=0\\\mathrm{Newton\ series}}}^{m}
       (-1)^j\frac{j+1}{j+2}q_s^j e_{m-j}\\
 &=\sum_{\substack{j=0\\\mathrm{marked\ brane\ powers}}}^{m}
       \frac{(-1)^j}{(j+1)(j+2)}q_s^j e_{m-j}(\widehat s).
 \end{aligned}                                                \tag{3}
$$
In fact the [odd trace difference](fortuity.md#1-the-determinant-difference)
$U_l$ contributes $-(l-1)q_s^{l-2}$ at this brane. The Newton
recursion divides this by $l$, multiplies by $(-1)^{l-1}$ and
convolves with the common determinant. Splitting off $1+u q_s$
in that determinant uses
$(j+1)/(j+2)-j/(j+1)=1/((j+1)(j+2))$.

For a second parameter $t'$ the product has coefficient
$$
 [H_1H_2]\big(V_{N+1}(t)\star V_{N+1}(t')\big)
   =\alpha_1(t)\alpha_2(t')-\alpha_2(t)\alpha_1(t')              \tag{4}
$$
on this test. At $N=2$ this equals $-2/9$ times
$q_1(t)q_2(t')-q_2(t)q_1(t')$. In particular it vanishes at
coincidence, while the individual class survives at separated
points.

## Why no pair is lost

Regard $q_s$ as a linear polynomial in the four entries of $t$.
Its coefficient matrix is an arbitrary rank-one meson. Include
zero by polynomial continuation. A relation among products
would give an alternating bilinear form $K$ on the space of
degree-$m$ homogeneous polynomials with
$K(\alpha_1,\alpha_2)=0$ for all branes. We show $K=0$.

For $m=1$ this follows from the coefficient $-2/9$ and the
matrix-unit basis. For $m\ge2$ choose the last brane as spectator,
and rescale its meson $Z$ by a scalar. In (3) the coefficient of
that scalar is $Z$ times the corresponding expression at one
lower rank. Taking the quadratic coefficient in the relation
and applying induction gives
$$
 K(Z f,Z f')=0
$$
for every rank-one $Z$ and all degree-$(m-1)$ polynomials $f,f'$.

The only quadratic relation on a rank-one two by two matrix is its
determinant. This follows by substituting the four products
$A_i B_p$, which span nine independent quadratic monomials in
the two doublets out of ten before substitution. Let $g_{ab}$
be the nondegenerate Hessian of this determinant on the space
of linear polynomials. Use abstract slots in the polarization
of $K$, symmetric in each block and alternating between blocks.
Writing $I,J$ for the remaining slots in their respective blocks
gives
$$
 K_{aI\,;\,bJ}+K_{bI\,;\,aJ}=g_{ab} C_{I\,;\,J}.
$$
Here $C$ is the resulting alternating coefficient. Using the
three placements of two slots in the first block and one in
the second gives
$$
 2K_{acI\,;\,bJ}
 =g_{ab} C_{cI\,;\,J}
  +g_{cb} C_{aI\,;\,J}
  -g_{ac} C_{bI\,;\,J}.                                       \tag{5}
$$

For $m=2$ this says $K(X^2,Y^2)=g(X,Y)C(X,Y)$ for any two
linear polynomials $X,Y$. Take $q_1=X,q_2=Y$ rank one and
the spectator zero. The mixed terms $K(X^2,XY),K(XY,Y^2)$
vanish by the spectator identity. Thus (3) gives
$g(X,Y)C(X,Y)/144=0$. The determinant pairing is nonzero
on a dense open set of rank-one pairs. Bilinearity gives
$C=0$ everywhere.

For $m\ge3$ exchange $c$ with one further first-block slot $d$
in (5), suppressing the other slots of $C$. This gives
$$
 g_{cb} C_{ad}-g_{ac} C_{bd}
 =g_{db} C_{ac}-g_{ad} C_{bc}.
$$
Contract with the inverse Hessian $g^{cb}$, then with $g^{ad}$.
In dimension four the equations become
$$
 2 C_{ad}=-g_{ad}g^{cb}C_{bc},
 \qquad 6g^{cb} C_{bc}=0.
$$
Thus $C=0$ and (5) gives $K=0$. This proves injectivity at
every rank. Applying the test at each formal order excludes
any power-series relation.

The [replay](pairs.log) contracts the square, tests the primitive,
checks (3) against the actual matrix lifts through $N=6$ and
takes minors of (4) modulo 1009 through $N=4$.

~~~sh
python3 -B pairs.py | cmp - pairs.log
~~~
