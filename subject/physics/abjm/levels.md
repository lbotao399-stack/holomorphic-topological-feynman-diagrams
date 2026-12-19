# What a nonzero level sum changes in the local operators

**[P+C]** Take the two abelian nodes and four chirals of
[the rank-one calculation](README.md). Keep $k_1,k_2$ nonzero.
Use the two supersymmetric deformations in
[Gaiotto and Tomasiello](https://arxiv.org/abs/0901.0969),
(3.10) and (3.11). The proposed Romans integer is $k_1+k_2$.
At rank one the antisymmetrized quartic of (3.10) vanishes.
In (3.11) put $S=A_1B_1+A_2B_2$. The superpotential is

$$
 W=2\pi\left(\frac{1}{k_1}+\frac{1}{k_2}\right)S^2 .
$$

In the relative perturbative jet complex with scalar trial
$R=1/2$, the following dimensions are ranks over
$\mathbb C[[\hbar]]$. All displayed modules are free.
The last row is the common boson count minus fermion count.

| $4J$ | 0 | 2 | 4 | 6 | 8 | 10 | 12 | 14 |
|---|---|---|---|---|---|---|---|---|
| ABJM, opposite levels | 1 | 4 | 17 | 52 | 135 | 324 | 730 | 1552 |
| $\mathcal N=2$, nonzero sum | 1 | 4 | 17 | 44 | 103 | 228 | 476 | 928 |
| $\mathcal N=3$, nonzero sum | 1 | 4 | 9 | 20 | 41 | 78 | 140 | 234 |
| signed | 1 | 4 | 1 | 4 | 7 | $-12$ | 26 | $-16$ |

Here $J$ is twisted spin. Scalars, dual matter letters, the
gauge partner and a holomorphic derivative cost respectively
$1,3,4,4$ in $4J$ units. Ghost derivatives start at order one.
The first two rows differ already at $J=3/2$.

## 1. The zero-derivative scalar ring

By [the graph bound and primitive](flux.md), scalar relations
are precisely the invariant F-terms. Use the mesons
$M_{ij}=A_i B_j$ with $i,j$ flavour labels. Their only relation
before F-terms is $M_{11}M_{22}=M_{12}M_{21}$. Indeed monomials
map to exponents given by row and column sums. Nonnegative
two-by-two exponent tables with the same margins are joined
by successive unit shifts along this relation.

For the $\mathcal N=3$ deformation with nonzero level sum,
the four F-terms generate $S(A_1,A_2,B_1,B_2)$ as an ideal,
meaning $S$ times the positive-degree matter ideal. Invariants
give

$$
 \frac{\mathbb C[M_{11},M_{12},M_{21},M_{22}]}
      {(\det M,\ S M_{11},\ S M_{12},\ S M_{21},\ S M_{22})},
 \qquad S=M_{11}+M_{22}.
$$

The degree-one meson $S$ is nonzero since there are no
linear relations. Yet $S^2=0$ and the maximal ideal at the
origin annihilates it. Setting $S=0$ gives the reduced surface
$M_{11}^2+M_{12}M_{21}=0$. With $t$ counting mesons the
Hilbert series before reduction is

$$
 \frac{1-t^2}{(1-t)^3}+t=\frac{1+t}{(1-t)^2}+t .
$$

The additional $t$ counts a nilpotent local operator. In the
$\mathcal N=2$ deformation the series instead is
$(1-t^2)/(1-t)^4$. Neither model has a nonzero-flux scalar
dressing under the [abelian monopole rule](flux.md) when
$k_1+k_2\ne0$. A bifundamental scalar is massless only for
$m_1=m_2$. The remaining central charge is
$m_1(k_1+k_2)$ and the vector-like electric shifts cancel.
For unequal fluxes there is no dressing and the two nonzero
levels force zero flux. This argument concerns scalar operators.

## 2. Tree differential on the dressed matter

Use $\mathsf k_{11},\mathsf k_{22}$ for the coefficients in the
twisted bracket, with the same common level convention at the
two nodes. Their overall conversion from physical levels drops
out of the following rank assertions. For the relative ghost
$\alpha=\mathbf c^1-\mathbf c^2$ use

$$
 \beta=\frac{\mathbf B_1}{\mathsf k_{11}}-
       \frac{\mathbf B_2}{\mathsf k_{22}},\qquad
 \chi=\sum_{\substack{i=1\\\mathrm{chiral\ species}}}^4
 q_i\psi_i\phi^i,\qquad
 Q_0\beta=\partial\alpha-
 \left(\frac{1}{\mathsf k_{11}}+\frac{1}{\mathsf k_{22}}\right)\chi .
$$

Here $q_i$ are the relative scalar charges $(1,1,-1,-1)$
and the scalar and odd letters are paired species by species.
The covariant derivative on charge $q$ is
$\nabla=\partial-q\beta$. For $W=0$ and two letters $X,Y$
of opposite charges $q,-q$,

$$
 Q_0((\nabla X)Y)
 =q\left(\frac{1}{\mathsf k_{11}}+\frac{1}{\mathsf k_{22}}\right)
 \chi X Y .
$$

The same formula holds for odd letters with $\chi$ ordered
first. As in [the pair contraction](isotropic.md), the remaining
tree coordinates are contractible pairs. Indeed the substitution
of $Q_0\partial^j\mathbf B_A$ for positive ghost jets is still
triangular. The displayed matter differential closes on the
dressed invariants since $\chi$ is invariant and its ordinary
derivatives equal its covariant ones.

At $4J=6$, derivatives of neutral scalar pairs map onto the
four independent $\chi M_{ij}$. The other matter words are
closed. At $4J=8$, the undifferentiated neutral matter words
number $25+48+22=95$. There are $24$ words with one derivative
on four scalars and $16$ with one derivative on a scalar-odd
pair. The first image has dimension nine, since multiplication
by $\chi$ on ordinary scalar polynomials is injective. The
second is $\chi$ times the eight neutral $\psi_i\phi^j$.
For a linear combination with coefficients linear in the
scalars, wedging with $\chi$ gives zero exactly when its
coefficient vector is proportional to that of $\chi$ over
the fraction field. The four scalar coefficients have gcd
one and all have degree one. Hence the proportionality is
constant, giving just one relation. The ranks are $4$ and
$9+7$ at the two spins. Consequently

$$
 52-2\cdot4=44,\qquad 135-2(9+7)=103 .
$$

In the quartic theory $Q_0\psi_i$ also contains
$-\partial W/\partial\phi^i$. At $4J=4$ the eight neutral
scalar-odd pairs map onto the four $S M_{ij}$, leaving
$17-2\cdot4=9$ classes.

## 3. Why a single parameter point decides each row

The relative charge has inverse level pairing
$\mathsf k_{11}^{-1}+\mathsf k_{22}^{-1}$. If nonzero, the
gauge space splits orthogonally into one active direction with
ghost $\alpha$ and one neutral spectator. In the dual basis the
active partner is $\kappa\beta$ with

$$
 \kappa=\left(\mathsf k_{11}^{-1}+\mathsf k_{22}^{-1}\right)^{-1}.
$$

This is a perturbative change of basis. It makes no assertion
about the compact flux lattice. The spectator is free and
contractible on relative jets. A spectator interaction in a
positive-loop unary graph would need two edges to the root,
impossible by simplicity. The full differential is therefore
the tensor sum of the active one and the spectator tree
differential.

For the active theory write $W=u S^2/2$ with $u$ its actual
coupling. For purposes of matrix rank only, rescale each
$\phi$ by $a$, each $\psi$ by $\kappa/a$, the active gauge
partner by $\kappa$ and leave the ghost fixed. Here $a$ is a
nonzero scalar satisfying $a^4u=\kappa$ if $u\ne0$, and $a=1$
otherwise. All pairings acquire the same factor $\kappa$ on
their two slots. Each transformed vertex is $\kappa$ times
the one with parameter values $(1,1)$ or $(1,0)$.
Conjugating the $n$-loop matrix consequently multiplies the
test matrix by

$$
 \kappa^{n+1}\kappa^{-(2n+1)}=\kappa^{-n}.
$$

The substitution $\hbar\mapsto\hbar/\kappa$ is invertible on
formal series. Thus no generic-level assumption enters the table.

## 4. Exact formal ranks

In the range $4J\le14$ a root has at most four dual letters
($\psi$ or the gauge partner), since each costs at least
three. At four loops exactly four would be required, and all
five interaction vertices would have to be $\psi\alpha\phi$.
A trivalent one must send its ghost to the gauge partner at
the root. There are at most two such partners since three
and one further dual cost at least fifteen. The sum of all
vertex degrees is then at most $2\cdot5+2+5=17$, below
the required $2\cdot9=18$. Higher loops are excluded by
weight and odd loops by the real Gaussian.

Thus the actual quantum matrix is the tree matrix plus
$\hbar^2\widehat Q_2/(16\pi^2)$ in the repository convention.
At two loops there can be at most two derivatives on contracted
root letters by the same cost bound. The bivalent Chern–Simons
vertex is excluded as in §3. [levels.py](levels.py) rebuilds the
six Taylor tables, checks all three coefficients of the square,
and eliminates over the polynomial ring in the two-loop
parameter by fraction-free operations. Over the rational
function field each rank equals its value at zero. A maximal
minor nonzero at zero is a unit over formal series. Pivoting
on this minor splits off the corresponding contractible pairs,
and the complementary block is zero by the rank over the field.
This proves freeness and the full ranks in the stated range.

Run `python subject/physics/abjm/levels.py` with python-flint
and the [jet dependencies](README.md). At $4J=14$ the two
nonzero-sum theories have 92 and 172 nonzero two-loop columns
in 2,440 active words. [Replay](levels.log). The signed
dimensions agree because the Euler characteristic is unchanged
under either differential. [The compact index](index.md)
has additional flux sectors.
