# ABJM local operators from the twisted supercharge

The calculations here run from local operators to the gravitational action.

* [Two-loop scalar two-point functions at all lengths](mixing.md), [reconstruction from dimension three and four](mixing.log) and [direct finite-rank contractions through dimension six](mixing_wick.log).
* [Rank-dependent states at every rank](fortuity.md), [their protected pair products](pairs.md), [the collision condition](collision.md) and [the full zero-flux calculation at $x^3$](cubic.md).
* [Scalar trace relations at level two](relations.md) and [charged states from localization and current multiplets](completion.md).
* [All-order flavour contacts at one root](contacts.md) and [the full repeated-input module](blocks.md).
* [Jet cohomology](isotropic.md), [changing the levels](levels.md) and [magnetic completion](index.md).
* [Conifold baryons](baryons.md), [unequal ranks](rectangular.md), [scalar cohomology and fluxes](flux.md), [the massive IIA index](massive.md) and [its unequal-rank coefficients](unequal.md).
* [The magnetic gap at positive levels](magnetic.md), [the first charged character](positive.md) and [the half-integral D2 slope](half.md).
* [Wrapped D2 mass](geometry.md), [Page periods](periods.md), [wrapped charges and rank duality](page.md), [static brane projections](static.md), [sphere free energy](free_energy.md) and [continuum matrix saddle](saddle.md).
* [Spin-two spectrum](graviton.md), [index and three-mode interactions](overlap.md) and [coupling to the full even radial tower](radial.md).
* [Supersymmetric strings and fluctuation masses](strings.md), [a pole-to-equator string](string_flow.md) and [pulsating strings and scattering](pulsating.md).
* [Positive Fermi gas at large rank](fermi.md) and [trial charges and the crossover Hessian](response.md).
* [Massless RR and NS vector](vector.md) and [the bulk relative current and its contact term](contact.md).
* [Sphere rotations and their sourced fluxes](flavour.md) and [the full flavour kinetic integral](flavour_norm.md).
* [Finite Einstein–Maxwell uplift](uplift.md) and [spin-two couplings of the three types of photons](vector_tower.md).
* [Magnetic horizon, entropy and Page lattice](horizon.md) and [common-centre fluxes and Bethe signs](twist.md).
* [Bethe root complementation](complement.md), [the extra pole branches](branches.md) and [a genus-two character](characters.md).
* [Octahedron recurrence](octahedron.md), [generic vacua at arbitrary ABJ ranks](vacua.md) and [rectangular and mobile mass-deformed vacua](mass_vacua.md).
* [Mobile Bethe roots and the MacMahon bound](mobile.md), [Hermite splitting and the two conifold chambers](mobile_lift.md) and [three mobile pairs](intersection.md).
* [All-rank polynomial continuation](continuation.md) and [the matrix at a Bethe collision](inner.md).
* [Regularity from added rectangular blocks](spectator.md) and [the vacuum entropy and typical mobile fraction](entropy.md).
* [An all-rank ABJM Bethe orbit and the magnetic entropy coefficient](universal.md) and [the microscopic spacing and Jacobian estimates](spacing.md).

## The first rank-dependent states

For the relative bulk differential, the first one-fermion
derivative-free classes requiring a rank-$N$ trace identity
occur at $x^{N+1}$. Their representation is
$\operatorname{Sym}^{N-1}(\mathbf2,\mathbf2)$, of dimension
$\binom{N+2}{3}$. [Two colour determinants](fortuity.md)
construct all of them. A [collision of two branes](collision.md)
tests non-exactness modulo universal classes, including formal
graph corrections. [Exact determinant checks](fortuity.log)
and [direct matrix cohomology](cubic.log).

At level two the [compact spectrum](completion.md) at $x^3$
uses the scalar prescription and superconformal current
multiplets. At rank two this gives 450 even and 230 odd states,
including both signs of magnetic charge. The [localization
calculation](completion.log) checks every refined signed weight.
[All 136 scalar relations](relations.md) have a separate
[replay](relations.log). The charged accidental-current line
has coefficients $1,-3$ in the diagonal flavour orbit. Identifying
an individual disorder operator by this line requires the
restriction hypothesis stated there.

```sh
python subject/physics/abjm/fortuity.py
python subject/physics/abjm/cubic.py
python subject/physics/abjm/relations.py
python subject/physics/abjm/completion.py
```

## Rank-one ABJM

**[P+C]** For $U(1)_k\times U(1)_{-k}$, $k\ne0$, work first in
the relative perturbative bulk complex, without monopole insertions.
Use the holomorphic–topological twist on $\mathbb C\times\mathbb R$.
The four chiral multiplets have scalars
$\phi^1,\phi^2,\phi^3,\phi^4=A_1,A_2,B_1,B_2$ in that order and
odd partners $\psi_i$. The scalar charges under the relative
$U(1)$ are $+1,+1,-1,-1$, and $\psi_i$ has the opposite charge
from $\phi^i$. Write $\partial=\partial_z$.

At **every spin and every loop order** the cohomology with its
marked product and translation operator is

$$
\boxed{\displaystyle
H(\mathbf Q)_{\rm rel}=
\left(
 \mathbb C[\partial^j\phi^i]\otimes
 \Lambda[\partial^j\psi_i]
\right)^{\mathbb C^\times}[[\hbar]],\qquad
1\le i\le4,\quad j\ge0 .}
$$

Here $\Lambda$ is the exterior algebra, the superscript takes
total relative charge zero, and the displayed generators are
free jet symbols before taking invariants. The actual representatives
use covariant derivatives. No flavour singlet condition is imposed.
The product on these symbols is ordinary graded multiplication.

The [general proof](isotropic.md) applies to a torus with nondegenerate
Chern–Simons form when all charge pairs have zero inverse pairing.
It includes gauge-invariant superpotentials. The [calculation through $J=7/2$](levels.md)
shows what changes for the same four free chirals at independent
nonzero levels. For vanishing superpotential the first difference is at $J=3/2$. The [flux calculation](index.md) compares the
signed trace with the superconformal index and treats the compact
rank-one theory with the extra input of abelian dualization.

## A nonzero graph correction which disappears on cohomology

Use $\mathbf c^1,\mathbf c^2$ for ghosts and $\mathbf B_1,\mathbf B_2$
for their even partners, to distinguish the latter from the two
bifundamental scalars. In the [three-dimensional bracket conventions](../../../papers/unified/sections/s13_three.tex)
the coefficients of $\partial\mathbf c^A$ in $Q_0\mathbf B_A$ are
opposite. Denote the first by $\mathsf k_{11}$. The quantities
seen by a positively charged letter are

$$
\alpha=\mathbf c^1-\mathbf c^2,\qquad
\beta=\frac{\mathbf B_1+\mathbf B_2}{\mathsf k_{11}},
\qquad
\mathbf Q\beta=\partial\alpha,\qquad
\mathbf Q\alpha=0 .
$$

For a letter of charge $q$, write $\nabla=\partial-q\beta$.
In particular $(\nabla A_1)B_1$ and $\psi_1\psi_3$ are closed.
Use the paper's hatted two-loop coefficient, with common factor
$\hbar^2/(16\pi^2)$ removed. The marked product gives

$$
\begin{aligned}
\widehat{\mathsf P}_2\big((\nabla A_1)B_1,\psi_1\psi_3\big)
&=-\frac{1}{6}(\partial\alpha)(\partial^2\alpha)\\
&=\mathbf Q\left(-\frac{1}{6}\beta\,\partial^2\alpha\right).
\end{aligned}
$$

The same coefficient holds for either scalar of positive charge
and either of negative charge with their respective odd partners.
To recover the coefficient by hand, place the two matter vertices
at $0,1$ and the two inputs at $2,3$. The auxiliary edge is $23$.
The other edges in order are $02,03,12,13$. For the assignment
of the positive species to $0$, the derivative hits the head of
$02$. With the sources $\lambda_0,\lambda_1,\lambda_2$ of the
three non-root vertices the moment is

$$
\frac{1}{\pi}\int y_{02}\,\Omega_\Gamma
=-\frac{1}{30}\lambda_0\lambda_1
 (4\lambda_0-\lambda_1-2\lambda_2).
$$

The last term gives $(\partial\alpha)^2=0$. The first gives
$+4/30$ after reordering the two odd differentiated ghosts, the
second $+1/30$. In the original vertex words $\psi\,\mathbf c\,\phi$
and the last input $b_{\rm aux}\psi_1\psi_3$, the odd positions
are brought to the order $(1,6,3,7,5,2,4)$, with ten inversions.
The two charges supply $-1$, giving $-5/30$. Interchanging $0,1$ gives the
same contribution and cancels $2!$. The $\beta$ part of $\nabla$
cannot contract a matter ghost. There are no higher corrections
for these inputs, by the bound on the number of dual letters.

For comparison a word with the first gauge partner alone has

$$
\widehat Q_2\big(\mathbf B_1(\partial A_1)\psi_1\big)
=+\frac{1}{6}(\partial\alpha)(\partial^2\alpha).
$$

At spin $J=3$, 71 of 1,506 original relative words have nonzero
$\widehat Q_2$. All 730 dressed cohomology representatives have
zero $\widehat Q_2$. The all-orders argument uses the inverse
level pairing, independently of that count.

## Replays

Run from the repository root with SymPy, python-flint and the dependencies
of `htk` installed.

```sh
python subject/physics/abjm/jets.py
python subject/physics/abjm/product.py
python subject/physics/abjm/levels.py
python subject/physics/abjm/index.py
python subject/physics/abjm/compact.py
```

* [jets.py](jets.py) recomputes all six labelled two-loop kernels
  through two inserted derivatives, builds both gauge factors and
  all four matter pairs in the [Wick engine](../../../explore/physics/3dN2-supercharge/ht3d.py),
  and compares the full and reduced rational complexes. It checks
  independence modulo boundaries and the anticommutator on every
  tested word. [Output](jets.log).
* [product.py](product.py) supplies one free auxiliary pair,
  enumerates all marked contractions and tests the displayed
  primitive and an interacting quartic control. [Output](product.log).
* [levels.py](levels.py) checks the full formal ranks in both
  deformations through $J=7/2$, with a parity check in each
  sector. [Output](levels.log).
* [index.py](index.py) counts bosons and fermions separately and
  expands the localization integrand by logarithmic differentiation.
  [Output](index.log).
* [compact.py](compact.py) checks the compact gauge projection
  and the charged spinning sectors. [Output](compact.log).

The rank-one free-field description is already present in
[Aharony, Bergman, Jafferis and Maldacena](https://arxiv.org/abs/0806.1218),
§§2.2–2.4. The calculation here constructs the map on the
quantum jet complex and evaluates its marked product.
