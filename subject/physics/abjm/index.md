# Magnetic completion at rank one

The [bulk graph proof](isotropic.md) concerns the zero-flux
relative complex. Two separate inputs on the compact theory
are the localized index and abelian dualization.

## 1. The signed character

Use [Kim, (2.30)–(2.38)](https://arxiv.org/abs/0903.4172)
with fluxes $m,\widetilde m$ and holonomies $\alpha,\widetilde\alpha$.
The phase is $e^{ik(m\alpha-\widetilde m\widetilde\alpha)}$.
All matter depends on $v=e^{i(\widetilde\alpha-\alpha)}$.
A term $v^p$ survives both holonomy integrals precisely when

$$
 p=km=k\widetilde m .
$$

At equal flux the bare exponent is zero, the monopole harmonic
shift is zero, and there are no vector roots. Write
$u=\sqrt{y_1/y_2}$ and $w=\sqrt{y_1 y_2}$ for the two Cartan
fugacities in the source. Then the two single-letter indices are

$$
 f^+=\frac{x^{1/2}(u+u^{-1})-x^{3/2}(w+w^{-1})}{1-x^2},
 \qquad
 f^-=\frac{x^{1/2}(w+w^{-1})-x^{3/2}(u+u^{-1})}{1-x^2}.
$$

With $z$ now the topological fugacity, the index is

$$
 \mathcal I_k=\sum_{\substack{m\in\mathbb Z\\\mathrm{magnetic\ flux}}}
 z^m [v^{km}]
 \exp\left(\sum_{\substack{j\ge1\\\mathrm{plethystic\ series}}}
 \frac{v^j f^+(x^j,u^j,w^j)+v^{-j}f^-(x^j,u^j,w^j)}{j}\right).
$$

For the four chiral species use the scalar fugacity monomials
$v u,v/u,w/v,1/(v w)$ in that order and write $v_i$ for the
$i$th entry of this list. Each dual letter has the inverse
monomial. In the free jet space, the character with parity
variable $s$ is

$$
 \prod_{j\ge0}\prod_{i=1}^4
 \frac{1+s v_i^{-1}x^{3/2+2j}}{1-v_i x^{1/2+2j}} .
$$

Here $x$ counts $2J$ so $x^{1/2}$ counts one unit of $4J$.
At $s=-1$ taking the logarithm gives exactly the inner series.
At $s=1$ one counts both parities positively. At $m=0$
this latter calculation follows directly from the
[perturbative operator algebra](README.md).

## 2. The unsigned count in the compact theory

Import abelian dualization from [ABJM, §2.3 and (2.9)](https://arxiv.org/abs/0806.1218).
To preserve the integral gauge lattice use the relative
connection $A_b=A_{(1)}-A_{(2)}$ and retain $A_{(2)}$ as the
second coordinate. Up to a total derivative the action is

$$
 \frac{k}{4\pi}\int
 \left(A_b\wedge dA_b+2A_b\wedge dA_{(2)}\right).
$$

The second connection imposes flatness of the first. The compact
dual scalar has period $2\pi$ and changes by $-k\theta$ under a
relative gauge transformation of angle $\theta$. Fixing this
scalar leaves the finite gauge group $\mathbb Z_{|k|}$. The
relative self-coupling is topological on the flat sector.
There is no nontrivial finite flat bundle on a linking $S^2$.
Thus point operators in this compact orbifold description are
the invariant free matter operators. A monomial of relative
charge $km$ is paired with flux $(m,m)$. The $A_i$ and $B_j$
are chiral multiplets of opposite charges. The uniform action
on the four $C_I$ in ABJM uses conjugate $B$ scalars.

Consequently the full unsigned jet count uses the same
coefficient prescription at $s=1$. The first extra sectors
are $m=\pm1$. At $4J=|k|$ each needs $|k|$ scalars all of one
orientation. The two species give $|k|+1$ monomials per sign.
The first increase over the perturbative sector is therefore
$2(|k|+1)$.

Run `python subject/physics/abjm/index.py`. It expands the
bosonic and exterior generators directly and separately computes
the exponential by logarithmic differentiation. The
[replay](index.log) compares 20,475 refined weights through
$4J=24$, without dropping the relative fugacity. At $4J=8$
the zero-flux sector has 71 even and 64 odd operators. The
[different-level theories](levels.md) have the same signed
difference and different unsigned dimensions.

## 3. Compact tori with more than one active charge

The same reasoning has a lattice version. Assume a compact torus
with cocharacter lattice $\Lambda$ (the integer magnetic charges),
an invertible integral symmetric Chern–Simons form
$K:\Lambda\to\Lambda^*$, and a consistent regularization.
Use no extra background electric charges or monopole
superpotential. Let $V$ be the rational span of the electric
charges in $\Lambda^*\otimes\mathbb Q$. Impose
$q_i K^{-1}q_j^{\mathsf T}=0$ as in [the local theorem](isotropic.md).

For any gauge-neutral dressed state, the electric shift of the
bare flux $m$ in [CMZ (2.5)–(2.8)](https://arxiv.org/abs/1607.05728)
lies in $V$, as does every matter weight. Thus $Km\in V$.
It follows that $q_i(m)=0$ for all $i$. Every one-loop shift
from these charged chirals now vanishes. For a given matter
weight $p$ the only possible flux and its existence test are

$$
 m=K^{-1}p,\qquad p\in K\Lambda\cap V.
$$

This also follows without enumerating monopoles. The primitive
sublattice $\Lambda\cap K^{-1}V$ is isotropic. Its orthogonal
complement in $\Lambda$ is precisely the common kernel of the
charges. Both are saturated, so extend bases successively and
write the form in the adapted basis as

$$
 K=\begin{pmatrix}
     0&0&B\\
     0&K_0&C\\
     B^{\mathsf T}&C^{\mathsf T}&D
    \end{pmatrix}.
$$

Only the last block acts on matter. The square matrix $B$ and
the spectator form $K_0$ are invertible over $\mathbb Q$ by
nondegeneracy. Integrating the first gauge block gives a compact
BF constraint on the last. Taking Smith normal form reduces this
constraint to independent copies of §2. Locally the remaining
finite gauge action has character group

$$
 \frac{\Lambda^*\cap V}{K\Lambda\cap V}
 =\operatorname{coker} B^{\mathsf T}
$$

in these bases. Indeed an integral $m$ with $Km$ in the last
block must have its last two components zero. The finite
action may have a kernel on the chosen matter. A pure spectator
Chern–Simons factor has one vacuum on $S^2$. Residual flat
couplings can affect lines or nontrivial spatial topology.
For local operators under this compact BF prescription the
projection simply retains the weights passing the displayed
test. No assumption that the matter charges span a primitive
lattice is needed.

The [compact replay](compact.py) compares the integral inverse
test with a direct enumeration of finite holonomies in three
mixed five-node bases, including kernels of orders two and four.

## 4. Spinning states in the massive deformation

Take two nonzero integer levels with $k_1+k_2\ne0$ and set
$g=\gcd(|k_1|,|k_2|)$. Use the
[same localization conventions](massive.md) as in §1 with
trial scalar $R=1/2$. Each surviving flux is uniquely of the form

$$
 (m,\widetilde m)=\frac{r}{g}(-k_2,k_1),\qquad
 p=k_1 m=-k_2\widetilde m,\qquad
 d=|m-\widetilde m|=\frac{|r(k_1+k_2)|}{g}.
$$

Here $r$ is an integer and $p$ is the required power of $v$.
For $r\ne0$ each scalar starts in angular momentum $d/2>0$.
There is no [massless scalar dressing](levels.md). Nevertheless
the sector contributes to the index. Write $n=|p|$. The bare
monopole contributes $x^d$, since four chirals of trial charge
$1/2$ give $4(1-1/2)d/2=d$. The least possible power is

$$
 d+n(d+1/2)
 =\frac{|k_1+k_2|}{g}|r|
  +\frac{|k_1 k_2|}{2g}|r|
  +\frac{|k_1 k_2(k_1+k_2)|}{g^2}r^2 .
$$

The last term is the angular momentum cost in the index,
$2J_3=nd$, for the highest harmonics. There are $n+1$ ways to
distribute $n$ scalars among the two species of the required
orientation. They give the character of the $n$th symmetric
power of the doublet. This also applies upon restriction to
the diagonal flavour group of the quartic theory.

To obtain the entire sector at unit flavour fugacities, let
$F_j$ be the coefficient of $t^j$ in the determinant for one
scalar and the conjugate of an oppositely charged fermion, with
$t$ recording their **common** orientation after conjugation,

$$
 F(t)=\prod_{i\ge0}\frac{1-t x^{2i+1}}{1-t x^{2i}},\qquad
 (1-t)F(t)=(1-tx)F(tx^2).
$$

Consequently
$$
 F_0=1,\quad (1-x^{2j})F_j=(1-x^{2j-1})F_{j-1},\qquad
 [t^j]F(t)^2=\sum_{\substack{a=0\\\mathrm{species\ split}}}^{j}F_a F_{j-a}.
$$

Writing $[t^j]F(t)^2$ as $P_j$, set $t=v^{\pm1}x^{d+1/2}$
in the two orientations and extract $v^p$. This gives

$$
 \mathcal I_{m,\widetilde m}
 =x^{d+n(d+1/2)}
 \sum_{\substack{s\ge0\\\mathrm{opposite\ letters}}}
 x^{(2d+1)s}P_{n+s}P_s .
$$

For $r\ne0$ the next orientation starts at relative power
$2d+1\ge3$. Thus the first three coefficients in the displayed
sum are
$$
 n+1,\qquad -2n,\qquad 2n+(n-1)=3n-1 .
$$

The second counts one conjugate fermion. The third counts one
derivative on a scalar or both fermion species. At levels
$(2,-1)$ and flux $(1,2)$ the series starts at $x^4$ with
coefficients $3,-4,5$. At rank two the same total charges
already give a scalar singlet at $x^2$ by [the rectangular
block](massive.md).

Run `python subject/physics/abjm/compact.py`. The
[output](compact.log) includes the two-holonomy projection and
the first thirteen coefficients from both computations in 120 sectors in the convention of
[Imamura and Yokoyama (55)–(65)](https://arxiv.org/abs/1101.0557).
