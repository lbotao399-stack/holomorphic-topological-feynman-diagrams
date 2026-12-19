# An index bound and the D2–D0 charge lattice

[The conifold calculation](flux.md) predicts charged scalars in
a family of massive IIA quivers. Two independent tests use the
localized index and the world-volume curvature equation.

## 1. Every charged sector at its lowest possible power

Use equal ranks $N$ and levels
$(k_1,k_2)=h(\ell+1,-\ell)$ with $\ell>0$, $h\ne0$ integral.
Take integer magnetic fluxes $m_i,\widetilde m_i$ in a Weyl
chamber. Their sums $T_1,T_2$ are the two topological charges.
Use the grading of [Imamura and Yokoyama, (55)–(65)](https://arxiv.org/abs/1101.0557)
with chiral trial charge $1/2$, and the flux convention of
[Kim, (2.30)–(2.38)](https://arxiv.org/abs/0903.4172). The
fugacity $x$ here measures the index exponent $\Delta+J_3$.
Keep this symbol distinct from the flavour fugacity in the
Hilbert series. The two levels enter through the classical
Chern–Simons phases.

**Theorem for the localization integral.** For each nonzero
integer $m$ the sector $(T_1,T_2)=(\ell m,(\ell+1)m)$ has
no contribution below exponent

$$
 |m|\left(1+\frac{|h|\ell(\ell+1)}{2}\right).
$$

At that exponent its coefficient, refined in both flavour groups,
is the trivial character with multiplicity one if $N\ge\ell+1$
and zero otherwise. This holds with the same matter and trial
charges even before using the quartic superpotential in the
scalar ring.

For the proof, write $d_j$ for the number of first-group
fluxes at least $j$ minus the number of second-group fluxes
at least $j$. This integer is nonzero for only finitely many
thresholds. For each threshold a pair contributes one to the
absolute difference if exactly one flux lies above the cut.
If the two counts are $u,v$, the cross terms minus the two
within-group terms give

$$
 u(N-v)+v(N-u)-u(N-u)-v(N-v)=(u-v)^2.
$$

Thus the bare index exponent obeys

$$
 \epsilon_0=\sum_{\substack{j\in\mathbb Z\\\mathrm{flux\ thresholds}}}d_j^2
 \ \ge\ \left|\sum_{\substack{j\in\mathbb Z\\\mathrm{flux\ thresholds}}}d_j\right|
 =|T_1-T_2|=|m|.
$$

The second equality follows by counting thresholds from a common
lower cutoff below all fluxes. Vector roots carry zero total
central charge at each node. The first centre requires at least
$|k_1T_1|=|hm|\ell(\ell+1)$ matter letters. Each costs at
least $1/2$. Together these facts give the bound.

Equality requires all matter letters to have one orientation and
to be scalars between equal fluxes. A conjugate fermion costs
at least $3/2$, a derivative adds two, and broken vector roots
cost at least one. Only the unbroken Haar factors remain. Their
constant-term projection is the multiplicity of the required
determinant character. A nonzero flux $n$ therefore has ranks
$s_n(\ell,\ell+1)$ by its centre. All such $n$ have the sign
of $m$ because only one orientation is used. Equality in the
threshold bound requires $|d_j|\le1$. At the first cut separating
the nonzero fluxes from zero this forces exactly one copy in
total. Hence the flux is $m$ on $\ell$ and $\ell+1$ colours,
with zero on the rest. On this block all letters point the same
way. The [rectangular determinant](rectangular.md) has exactly
the required weight and spans it. The F-ideal has no pure-$A$
or pure-$B$ part, so the Haar calculation needs no F-term
quotient. This proves the theorem.

More generally, let $k_1=g b$, $k_2=-g a$ with positive coprime
$a<b$ and $g\ne0$. At charges $(am,bm)$ the same bound is
$|m|(b-a+|g|ab/2)$. If $b-a>1$, no purely scalar matched
block has the required character, by the rectangular theorem.
The coefficient at that bound is zero. This leaves room for
spinning states at higher powers.

## 2. A direct index computation with both gauge groups

Run `python subject/physics/abjm/massive_index.py`. For both ranks
two the [script](massive_index.py) expands the entire integral
to a fixed order. For a pair of colours with absolute flux
gap $p$ and relative holonomy $v$, the matter factor at unit
flavour fugacities is

$$
 \prod_{j\ge0}\prod_{\sigma=\pm1}
 \frac{(1-v^\sigma x^{p+3/2+2j})^2}
      {(1-v^\sigma x^{p+1/2+2j})^2}.
$$

At each node with internal gap $p$ and holonomy ratio $v$,
the root factor is $(1-vx^p)(1-v^{-1}x^p)$. For $p=0$ this
is the Haar determinant and one divides by $2!$ at that node.
The four matter currents have prescribed row and column sums
after the root contribution, leaving one integer to sum over.

The flux cutoff is rigorous. After grouping colours of equal
flux, the required charge vector has absolute norm
$|k_1|(|m_1|+|m_2|)+|k_2|(|\widetilde m_1|+|\widetilde m_2|)$.
Each positive-cost letter transfers at most two units of this
norm and costs at least one power of $\sqrt x$. The Haar
terms transfer none between groups of unequal flux. Thus this
norm is at most twice the remaining degree in $\sqrt x$ after
subtracting the bare exponent.

The [replay](massive_index.log) gives the following coefficients.
All omitted powers below the indicated cutoff vanish in each row.

| levels | sector | truncated index |
|---|---|---|
| $(2,-2)$ | all, through $x^3$ | $1+10x+75x^2+220x^3$ |
| $(2,-1)$ | $(1,2)$ through $x^8$ | $x^2-3x^4+20x^5-5x^6-36x^7+157x^8$ |
| $(2,-1)$ | $(2,4)$ through $x^8$ | $x^4-3x^8$ |
| $(4,-2)$ | $(1,2)$ through $x^6$ | $x^3-3x^5+16x^6$ |
| $(3,-1)$ | $(1,3)$ through $x^7$ | $2x^{13/2}$ |

The first row reproduces [Belin, Singh, Vadalà and Zaffaroni,
(5.2)](https://arxiv.org/abs/2512.04146). The leading coefficient
in the second row comes entirely from flux $((1,0),(1,1))$ up
to Weyl permutation. A signed index does not determine unsigned
multiplicities away from such a bound.

## 3. The nonabelian world-volume constraint

Use the signs of [Aharony, Jafferis, Tomasiello and Zaffaroni,
(5.35)–(5.39)](https://arxiv.org/abs/1007.2451) (AJTZ).
They write levels $(k_1,-k_2)$ with positive magnitudes here.
For this section take $k_1>k_2>0$, so the flux integers are
$n_0=k_1-k_2$ and $n_2=k_2$. Reversing the signs leaves the
divisibility test unchanged. The brane wraps the smooth
two-sphere at a pole. Let $r$ denote the number of wrapped D2
branes. In their choice of $B$-field, the matrix equation for
the world-volume curvature is

$$
 \mathcal F=\beta I_r,\qquad
 b=\frac{1}{(2\pi l_s)^2}\int_{S^2}\beta=-\frac{n_2}{n_0}.
$$

Here $l_s$ is the string length. For a smooth ordinary $U(r)$
Chan–Paton bundle this equation has a solution **if and only if
$b$ is integral**.

Indeed project the connection to $PU(r)=U(r)/U(1)$. The
curvature vanishes since the right hand side is central. Fix a
projective frame at one point. Parallel transport is path
independent on the simply connected $S^2$, giving a global
parallel projective frame. Lift it on the two hemispheres to
unitary frames. Their connection matrices are central and the
transition on the equator is $e^{i\theta}I_r$. Thus the bundle
is a line bundle tensored with $\mathbb C^r$, with degree on
each line

$$
 \frac{1}{2\pi}\oint d\theta=b\in\mathbb Z .
$$

Conversely at integral $b$ take the degree-$b$ line bundle.
The difference between the required curvature and a connection
curvature of that degree has zero integral, hence is exact on the
sphere. Shift the connection by the primitive, in the same units,
and take $r$ copies. A large $B$-field gauge transformation
shifts $b$ by an integer and preserves the result.

The determinant bundle tests only $rb\in\mathbb Z$. For example
$(k_1,-k_2)=(3,-1)$ gives $b=-1/2$. At $r=2$ the determinant
has allowed degree $-1$, yet a central solution would have even
degree. The step from trace quantization to existence following
AJTZ (5.39) therefore requires an extra condition. The field
theory counterpart is the absence of a weight $(3,-1)$ dressing
of a $1$ by $3$ block. Even for $N\ge3$ where the block fits,
two $A$ rows cannot supply a nonzero three-colour alternation.

More generally the two criteria coincide,

$$
 n_0\mid n_2\quad\Longleftrightarrow\quad
 (k_1,-k_2)=n_0(\ell+1,-\ell),\qquad
 \ell=\frac{n_2}{n_0}\in\mathbb Z_{>0}.
$$

At equal ranks and $N\ge\ell+1$ a single smooth D2 with
$\ell$ units of induced D0 charge in magnitude corresponds to
the flux totals $(\ell,\ell+1)$. Its trial scalar exponent is
$1+n_0\ell(\ell+1)/2$. The flux with rank multiplicities
$(n_2,k_1)$ all at one has $s_1=n_0$ and exponent
$n_0^2+k_1 k_2/2$ by [the flux sum](flux.md), when the ranks
allow it. This is AJTZ (4.13). The same topological totals
can also come from $s_{n_0}=1$, with exponent
$n_0+k_1 k_2/2$. Their difference is $n_0(n_0-1)$.
The index bound singles out the latter for $n_0>1$.

For a direct classical check use the rectangular solution of
[Dymarsky, Klebanov and Seiberg, (4.10)](https://arxiv.org/abs/hep-th/0511254).
In AJTZ (4.10) at common positive $\sigma$, take $B_j=0$ and
use $i=1,\ldots,\ell$ as a row label. The only nonzero entries
of the two matrices are

$$
 (A_1)^i{}_{i}=\sqrt{\frac{n_0\sigma}{2\pi}(\ell+1-i)},\qquad
 (A_2)^i{}_{i+1}=\sqrt{\frac{n_0\sigma}{2\pi}i}.
$$

Here the two slots refer to different colour spaces and $i$ is
fixed in each displayed entry. The squared row norms add to
$n_0(\ell+1)\sigma/(2\pi)$. At an interior column $j$ the sum
uses $(\ell+1-j)+(j-1)=\ell$ and at the two ends the single
entry gives $\ell$. Thus the two moment maps are
$k_1\sigma I_\ell/(2\pi)$ and $-k_2\sigma I_{\ell+1}/(2\pi)$.
The quartic F-terms vanish and the determinant is nonzero by
the same triangular recurrence as for $\Delta_A$.

The [four-cycle integral](geometry.md) gives the classical mass exactly in this ansatz.

These are tests of the specified scalar dressing and the
smooth central-curvature ansatz. They do not exclude branes
with other world-volume degrees of freedom, string endpoints,
singular configurations, or spinning operators.
