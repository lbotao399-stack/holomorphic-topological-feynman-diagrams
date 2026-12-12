# All-order proof audit of the universal period statements

This audit addresses the two remaining universal claims in criterion C3:
the square of the original topological Gaussian form and the sharp
positive-integer wheel period span. The proofs below are valid at
arbitrary size. The independent rational controls in `verify.py` check
their original normalizations, signs and finite examples.

The files were regenerated from the published scientific checkpoint
`557896bb7ab2ac1d33a5966378b6bb50ce85930a` after the earlier transient
checkout became unavailable. Fresh receipts are used throughout; no
earlier unpublished numerical receipt is being asserted to have survived.

## 1. Original Gaussian form and its square

Use the original cycle matrix `C`, diagonal positive edge-time matrix `t`,
period matrix `M=CtCᵀ`, and `U=det M`. The exterior differential acts on
the edge times. The connected covariance of the cycle one-forms is the
antisymmetric matrix of two-forms

\[
-\frac12\,dM\,M^{-1}\wedge dM.
\]

This is the original covariance, including the factor `−1/2`. The
diagonal current covariance gives terms proportional to `dt_e∧dt_e`
and hence contributes zero. Wick's formula for the centered real
Gaussian gives, at even positive loop number `n`,

\[
\rho_n
=U^{-1/2}\operatorname{Pf}\left(-\frac12dM M^{-1}\wedge dM\right).
\]

At odd `n`, the centered Gaussian moment of its `n` linear factors is
zero. This is an exact identity before the edge-time integral.

For the even case, write `M⁻¹dM` for the matrix whose entries are
one-forms; all following products include the exterior product. A
cyclic move of the first factor across `2j−1` odd factors gives

\[
\operatorname{tr}(M^{-1}dM)^{2j}
=(-1)^{2j-1}\operatorname{tr}(M^{-1}dM)^{2j}
=-\operatorname{tr}(M^{-1}dM)^{2j}=0.
\]

The entries of `(M⁻¹dM)²` have even degree, so they lie in a commutative
rational algebra. Newton's identities apply there, including when the
algebra has nilpotents. All its positive power traces vanish. Beginning
with the first elementary coefficient, induction in Newton's identities
therefore makes every positive elementary coefficient zero. In
particular,

\[
\det\big((M^{-1}dM)^2\big)=0.
\]

The Pfaffian-square identity also applies over this commutative algebra.
Factoring the ordinary degree-zero matrix `M` gives

\[
\begin{aligned}
\rho_n\wedge\rho_n
&=U^{-1}\det\left(-\frac12dM M^{-1}dM\right)\\
&=\left(-\frac12\right)^n
  \det\big((M^{-1}dM)^2\big)=0.
\end{aligned}
\]

Thus the square vanishes for every positive loop number, with no graph
enumeration, series-parallel restriction or bound on `n`. The proof uses
the actual original Gaussian form, rather than a component chosen from
it. The connection to the original currents is separately checked by
comparison with `topological/tb.py`.

For independent real directions the Gaussian factors multiply. The
local bulk kernel consequently vanishes at every positive loop number
when there are at least two topological directions. With exactly one
topological direction it vanishes at odd loop number. Any finite word
of the original holomorphic currents multiplies these zero forms and
does not alter the conclusion.

## 2. External real Fourier momenta and the local limit

At nonzero external momentum the real Gaussian has a mean, so the
finite-cutoff form need not vanish. The extension to the local kernel
uses the complete boundary argument in
[bulk-fourier/README.md](../bulk-fourier/README.md), including its
unbounded heat faces.

In each ordered edge-time chart, scale by the largest time and denote
the successive ratios by `x₁,…,x_{E−1}`. The term containing `j`
unpaired real means acquires exactly

\[
r^{j/2}e^{-rP}.
\]

Here `P` is the nonnegative original Fourier energy and `r` is the
largest edge time. For a prefix containing `a` edges and cycle rank
`ℓ`, the positive cotree monomial bounds `U` from below. Each nonzero
cycle minor uses a cotree, so the holomorphic blocks already use at
least `Hℓ` of these edges. The remaining covariance and mean bounds
give the exponent plus one

\[
\frac12\bigl(a-(H+T)\ell\bigr)\ge\frac12.
\]

The inequality is exactly the original local admissibility condition,
applied to each connected component of the prefix. All inserted
holomorphic currents are bounded by sums of absolute external sources,
using their positive spanning-tree average. The real means obey the
energy bound in the cited proof. The complete integrand therefore has
an integrable majorant with ratio dependence

\[
\prod_{i=1}^{E-1}x_i^{-1/2}.
\]

It is uniform even when the upper heat cutoff is infinite. On the
actual lower boundary `r=ε/(x₁⋯x_{E−1})`, every interior ratio point has
`r→0` as `ε→0`. All `j>0` terms vanish, while the `j=0` term tends to
the centered Gaussian form. Dominated convergence proves equality of
the local kernel with its zero-momentum value. This verifies the scope
of Section 1 without assigning zero to the finite-cutoff integral.

## 3. Integer wheel periods: upper inclusion

Use the original positive-integer spoke powers `a_i`, rim powers `ρ_i`
and denominator power `q`, with `∑_i(a_i+ρ_i)=nq`. Strict convergence
on the complement of each edge gives `1≤a_i,ρ_i≤q−1`. The complete
position-space and radial normalization is the one in
[Paper I, wheel proof](../../../papers/I_circuits/sections/periods.tex).

The angular harmonic of degree `ν` in real dimension `2q` has
multiplicity

\[
\binom{\nu+2q-1}{2q-1}-\binom{\nu+2q-3}{2q-1}
=\frac{2s^2}{(2q-2)!}\prod_{j=1}^{q-2}(s^2-j^2),
\qquad s=\nu+q-1.
\]

The subtraction removes the traced homogeneous polynomials. For a
positive position power `β≤q−1`, the normalized angular coefficient
is

\[
r^{\nu+\beta}\frac{(\beta)_\nu}{(q)_\nu}
\sum_{h=0}^{q-1-\beta}
 \frac{(\nu+\beta)_h(\beta-q+1)_h}{(\nu+q)_h h!}\,r^{2h}.
\]

The parentheses here denote the rising factorial, as in the source
proof. In normalized form the Gegenbauer Rodrigues identity is

\[
\frac{C_\nu^{q-1}(z)}{C_\nu^{q-1}(1)}(1-z^2)^{q-3/2}
=\frac{(-1)^\nu}{2^\nu(q-1/2)_\nu}
 \frac{d^\nu}{dz^\nu}(1-z^2)^{\nu+q-3/2}.
\]

Integrating by parts `ν` times has no endpoint contribution. The
derivative of the kernel supplies `(2r)^ν(β)_ν`, and the beta-integral
normalization supplies `(q−1/2)_ν/(q)_ν`. It remains to take the
zeroth spherical coefficient with parameters `A=β+ν`, `Q=q+ν`.
Its coefficient of `r^{2h}` is exactly

\[
\begin{aligned}
&\sum_{j=h}^{2h}\frac{(A)_j}{j!}\binom{j}{2h-j}
 (-1)^{2h-j}2^{2j-2h}\frac{(1/2)_{j-h}}{(Q)_{j-h}}\\
&=\frac{(-1)^h(A)_h}{h!}
 \sum_{k=0}^h\frac{(-h)_k(A+h)_k}{(Q)_k k!}
=\frac{(A)_h(A-Q+1)_h}{(Q)_h h!}.
\end{aligned}
\]

For the last finite identity, integrate the expansion of `(1-u)^h`
against the normalized beta weight `u^{B−1}(1-u)^{Q−B−1}`. The
answer is `(Q−B)_h/(Q)_h`; equality of rational functions extends
the result to `B=A+h`, and `(Q−A−h)_h=(-1)^h(A−Q+1)_h`.
This proves the angular formula at every index. Equivalently, expanding
the original angular kernel uses the exact spherical moment
`⟨z^{2m}⟩=(1/2)_m/(q)_m`, with every odd moment zero.
The checker performs this latter calculation independently, including
coefficients beyond the point where the displayed finite sum terminates.

The finite link identity in Paper I follows by comparing both residues
at every simple pole and the value at infinity. Combining all links
before radial convolution gives only integer spectral poles. The fan
convergence inequalities put every pole in `|h|≤q−2`. Every link
contributes at most one occurrence to a node, so its multiplicity is at
most `n`. The convolution pole order is consequently at most `2n−1`.

The spherical multiplicity has a double zero at zero and a simple zero
at every other possible pole. The remaining pole orders are at most
`2n−3` at zero and `2n−2` elsewhere. The spectral function is odd:
replacing the spectral parameter by its negative exchanges the left and
right convolution residues, and their sum is zero because there is no
residue at infinity. Opposite-pole coefficients therefore satisfy

\[
B_{-h,u}=(-1)^{u+1}B_{h,u}.
\]

Every even zeta coefficient cancels. The original unsplit angular
kernel is a positive mixture of positive-semidefinite tensor kernels;
its cyclic harmonic traces are nonnegative. Convergence hence excludes
a polynomial spectral part and forces the total simple-pole coefficient
to vanish. Summing each remaining partial fraction over integers gives
an odd zeta value plus a rational finite harmonic sum. This proves

\[
\mathcal P_q(W_n)\subseteq
\mathbb Q+\sum_{j=2}^{n-1}\mathbb Q\zeta(2j-1)
\]

for every strictly convergent positive-integer input. No independence
of the displayed real constants is required.

## 4. The sharp threshold at every wheel size

At `q=2`, strict convergence forces every edge power to be one. The
radial convolution gives

\[
I_2(W_n;\mathbf1)=\binom{2n-2}{n-1}\zeta(2n-3).
\]

At `q=3`, the complete admissible node multiplicities are the pairs
`1≤N₀,N₁≤n`, `N₀+N₁≥n+1`, and the single-node case `(n,0)` when
`n≥4`. This statement is uniform: the three possible node types can
be ordered cyclically as the intermediate types, then the upper types,
then the lower types. The original radial drift gives permitted spoke
powers for every such ordering. Conversely those drift transitions
exclude any additional pair.

The two-pole convolution has the generating function and complete
coefficient formula derived in
[wheel_sharp.tex](../wheel-sharp/wheel_sharp.tex). The square root
there is `σ=√((1+x+y)²−4xy)` with constant term one. The rational and
odd-zeta generating polynomials are

\[
g_0(\sigma)=-\frac{(2\sigma-1)(\sigma+1)}{12},
\qquad
g_w(\sigma)=\frac{\sigma(\sigma^2-1)}6
\big((\sigma-1)^{w-1}-\sigma^{w-1}\big).
\]

The extra residue at infinity has weight `2(N₀+N₁)−5`. At
`N₀+N₁=n+1` this is the highest classical weight `2n−3`; at larger
total multiplicity it is above the period space in Section 3 and cancels
against the corresponding finite residues. The coefficient identity
includes this residue. The annihilating functional used below has no
coordinate above `2n−3`, and its coordinate at `2n−3` vanishes by the
classical period, so this extra residue contributes zero to that
functional for every admissible multiplicity pair.

The decisive algebraic lemma is valid at every `n`: if a polynomial
`f(σ)` of degree at most `2n−2` has zero coefficients for every
`x^iy^j` with `0≤i,j≤n−1` and `i+j≥n−1`, then `f` is even and has
degree at most `n−2`. To verify it, expand
`f(√(1+t))=∑Λ_m t^m` and use `t=2(x+y)+(x−y)²`. At total degree
`n−1`, the independent polynomials
`(x+y)^{n−1−2j}(x−y)^{2j}` force the first interval of `Λ_m` to
vanish. At each subsequent degree `m≤2n−2`, a surviving coefficient
of `x^{n−1}y^{m−n+1}` forces `Λ_m=0`. Thus the Taylor series agrees
to degree `2n−2` with a polynomial of degree at most
`⌈(n−1)/2⌉−1`.

Write `f(σ)=E(σ²)+σO(σ²)`. Squaring the preceding equality gives a
polynomial identity of degree at most `2n−2`. If `O` were nonzero,
the multiplicity of the root at `t=−1` on the term
`(1+t)O(1+t)²` would be odd, whereas a polynomial square has even
multiplicity. Hence `O=0`, proving the lemma.

Now take a rational linear functional annihilating the formal period
vectors. The classical period kills its highest-weight coordinate. The
remaining multiplicity pairs make the box coefficients of its linear
combination of the `g_w` vanish. The lemma makes this combination even.
But the odd coefficient of `g_0` is `−σ/12`, while the highest odd
coefficient of `g_w` is

\[
[\sigma^w]g_w=\frac{(w-1)(w-2)}{12}\ne0.
\]

Eliminating the highest odd degree successively forces every coordinate
of the functional to vanish. Thus the formal period vectors have full
rank `n−1`. Their actual real values span the claimed rational space
even if there are additional arithmetic relations among the zeta values.
The positive cotree identity gives nesting with increasing integer `q`.
Consequently

\[
\mathcal P_2(W_n)=\mathbb Q\zeta(2n-3),\qquad
\mathcal P_q(W_n)=\mathbb Q+\sum_{j=2}^{n-1}\mathbb Q\zeta(2j-1)
\quad(q\ge3).
\]

## 5. Exact replay and scope

Run from the repository root with Python and SymPy:

```bash
python explore/circuit-general/period-theorem-audit/verify.py
```

`--write` explicitly regenerates `checks.json`; the default compares
the freshly calculated result with that receipt without modifying it.
The checker supplies its own exterior algebra and Pfaffian recursion,
uses a separate matrix inverse, compares original graph forms, integrates
the original angular power series by beta moments, and checks the
even-polynomial lemma with an independent binomial expansion. It also
compares complete radial wheel values and every multiplicity pair in
the recorded finite range. The exact ranges and counts are in the
receipt. The all-order conclusions follow from Sections 1–4.

No new five-loop census entry, defect graph, finite-cutoff zero, physical
brane result or manuscript score is claimed by this audit.
