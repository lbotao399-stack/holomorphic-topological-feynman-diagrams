# Cofinite even-path transfer: pole support and finite contour interpolation

This is an independent review appendix for [the cofinite transfer](unrestricted_cofinite_even_loop_elliptic_transfer.md). It uses the actual fixed source references xi0=1000, g0=1 and the same physical orientation, not a varying source within the path integral. Public dependencies are:

- [full-domain Beta elimination](unrestricted_original_widths_exact_beta_elimination.md) (b4bf922), for the full-domain Jacobian and absolute positive-germ estimates;
- [signed D⁵ cancellation](unrestricted_signed_five_determinant_inverse_powers_cancel.md) (486ca58), for all-even signed D^5 divisibility;
- [actual physical w contour proof](unrestricted_eight_widths_physical_moving_cutoff_obstruction.md) for the exact named old determinant contours and final cycle extraction;
- [exact ten-loop compact class certificate](unrestricted_ten_loop_compact_elliptic_class.md) for the actual r=1 finite-field class test, not needed for the general-r pole support.

## 1. Common normalization and a conservative denominator bound

Let m=2r, D=a+bd and h=4+r. The unrestricted physical change of variables gives a measure $C_r b^{-r} B_m(v)\,dv\,db$, with

$$
C_r=g_0^{-2r}\frac{\Gamma(1/2)^{2r}\Gamma(3/2)}{\Gamma(r+3/2)},
\qquad
(2r-1)!!\,C_r=\frac{g_0^{-2r}(2\pi)^r}{2r+1}.
$$

Each individual matching supplies $b^r$: if 2s new slots attach to old, the b power is r+s or, if the marked return is among those old slots, r+s-1 (then s≥1). This cancels the b^{-r} before Beta. A factor D^5 with nonzero b-constant coefficient a cannot remove any guaranteed b^r. Grouping identical post-factor new rows gives the multiplicity $2^s(r)_{\underline s}$ after the extracted $(2r-1)!!$, with the common sign $(-1)^r$ and residual sign $(-1)^s$. The a power from new-new entries is $a^{r-s}$ with s≤4. The moments through degree eight of the sole remaining source variable v are $j![t^j]((e^t-1)/t)^{2r}$, polynomial in r of degree at most j; the only v dependence is polynomial in the fixed-reference affine variable xi0+v/g0. Thus after removal of common scalars, b^r and a^r, the pre-division numerator lies in $a^{-4}\mathcal R[b,r]$ and has r-degree ≤12, with $\mathcal R$ the old polynomial ring.

The D^5 quotient preserves polynomial dependence in r and has b degree ≤6. For explicit coefficient-ring hygiene, work over $\mathcal R[a^{-1}]$ and divide in ascending b using

$$
D^{-5}=a^{-5}\sum_{j\ge0}(-1)^j \binom{j+4}{4}(bd/a)^j.
$$

Only j≤6 is needed for the quotient, so after the earlier a^{-4}, a conservative common bound is **a^{-15}** and no other extra old denominator is created before Beta. No assumption that D is primitive in b over the old polynomial ring is needed. In particular this does not assert that a^{-4} necessarily suffices *after* division, or reuse the r=1 polynomial pole-degree caps at larger r.

The physical D exponent is nu=r+17/2. The direct full-positive beta identity for each retained monomial is

$$
\int_0^\infty b^nD^{-\nu}\,db
=a^{n+1-\nu}d^{-n-1}
  \frac{n!}{\prod_{j=0}^{n}(r+15/2-j)}.
$$

Here $0\le n\le6$. Restoring the extracted a^r, this yields old active terms

$$
 a^{n-15/2-s}d^{-n-1}\,x^p Z(y,z,w),
 \qquad 0\le s\le15,
$$

with fixed finite p,s and polynomial Z (or equivalent finite linear combinations). The only old denominators shown are a,d. Multiplying by the common nonzero beta denominator $Q_r=\prod_{j=0}^{6}(r+15/2-j)$ leaves a polynomial in r of degree at most 12+6=18. All omitted normalizing factors depend only on r and fixed conventions, not old active variables.

## 2. Every all-even y-residue is truly second kind

Write the old affine x forms $a=a_0+a_1x,\ d=d_0+d_1x$, and take the actual x-residue at $x_*=-d_0/d_1$. With ell the rational old x/return cross in the chosen convention, the determinant identity gives $a_*=-1000\ell^2/d_1$. Expanding the preceding old template at x_* and choosing j derivatives on its monomial part, $0\le j\le \min(n,p)$, gives x-residue terms proportional to

$$
 Z\,\ell^{\,2j-15-2s}\,
 d_1^{\,13/2+s-n-p}\,
 d_0^{\,p-j}a_1^{\,n-j}.
$$

This follows directly from the $d_1^{-n-1}$ residue factor, $x_*^{p-j}$, and $a_*^{j-15/2-s}$; constants and fixed algebraic branch factors do not affect support. In particular d0,a1 have **nonnegative integer powers** in every term, so their later Taylor derivatives cannot introduce poles. The r=1 formula in the exact compact-class replay uses the unextracted a^r, and agrees after accounting for that one a power.

At the y-residue $y_\ell=-\ell_0/e$ put $e=\ell_y$, $U=e\,d_1(y_\ell)$, and $Y^2=eU$. Since $\ell=e(y-y_\ell)$, taking the required y Taylor coefficient introduces only powers of e, powers of $d_1(y_\ell)=U/e$, and possibly the half power of this last factor. Thus the z differential is a rational coefficient times $dz/Y$ on the **same** old cubic, with all finite poles at eU=0 and possible infinity. These are ramified points on the smooth cubic, including infinity. The differential is odd under Y↦−Y; the residue at every fixed ramification point is hence its own negative and vanishes. This proves the required genuine second-kind condition for the whole normalized span, not by guessing an arbitrary compact projection of third-kind terms and not by extrapolating the r=1 pole-order bound.

## 3. Finite interpolation is enough for the physical contours

Use eight distinct positive integer counts r, for example 1,…,8, by the sharper valuation bound in the main proof (nineteen still suffice using the preliminary bound above). After the physical Beta integrations and fixed nonzero normalization, the original *old density* at any r is exactly a linear combination of those eight actual densities (Vandermonde interpolation in r). All have the same old-variable domain. The positive-germ absolute estimates in the public width theorem apply to each actual density, so this equality can be integrated there without assuming individual symbolic monomials converge.

For continuation use the same old a0,d0,a1,d1,ell,e,U and the same named loops and detours of the definite proof. Extra a powers above can only alter pole orders at those old divisors. They introduce neither a new branch locus nor a new endpoint. On the positive-approach and tail pieces, the underlying old rank-one positivity/Sherman–Morrison bounds control each of the finitely many reference actual densities; constants may depend on the reference count, and the allowed neighborhoods can be intersected. On the compact detoured pieces the root-clearance and unit inequalities are purely old geometry; on y or z endpoints the higher finite principal parts produce only algebraic local contributions and the same logarithmic-residue operations. No infinite-r uniform numerical bound is required, and no complex interpolation of a width domain precedes the positive Beta identity.

Analytic continuation along the common based loops, differences, x/y residue extraction and compact class modulo exact forms are linear on this finite span. The final two distinct fixed-endpoint flips therefore make the same nonzero compact cycle independent of r; second-kindness kills puncture-loop periods. At w=1 the resulting compact class is a two-coordinate polynomial of degree at most seven by the sharpened return-width valuation bound. A nonzero actual r=1 class makes at least one coordinate polynomial nontrivial; there are at most seven positive integer r at which the compact class can vanish. For every other r the existing definite moving-w argument uses the same nonconstant elliptic modulus and irreducible compact monodromy to give the claimed non-Liouvillian kernel/primitive. This does not classify the finite possible exceptional r or a fully definite w endpoint.
