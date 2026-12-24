# Joint r/physical-source polynomial and large-r shifted-source law for the fully definite all-even family

## Scope and normalizing convention

Use the already verified strict all-even family attaching \(m=2r\) physical paths to the same original old rank-eight core, with all \(2m+1\) added/return widths and all four original old active times integrated independently over their positive axes. Keep the old held widths, cycle convention and fixed cut source of that family. The two independently chosen physical source parameters are ξ>0 and g>0; write \(y=1/g\). At every integral they are held constant. Let \(V_r\) be the sum of \(2r\) independent uniform (0,1) variables, the normalized cube-slice measure of the unrestricted return/path chart, so \(\Lambda=\xi+yV_r\). Relevant exact inputs are the previously proved [all-even positive full-width Beta reduction and fixed source ledger](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/b4bf922/explore/ht-frontiers/physical_even_path_obstructions/unrestricted_original_widths_exact_beta_elimination.md#derived-directly-from-the-full-fixed-source-signed-form), old-core rank-one Gram controls, and the [formal Λ signed \(D^5\) cancellation](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/486ca58/explore/ht-frontiers/physical_even_path_obstructions/unrestricted_signed_five_determinant_inverse_powers_cancel.md#L5-L9). The r=1 fully definite signed coefficient, already independently checked, calibrates a nonzero leading ξ coefficient below. No values of other r-reference integrals are assumed.

Use the already published cofinite normalization \(F\), in which
\[
 \mathcal I_{\rm physical}(r,\xi,y)=N_r\,(-1)^r\,\frac{(2\pi)^r}{(2r+1)\mathcal D(r)}\,F(r,\xi,y),\qquad
 \mathcal D(r)=(r+3/2)_7 .
\]
Here \(N_r\) denotes precisely the fixed nonzero global physical graph/orientation factor of that normalization. Define **\(Q=-F\)**, the r-independent extra minus chosen to agree with the sign of the measured r=1 stripped amplitude. In particular \(Q(1,\xi,y)=\mathcal D(1)\mathcal I_{\rm stripped}(1,\xi,y)\) in the existing r=1 convention. Equivalently physical amplitude is \(N_r(-1)^{r+1}(2\pi)^r Q/((2r+1)\mathcal D(r))\). No parity-independent sign of the raw physical or differently stripped amplitude is asserted. All zero and nonzero statements survive these factors.

For clarity on the pairing count: the \(2r\) new marks contribute baseline \((2r-1)!!\), absorbed in deriving the published scalar \((2\pi)^r/(2r+1)\); it is not divided out a second time. The ordinary new-new covariance is \(-\theta\). A sector with \(2s\) mixed old slots has \(r-s\) remaining new pairs, whose sign factors as \((-1)^r(-1)^s\). The extracted common \((-1)^r\) is exactly the parity above. The residual \((-1)^s\), other attachment signs, and the global r-independent minus \(Q=-F\) are included in the fixed sector coefficients \(C_{s,n,k}\) below.

## Joint polynomial bound and finite old masters

Let \(\theta=b/(1+bJ)\), \(q=\theta J\), \(J=d/a>0\) from the old Gram. Let \(s\in\{0,1,2,3,4\}\) indicate that \(2s\) old marks are matched to new marks. The ratio of injection-and-pairing counts for those fixed old slots relative to the all-new pairing baseline is exactly
\[
\frac{(2r)_{\underline{2s}}(2r-2s-1)!!}{(2r-1)!!}
=2^s(r)_{\underline s}.
\]
For r<s the falling factorial vanishes, as it should. This count is valid also when the old return is among the mixed old slots: the assigned distinguished covariance then changes from \(-\theta h_i\) to \(1-\theta J\), but no pairing multiplicity changes. The old signed orientation/minor set remains fixed under adding paths in this family; powers \(2^s\) may be included in its r-independent sector coefficients.

After removing the common \(\theta^r(1-\theta J)\) and pairing baseline, the full signed matching polynomial has the form
\[
 \sum_{s=0}^4(r)_{\underline s}\sum_{n=0}^6\sum_{k=0}^{n+1}
 C_{s,n,k}(X)\,\theta^n\Lambda^k .
\]
The uniform n≤6 cap follows from the formal signed D^5 theorem; equivalently use the fact that a polynomial of degree≤4 in r whose high-θ coefficients vanish at all positive integers has each sector high coefficient zero. The stronger **valuation constraint**
\[
 C_{s,n,k}\ne0\quad\Longrightarrow\quad n\ge s+k-1
\]
is termwise. With the return mixed, replacing one θ by \(1-\theta J\) leaves \(\theta^{s-1}\) after the common factor and all Λ choices come from ordinary currents with θ. With the return not mixed, the sector starts at \(\theta^s\), and a Λ factor can avoid θ only in the single old return current. The remaining old-old covariances/means are affine in θ and cannot reduce this valuation. These exceptional two mechanisms cannot occur simultaneously; that is what gives the improvement by at most one.

The old master
\[
 \Pi_{s,n,k}=\int_{\mathbf R_+^4} a^{-3/2}J^{-n-1} C_{s,n,k}(X)\,dX
\]
exists absolutely term by term. A convenient proof isolates \(J^{-n}C_{s,n,k}\) by fixed finite tensor polynomial interpolation in \(q=\theta J\in(0,1)\), Λ on any fixed finite grid, and r at five distinct positive integers. At every such fixed node the termwise factored signed matching sum is uniformly bounded in X: all old current/covariance response entries are bounded by the positive fixed complementary Gram inverse (additions are positive rank one), J is bounded strictly away from zero by the exact matching compact determinant coefficient ratios of the fixed old core, and common \(\theta^r(1-q)\) is algebraically factored before evaluation. The interpolation matrix is fixed and finite. Finally \(a^{-3/2}J^{-1}\) is integrable by the verified \(a(X)\ge a_f\prod_i(1+X_i/9)\) and positive uniform J lower bound. This argument does not assume convergence of an individual ungrouped Schwinger monomial without proof.

Consequently the exact normalized period is
\[
 Q(r,\xi,y)=
 \sum_{s,n,k}\Pi_{s,n,k}\,
 (r)_{\underline s}\, n!
 \prod_{j=n+1}^{6}(r+3/2+j)\,
 \sum_{p=0}^{k}\binom{k}{p}\xi^{k-p}y^p\,\mathbb E V_r^p .
\]
The empty product equals 1. This uses the exact beta identity \(\mathcal D(r)B(n+1,r+3/2)=n!\prod_{j=n+1}^6(r+3/2+j)\). The moments of a sum of \(2r\) uniforms are rational polynomials in r of degree p, with leading coefficient 1. To see this explicitly, partition p labeled factors by which summand they use; a set partition into j blocks contributes \((2r)_{\underline j}\prod_{B}\mathbb E U^{|B|}\), and only the partition into p singletons reaches degree p, giving leading \((2r)^p(1/2)^p=r^p\).

At fixed y the joint \((r,\xi)\) degree is at most 7, because each displayed term has degree bounded by \(s+6-n+p+(k-p)=s+6-n+k\le7\). The joint \((\xi,y)\) degree is at most 7; \(r\) alone and \(y\) alone have degree at most 7. The ordinary total degree counting all three independently is only bounded by 14 (e.g. the moments may multiply \(y^7\) by \(r^7\)); do not assert total degree seven in all three. The leading ξ^7 term must have \(s=0,n=6,k=7,p=0\), and is hence a constant independent of r and y. It is strictly negative **in Q=-F normalization**, by the r=1 directed complete source coefficient and positive factor \(\mathcal D(1)\). In particular no fixed g produces an identically zero source polynomial at any r; no unresolved r-reference scans are an input.

## Exact scaled-source asymptotic with nonzero leading polynomial

For fixed \(y>0\), put \(\xi=r\chi\). Uniformly for χ,y in compact sets,
\[
 r^{-7}Q(r,r\chi,y)=\mathcal R_\infty(\chi+y)
 +r^{-1}\left[\mathcal S_\infty(\chi+y)+\frac{y^2}{12}\mathcal R_\infty''(\chi+y)\right]+O(r^{-2}).
\]
Here \(\mathcal R_\infty(z)=\sum_{n=s+k-1}n!\Pi_{s,n,k}z^k\) has degree 7 and strictly negative leading coefficient (same as the constant ξ^7 coefficient); it is not claimed known numerically apart from that sign. The independent finite-master polynomial \(\mathcal S_\infty\) collects the next-order terms \(n=s+k\) plus the weights \((\beta_n-\binom{s}{2})\) on the leading sectors, where \(\beta_n=\sum_{j=n+1}^6(3/2+j)=(6-n)(n+10)/2\). This follows by expanding the falling factorial and the beta polynomial, and by
\[
 \mathbb E(\chi+yV_r/r)^k=(\chi+y)^k+\frac{y^2}{12r}\frac{d^2}{dz^2}z^k\big|_{z=\chi+y}+O(r^{-2}),
\]
using mean \(r\), variance \(r/6\), symmetry, and exact fixed-degree moments of \(V_r\). This is an exact polynomial asymptotic, not a claim about thermodynamic limits of the unrestricted physical phase or remaining source variables.

A simple real zero \(\omega>y\) of \(\mathcal R_\infty\) produces exactly one nearby real positive source branch, analytic in \(r^{-1}\) after scaling:
\[
 \xi_*(r)=r(\omega-y)
 -\frac{\mathcal S_\infty(\omega)+(y^2/12)\mathcal R_\infty''(\omega)}
       {\mathcal R_\infty'(\omega)}+O(r^{-1}).
\]
This is the ordinary analytic implicit-function theorem applied to the explicitly polynomial-in-\(1/r\) normalized Q. Multiple positive limiting zeros and roots approaching \(\xi/r=0\) require separate analysis; no total count follows from this simple-root statement. Since the leading term in χ is a fixed negative constant and all lower coefficients of \(r^{-7}Q(r,r\chi,y)\) remain bounded for \(r\ge1,y\) in a compact positive interval, Cauchy's polynomial bound yields a uniform eventually negative large-source cone \(\chi\ge M\). Existence of a finite M is asserted, not its numerical location. In particular if a fixed y lies above every real zero of \(\mathcal R_\infty\), no positive ξ zero persists for sufficiently large r; this follows from compact uniform negativity plus the same large-source cone.

## Eventual exact positive-zero topology at fixed g

Fix \(g>0\) (hence y). Q is a real polynomial in r,ξ with fixed nonzero ξ^7 leading coefficient. Work over the characteristic-zero field \(\mathbb R(r)\). Remove any common power \(\xi^e\) that is identically a factor (the ξ=0 boundary is never counted), and take the monic squarefree part of the remaining polynomial in ξ by its gcd with its derivative. Its constant term, leading term and discriminant are all nonzero as rational functions of r; any denominators or exceptional specialization of the gcd identities cause only finitely many real r problems. If permanent repeated factors need tracking, the standard squarefree factorization over the same field tags their multiplicities; their pairwise resultants are nonzero rational functions and add only finitely many exceptions. Above the largest exceptional real r, every specialized distinct real root varies locally continuously (indeed analytically), cannot cross ξ=0, escape to infinity at a finite r, change reality without collision, or meet another factor. Hence the count of positive real roots and multiplicities is constant on that terminal interval and in particular for sufficiently large integer r. This is a qualitative theorem only: it does not disclose the eventual count or determine the relevant limiting master coefficients.
