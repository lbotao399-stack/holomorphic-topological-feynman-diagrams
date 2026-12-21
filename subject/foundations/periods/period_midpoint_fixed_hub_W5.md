# Strict midpoint-marked scalar with a genuine level-two arithmetic sector

Consider dimension four with two independent unit-power stars on hubs \(0,1,z\), and add one unit edge from the moving hub \(z\) to the distinct **fixed external midpoint** \(1/2\). The fixed values are collinear on the real axis. This is an honest strict positive position integral with fixed external geometry, not a vacuum/projective scalar integrating the fourth hub. The normalized local star is \(F/(z-\bar z)\) with \(F=4iD_{\rm BW}(z)\); see [Todorov, Eq. (3.20)](https://inspirehep.net/files/f744fc1063bd766c952d20c97a5e034c#page=14) for the same angular convention. After the two stars, the dimension-four angular density relative to the normalized plane is \(-(z-\bar z)^2/2\). Hence the graph scalar is
\[
 G=-\frac12\int_{\mathbb C}\frac{F(z)^2}{|z-\tfrac12|^2}\,\frac{d^2z}{\pi}.
\]
The star is bounded off \(0,1,\infty\), and has at worst logarithmic growth at the two finite punctures and \(O(r^{-2}\log r)\) at infinity. These estimates prove absolute graph convergence, including the isolated \(1/r^2\) singularity at the midpoint in four real dimensions. Equivalently \(F\) vanishes linearly across the real line near the midpoint, so the projected plane integrand has a locally integrable extension there.

With \(L=\log2\), the complete exact scalar is
\[
 G=\frac{341}{4}\zeta(5)-28\zeta(3)L^2+\frac{32}{3}\zeta(2)L^3-\frac{32}{15}L^5
 -64\,L\,\operatorname{Li}_4(1/2)-64\,\operatorname{Li}_5(1/2).
\]
It has homogeneous weight five. The exact level-two motivic class is nonordinary: the ordered weight-three primitive cut followed by two weight-one \(\log2\) cuts is \(-56\). The corresponding numerical period is not claimed to be outside the numerical ordinary MZV span without a cyclotomic period injectivity result.

## Fixed alphabet and exact single-valued primitive

Change coordinate \(z=(1+w)/2\); then \(d^2z/|z-1/2|^2=d^2w/|w|^2\). The points \(0,1,1/2,\infty\) become \(-1,1,0,\infty\), respectively. Use the single-valued HPL generating series of [Brown's arbitrary-finite-alphabet construction](https://www.ihes.fr/~brown/RHpaper5.pdf), normalized at \(w=0\), in the positive-form alphabet
\[
 \omega_0=dw/w,\quad \omega_1=dw/(1-w),\quad\omega_{-1}=dw/(1+w).
\]
Its fixed-letter primitives obey \(\partial_w L_{aw}=\omega_a L_w\), with the first subscript indicating the outer letter. The transformed coordinate logarithms are \(X=L_{-1}-2L,\ Y=-L_1-2L\). The exact numerator is
\[
 F((1+w)/2)=-L_{1,-1}(w)+L_{-1,1}(w)+2L(L_1(w)+L_{-1}(w)).
\]
Indeed its holomorphic derivative is \(-X\omega_1-Y\omega_{-1}\), as is the derivative of the displayed right-hand side. Both are single-valued with at most logarithmic growth at the fixed punctures, and both have zero regularized constant at \(w=0\); the difference is antiholomorphic, with removable punctures by its logarithmic growth, hence a zero constant.

Shuffle the square of the displayed \(F\), and prepend 0 in every functional word to obtain \(H\) with \(\partial_wH=F^2/w\). Division by \(\bar w\) and circle Stokes gives \(C=-2G=\operatorname{reg}_{w=\infty}H\): the inner constant at \(w=0\) is zero and the nonsingular denominator at \(w=\pm1\) makes their circle terms vanish. The absolute convergence already shown controls the limit. Under inversion \(w=1/t\), the left KZ alphabet homomorphism is
\(\phi(e_0)=-e_0+e_1-e_{-1},\ \phi(e_1)=e_1,\ \phi(e_{-1})=e_{-1}\).
The ratio \(\phi(L(t))^{-1}L(1/t)\) has zero holomorphic derivative and removable punctures, so is constant. Its value at either endpoint by regularization gives \(\operatorname{reg}_{w=\infty}L(w)=\phi(S_+)^{-1}S_+\), where \(S_+=\operatorname{reg}_{w=1}L(w)\).

The exact finite KZ replay constructs the two ordinary associators \(Z_+,Z_-\) from the tangential basepoint at 0 to \(\pm1\). They are related by \(w\mapsto-w\), which preserves the 0 form and swaps the other forms with sign minus. With the antiholomorphic letters \(Y_0=e_0,\ Y_\pm=S_\pm^{-1}e_\pm S_\pm\), cancellation of local monodromy gives simultaneously \(S_\pm=Z_\pm\operatorname{rev}(Z_\pm)(Y)\). The fixed point contracts through one more word degree per step (the two nonzero endpoints already have weight-one constants); it is solved through degree five, sufficient for the integral. Contracting \(\phi(S_+)^{-1}S_+\) gives 71 admissible convergent level-two endpoint words for \(C\), sorted coefficient SHA-256
\[
 \mathtt{accba660eca09bf6029c7aa2ff89d8d48c9e989431ed86c2520ccfd0ff80e4b9}.
\]
This resolves the full scalar, not an approximation or an individual leading coefficient of an expansion.

## Compact exact Euler-sum reduction and independent enclosure

The replay `period_midpoint_fixed_hub_W5_exact_EDS.py` uses only rational colored shuffle/stuffle (including one-leading-one regularized relations), exact reflection \(t\mapsto(1-t)/(1+t)\), and the ordinary \(t\mapsto t^2\) distribution identity. For a convergent word \(0^{n_1-1}\epsilon_1\cdots0^{n_d-1}\epsilon_d\), \(\epsilon_i=\pm1\), the descending colored sum has colors \(\epsilon_i\epsilon_{i-1}\), \(\epsilon_0=1\), and overall sign \(\prod_i\epsilon_i\). This pins the relation convention. The exact reduction has 108 admissible weight-five words, 100 independent checked relations, and yields the displayed compact formula in an eight-column coordinate family. In particular \(\operatorname{Li}_n(1/2)\) is generated in the same word algebra by \(t\mapsto t/(1+t)\), which sends its word \(0^{n-1}1\) to \((0-(-1))^{n-1}(-1)\). No precomputed level-two data table or numerical relation search is required for the exact identity.

The offline `period_midpoint_fixed_hub_W5_Holder.py` evaluates each word by Chen splitting at \(1/2\); the reversed suffix-side change \(t\mapsto1-t\) maps the alphabet to \(0,1,2\). Each factor has a rational power series dominated by a polynomial times \(2^{-n}\), and the replay uses explicit rational tails. For the full graph, outward bounds from the complete word vector are
\[
 22.2353554113041861183383<G<22.2353554113041861184782.
\]
An independent positive direct integration `period_midpoint_fixed_hub_W5_position.py` uses the Bloch–Wigner representation and polar coordinates about \(w=0\); at the finest displayed grid it gives \(22.235355411304184\). The latter is a numerical cross-check, not a rigorous interval.

## Motivic nonordinary witness

In weight three, the level-two primitive class is normalized by \(\zeta(3)\mapsto1\) and products \(\mapsto0\). It is computed on all twelve admissible length-three words by an exact rational duality, colored shuffle/stuffle, and distribution quotient, independently of the full weight-five compression. For segment cuts between arbitrary points in \(\{-1,0,1\}\), Chen composition through 0 reduces this primitive functional to the difference of the two endpoint projections modulo products; reflection gives the \(-1\) endpoint. The unipotent weight-one projection is the coefficient of \(\log2\) in the real logarithm of endpoint differences, with normalized unit tangents at coincidences and the differential-form signs included.

The exact replay `period_midpoint_fixed_hub_W5_ramification.py` gives \(D_3(C)=112\,H_{-1,-1}(1)\) under the normalized primitive cut. Applying \(D_1\) twice to this weight-two class yields 112, since \(H_{-1,-1}(1)=\tfrac12\log^2 2\). For an ordinary MZV the lower word after any weight-three cut still uses only \(0,1\), and hence has zero weight-one \(\log2\) cut. This nonzero iterated ramification projection certifies that the constructed motivic lift does not descend to the ordinary motivic MZV subalgebra, even though a direct first weight-one test on the weight-five word vector does not reveal it. The factor relating \(C\) and \(G\) gives the physical residue \(-56\).


The direct \(D_1(C)\) itself has 20 nonzero word coefficients before reduction but reduces to zero under exact weight-four colored shuffle/stuffle, Möbius duality and distribution (31 relation pivots among 36 admissible words), independently checked in `period_midpoint_fixed_hub_W5_direct_D1.py`. It is therefore essential in this example to cut in weight three first.

## Arbitrary real external location and endpoint control

The same strict graph extends to any real \(\lambda\in(0,1)\) in place of the midpoint. In the fixed alphabet \(\{0,\lambda,1\}\), embed \(F\) from its two-letter alphabet, shuffle its square, and form the canonical single-valued primitive \(H_\lambda\) with \(\partial_z H_\lambda=F^2/(z-\lambda)\). The residue of \(H_\lambda/(\bar z-\lambda)\) gives the exact universal external-geometry reduction
\[
 -2G(\lambda)=\operatorname{reg}_{z=\infty}H_\lambda-\operatorname{reg}_{z=\lambda}H_\lambda.
\]
Both boundary constants are fixed-alphabet single-valued hyperlogarithmic periods; infinity may be mapped to zero by inversion, with transformed fixed alphabet \(\{0,1,1/\lambda\}\). Unlike the midpoint normalization, a generic rational \(\lambda\) need not reduce to the standard level-two alphabet. The upper bound and exact evaluation above concern the fixed external graph, not an integration over \(\lambda\).

At the degenerate endpoints \(G\) extends continuously and \(G(0)=G(1)=20\zeta(5)\). To see the uniform dominated limit, for every real \(\lambda\) use \(|\Im z|^2\le|z-\lambda|^2\); the Bloch–Wigner bound near a finite puncture is \(|F(z)|\le C|\Im z|(1+|\log r|)\), and at infinity it is \(C|\Im z|r^{-2}(1+\log r)\). The quotients are uniformly majorized by integrable functions, with a bounded majorant on the intervening compact region. At \(\lambda=0\) the kernel is the ordinary fixed-letter \(A_2[1]\) kernel, whose exact Fourier/ordinary EDS evaluation is \(A_2[1]=-40\zeta(5)\). The \(\lambda=1\) case follows by reflection. This illustrates that admitting a fourth external marked point can introduce a genuine arithmetic level-two sector even when its endpoint degenerations are ordinary.
