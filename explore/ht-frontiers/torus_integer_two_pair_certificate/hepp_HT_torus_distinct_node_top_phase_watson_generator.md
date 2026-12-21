# Exact top-phase Watson generator and the resonance obstruction

This applies to the paired scalar torus link at one reciprocal direction with distinct nonzero integer projections \(n,j\) and \(n\ne\pm j\), after normalizing that direction's reciprocal length to one. Write \(K=2\pi\), \(h=\rho/(2\pi\lambda)\), and use \(K\) as a formal marker **after** the integer endpoint exponentials have been evaluated at one. The mass-one cubic terms have their usual common Fourier normalization; S_j here is the relative coefficient of h^j, with the simple mass-one term of m2 included. There is no claim about arbitrary Fourier phases that do not have those integer endpoints.

## Degree bound and exact rational generating function

In a triple group let \(c_r\) be its three spatial shift centers, \(n_r=(c_r)_x\) the labels along the reciprocal axis, \(c=\sum t_rc_r\), and \(V=\sum t_r|c_r|^2-|c|^2\). For a polynomial in simplex weights the exact phase moment is
\[
\mathbb E[P(t)e^{iK\sum t_rn_r}]
=\frac{2}{(iK)^2}\sum_r
P(e_r+(iK)^{-1}\partial_n)\prod_{s\ne r}(n_r-n_s)^{-1}.
\]
The center shifts in H supply hK per factor, while the leading variance exponential supplies hK² per factor V. Every other variance occurrence carries at least as much h per power of K. More precisely for a term with c center factors and q variance factors the K exponent of the term before the phase moment is \(c+2q\), and its relative h order is at least c+q. Since V vanishes at every simplex vertex, at least q derivatives are necessary when a factor V^q is present. The moment therefore reduces the maximal K exponent by at least q+2. Thus no relative coefficient S_j from this group contains K-degree exceeding j−2; for real sign-averaged even powers only the largest admissible even degree matters. Simple m2 starts at relative h² and its multiplier is analytic in \(\rho^2=K^2h^2\), so it satisfies the same degree bound. The finite receipts may have lower Laurent degrees; they are not bounded below by this argument.

For the **top** coefficient \(K^{j-2}\), equality forces exactly c+q=j and exactly q simplex differentiations. Hence the only terms are the leading direct H translation and leading variance exponential, and all q derivatives differentiate the factor \(V^q\). Its gradient at vertex r can be replaced by \(g_s=|c_s-c_r|^2\): the difference from the true gradient is a common multiple of the all-ones vector and the divided difference is translation-invariant in n. Resumming the two Taylor expansions gives the following rational one-variable generator for each triple group:
\[
[K^{j-2}]S_j^{\mathrm{group}}
=-2\operatorname{Re}[z^j]\sum_r
\frac{H(-i e_x-zc_r)}
{\displaystyle\prod_{s\ne r}(n_r-n_s-i z|c_s-c_r|^2/2)} .
\]
Here H is the exact multiplier \(H_I(w)=-2(d\cdot w)(I\cdot w)/(|w|^2(|w|^2+4))\) of the selected paired source I; the complex squared norm is the bilinear polynomial. The normalized simple m2 contribution to that same top coefficient is \(8[z^{j-2}]H_2(z^2,-i e_x)\), with the full finite-radius exact multiplier \(H_2\), not its zero-shift approximation. This gives an exact finite computation of the top-phase coefficient at any j without the higher Gaussian derivatives. In the square fourth-jet and hex sixth-jet fixtures the lower K degrees canceled over the shell independently, so this generator alone recovers their nonzero highest-phase receipts.

A second derivation of its algebraic meaning: at the translated pole \(w_r=-i e_x-zc_r\), the other shifted mass-one denominator equals \(2iz(n_r-n_s-i z|c_s-c_r|^2/2)\). Thus the generating function is exactly a finite sum of translated simple-pole multipliers times \(8z^2\), evaluated at their individual transverse saddle centers before taking Taylor coefficients. This is one reason no ordinary fixed-w angular Taylor degree can be substituted in place of the endpoint calculation.

## Why repeated projections change the rule

If two labels coincide, \((N,N,M)\), the same moment is genuinely a **face** integral. Put \(s=t_3\):
\[
\int_0^1 F(s)e^{iK(M-N)s}ds,\qquad
F(s)=2(1-s)\int_0^1P((1-s)(1-v),(1-s)v,s)dv .
\]
Its exact integer-endpoint expansion is the finite integration-by-parts sum of \((-1)^\ell(F^{(\ell)}(1)-F^{(\ell)}(0))/(iK(M-N))^{\ell+1}\), not the vertex divided-difference formula. For \(P=V^q\), the repeated face \(s=0\) has \(F(0)=2\|c_1-c_2\|^{2q} B(q+1,q+1)\ne0\) for distinct centers. The moment can therefore begin at K⁻¹ even when the polynomial vanishes at every vertex; the derivative delay by q is lost. The real/inversion average can still cancel odd imaginary terms but does not restore the distinct-node degree bound. This is a sharp mechanism explaining why the regular harmonic hierarchy cannot be carried unchanged through a resonant phase calculation.

## Independently executed exact generator tests

The following compact direct rational series tests independently recover the nonzero square S4 top coefficient and hex S6 top coefficient computed with the full higher Watson series. They do not independently recompute the lower-K cancellations; those are in the exact full-replay notes.
Standalone [exact replay](hepp_HT_torus_distinct_node_top_phase_watson_generator_replay.py).