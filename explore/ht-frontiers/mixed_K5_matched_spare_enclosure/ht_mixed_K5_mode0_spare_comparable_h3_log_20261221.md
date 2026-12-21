# Signed comparable-height contribution to the physical mode-zero h³ log term

Corrected canonical fixed K5 2244343341, actual real moving
pure mode zero, ordinary xy/xu and half yu. This isolates a
precise *mode-zero* sector and its logarithmic divergence. It
does not by itself identify or sign the full next term after the
verified \(-4h^3\log^2(1/h)/(135\sqrt\pi)\).

Fix \(a_0\in(0,1)\). On both the actual spare strip \(R_u<h\)
and its matched leading linear density, restrict retained heights
to \(a=s/v\ge a_0\), \(s=\min(R_x,R_y),v=\max(R_x,R_y)\).
All real angular directions are included. Let
\(B_{\ge a_0}\) denote the reduced two-site coefficient on precisely
that retention-ratio support (at no spare height). Then
\[
 I_{0,u;\,a\ge a_0}(h)-8\pi\sqrt\pi h B_{\ge a_0}
  = S(a_0)\,h^3\log(1/h)+o(h^3\log(1/h)),
 \quad
 S(a_0)=\frac1{24\sqrt\pi}\int_{a_0}^1 C(a)\,da .
\]
The exact angular kernel \(C(a)\) is strictly negative for every
\(0<a<1\), and \(C(a)=-64/(45a)+O(1)\) near zero. Consequently
\[
 S(a_0)+\frac8{135\sqrt\pi}\log(1/a_0)
 \longrightarrow \frac1{24\sqrt\pi}
       \int_0^1\left(C(a)+\frac{64}{45a}\right)da .
\]
The finite renormalized constant on the right is a sector
contribution, not a claim about its sign or about the whole
\(h^3\log\) coefficient.

## Actual exterior suppression on this support

Use the global main-anchor proof
ht_mixed_K5_mode0_spare_global_h3log2_20261221.md.
For u near anchor3 with \(s>16r,\ |t|>s/4\), original
normalized conditional angular charges are uniformly bounded,
and actual integrated angular wing costs \(O((r/s)^3)\).
Multiplying by \(s/v\) and writing \(s=av, ds\,dv=v\,da\,dv\)
gives \(C r^3/(a^2v^2)\,da\,dv\); integrate \(v\ge16r/a\)
then \(a\in[a_0,1]\) to get \(O_{a_0}(r^2)\) per dr.
The corresponding leading Lorentz wing is bounded identically.
The low s part with \(a\ge a_0\) forces \(v\le16r/a_0\)
and has area \(O_{a_0}(r^2)\) with uniformly bounded
angular probability for actual near3 and leading. Other spare
angles are excluded from the main t representation only after
their actual charge is bounded: foreign u away both anchors gave
\(O(r^2)\) in the global proof, and the anchor0 angular argument
in ht_mixed_K5_spare_nonzero_modes_h3_log_20261221.md provides
\(o(r^2\log(1/r))\) for the *entire* original shell there,
not just its higher-mode increment. This holds with or without
the retained ratio restriction. Hence the main matched inner
chart alone determines the stated coefficient.

## Exact comparable angular coefficient

In the main chart put \(w=t/r\), \(v=r^\alpha\),
\(s=av\), \(0<\alpha<1\), and \(\epsilon=r/v\). The leading
angle law in w is \(2\,dw/[\pi(1+w^2)^2]\).
The exact t,-t averaged original-to-leading deviation is
\(O((r^2+t^2)/s^2)\), so after dividing by \(\epsilon^2\)
it has integrable Lorentz majorant uniformly for a≥a0.
Use the same rescaled retained angular bounds and dominated
convergence as in the global proof. The two height
variables after extracting \(\epsilon^2\) give
\(r^2\log(1/r) \,da\,d\alpha\). Other retained anchors give
zero at this normalized order (opposite suppressed by the
relative retained attenuation, same anchor0 by ideal angle
separation and \(O(r^2)\) relative even difference for fixed
rescaled angles). Thus only the two retained near anchor3
remain, with \(\theta_{\rm small}=\pi+av z\),
\(\theta_{\rm big}=\pi+v z'\).

Let \(A=1+z^2,\ A'=1+z'^2,\ W(z)=A^{-3/2}\) and
\(U(z)=A^{-7/2}\). Use
\[
 E_a(x)=e^{-\operatorname{acosh}((1+a^2+x^2)/(2a))},
                    \qquad x=az-z'.
\]
This is the limiting *actual* retained damping, with no
small-ratio approximation since a is fixed.
For distance exponent p, the first local term in \(r/R_i\)
is \(2p zw/A\), and the second after averaging the Lorentz w
law is \((-p+2p^2 z^2)/A^2\), from the exact H-ratio Taylor
in the mesoscopic proof. Include \(-1/(8A^2)\) for the half
site from \(J_0'(0)\) in its own \((r/R_i)^2\) degree. The
small-site ratio is \(\epsilon/a\), large-site is \(\epsilon\).
The angular cross term for one order is
\(4p_{\rm small}p_{\rm large}zz'/(aAA')=2zz'/(aAA')\).
Sum both x/y orders, and write
\(D_\Sigma(z)=(-13/8+(5/2)z^2)/A^2\). Then exactly
\[
 C(a)=\iint E_a(az-z')W(z)W(z')
    \left[\frac{D_\Sigma(z)}{a^2}+D_\Sigma(z')
                    +\frac{4zz'}{aAA'}\right]dz\,dz'.
\]
Each retained angular normalization contributes \(1/(8\pi)\)
per height. Combined with physical \(8\pi\sqrt\pi\) and the
normalized Lorentz probability, the shell prefactor is
\(1/(8\sqrt\pi)\); integrating \(r^2\log(1/r)\) gives the
factor 1/3 in S(a0). All shifted exact Poisson amplitudes are
represented here by their genuine limit as v→0 with fixed a,
not by assuming the previously hierarchical \(s/v\to0\) form
on a comparable sector.

## Strict sign and renormalized a endpoint

We have \(D_\Sigma(z)W(z)=(5/24)W''(z)-U(z)\) and
\(z W(z)/A=-W'(z)/3\).
For a<1, integrate by parts in z and z'; all boundary terms
vanish by decay, and the derivatives of the smooth E_a
are bounded for fixed a. The two pure second derivatives
and the mixed cross derivative combine to
\(2(5/24)-4/9=-1/36\) times its second x derivative.
Move this derivative back onto \(W(z')\) if desired, obtaining
\[
 C(a)=-\frac1{36}\iint E_a(az-z')W(z)W''(z')\,dz\,dz'
   -\iint E_a(az-z')\{a^{-2}U(z)W(z')
                                    +W(z)U(z')\}\,dz\,dz'.
\]
This identity also covers the a→1 limit by its right-hand
expression and dominated convergence, without differentiating
a coincident cusp. Since \(W''\ge-3W\), the first term is at most
\(\frac1{12}\iint E_a WW\). Moreover
\(F(z')=\int E_a(az-z')W(z)dz\) is even decreasing in
\(|z'|\): convolution of two nonnegative even decreasing
functions is even decreasing (layer-cake centered-interval
overlap establishes it). The factor \(U/W=(1+z'^2)^{-2}\)
is likewise even decreasing. Their covariance under
normalized \(W(z')dz'\) is nonnegative, by the double
difference covariance identity. Therefore
\[
 \iint E_a W U\ge \left(\frac{\int U}{\int W}\right)
                   \iint E_a WW=\frac8{15}\iint E_a WW .
\]
This proves strict negativity of C, even if its other negative
term is discarded.

At a→0, \(E_a(az-z')/a\to1/A'\).
On \(a\le1/4\) the explicit denominator representation
\(E_a(x)/a=2/(V+\sqrt{V^2-4a^2})\), \(V=1+a^2+x^2\),
gives
\[
 \left|E_a(az-z')/a-1/A'\right|
 \le C\{a^2(1+z^2)+a|zz'|+a^2\}
\]
by a uniformly bounded derivative in V≥1 and the uniform
square-root perturbation \(O(a^2)\) there.
The right side is O(a) after integrating against
\(|D_\Sigma(z)|W(z)W(z')\), because its z² moment and the
z' absolute first moment are finite. The larger-site term
is O(a) from \(E_a\le a\), and the cross term is O(1).
The coefficient of \(1/a\) is then
\[
 \left(\int (D_1+D_{1/2}) W\,dz\right)
 \left(\int W(z')/(1+z'^2)\,dz'\right)
   =(-16/15)(4/3)=-64/45 .
\]
The error is bounded as claimed, so its finite renormalized
integral exists. The \(\log(1/a_0)\) divergence is precisely
consistent with the independent disjoint hierarchical
coefficient after integrating the log-height triangle, but
does not prove that all terms in their matched finite parts
are exhausted. No full-mode or fixed-period numeric change
is inferred.
