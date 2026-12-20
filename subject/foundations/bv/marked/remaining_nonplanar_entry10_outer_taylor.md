# Entry 10 outer tail: analytic inversion, exact cancellation, and a quantitative finite radial prefix

The result converts the region \(\max(|u|,|v|)\ge64\) to finitely many explicitly algebraic compactified coefficient integrals with rigorous radial truncation error below \(10^{-9}\). It does **not** discard the outer region: the retained coefficients must be integrated. This does not certify the sign of the complete selected amplitude.

Use earlier chart and Cartesian affine prefactor \(1/(512\pi^2)\). For \(w=n/t\), \(t=|w|^{-1}\), \(|n|=|p|=1\), homogeneity scales the normalized stars \(S_0,S_1\) by \(t^3,t^2\) respectively from centers \((n,tp,0)\). Use zero-based component convention for \(L,B\) in the lower-focus note. Put
\[
 b=\sqrt{1-2t\,n\cdot p+t^2},\quad P=1+t+b,\quad J=(n+p)/P,\quad j=eJ,
\qquad a=An,\quad a_p=Ap,\quad b_n=Bn,\quad\beta=ep .
\]
For a component of the scaled stars set
\[
 S_A=-\{A\cdot B-(a-ta_p)b_n[1/(bP)+1/b^2]-a b_n(1/P+1)\}/(bP),
\]
\[
 T_A=jS_A+\{(a-ta_p)b_nj/(bP)-a b_n(\beta-j)/P-(A\cdot e)BJ-(B\cdot e)AJ\}/(bP).
\]
These follow directly from the weighted perimeter formula: the scaled center-difference row is \(tB\), the incenter \(tJ\), and the short edge \(tp\) has \(Bp=0\). Consequently the stars at \(w\) are \(t^3 S\) and \(t^2 I\), where \(I=(B\cdot e)Ln/(bP)+t T\). In particular
\[
 U(w)=t^5 \widehat U(t,n),\quad V(w)=t^5 \widehat V(t,n),\qquad
 \widehat U=\det(I,S),\quad \widehat V=\det(T,Ln).
\]
The \(\widehat V\) formula removes the identically parallel leading row before division by \(t\). At \(t=0\), \(S=-(LB-3(Ln)Bn)/2\), hence \(\widehat U(0)=-\tfrac14(B\cdot e)\det(Ln,LB)\). Since \((LB)_1=0\), it is proportional to \(\bar z_n\). The sole prospective logarithmic radial term in the large-\(u\) hierarchy is its product with \(z_n^2 n_{\rm top}\), whose \(n\)-sphere integral vanishes exactly by the phase about the topological axis. Thus no subtraction on an angularly clipped cap is permitted or needed.

## Uniform elementary bounds

On complex \(|t|\le1/4\), use the earlier bounds \(|b|\ge3/4,\ |P|\ge19/16,\ |J|\le2\), and row norms \(|A|\le3,\ |B|\le5,\ |e|\le3/2\). Per component one obtains \(|S_A|\le140,\ |T_A|\le600,\ |I_A|\le182\). Indeed the auxiliary \(S\) numerator bound is \(15+3.75(5)(4/3+16/9)+30\), to multiply by \(4/3\); the auxiliary \(T\) bound is \(280+(50+45+50+48)(4/3)\). Consequently \(|\widehat U|\le51000,\ |\widehat V|\le1800\).

Two useful global constants are \(\int d^3w\,|V(w)|\le2.1\cdot10^8\) and \(\int d^3w\,|w|\,|U(w)|\le2.5\cdot10^{10}\), uniformly in the unit \(p\). Here is a deliberately conservative derivation: outside \(|w|\ge4\) use the \(r^{-5}\) bounds just proved, and inside radius \(1/4\) about either focus use the earlier \(44200/r\) for \(U\), and \(1020/r^2, (4000/3)/r\) for \(V\) near \(0,p\) respectively. In the remaining region \(|w|\le4\), both focal radii are at least \(1/4\), the triangle perimeter is at least 2, the product of perimeter and all three side lengths at least \(1/8\), and the diameter at most 5. The ordinary perimeter formula gives component bound 960 for \(S_0\): its scalar numerator is bounded by \(15+2(15)(1+5/2)\), since only two difference edges survive. The weighted expression gives \(4(960)+8(375+292)\le9200\): the incenter norm is at most 4, its distances to vertices at most 5, the two weighted Hessian corrections are at most \(2\cdot15\cdot5\cdot5/2=375\), and the linear correction at most \(5\cdot5\cdot4+8\cdot3(4+4)=292\). Each ordinary \(F(w)\) component is bounded by 32 there. Thus \(V\) is at most \(588800\) and \(|w|U\) at most \(70656000\) on an enclosing ball of volume at most \(1024/3\) using \(\pi<4\). The elementary integrals in the other three regions then leave ample slack in both constants.

## Three-part outer chart

Take \(R\ge64\) and split the region \(\max(|u|,|v|)\ge R\) into \(|u|\ge8|v|\), \(|v|\ge8|u|\), and \(1/8\le |u|/|v|\le8\) up to null boundaries.

* In the first region use \(t=1/|u|\). Then \(0<t\le t_*=\min(1/R,1/(8\max(1,|v|)))\), and analyticity radius \(\sigma=1/(4\max(1,|v|))\). The outer \(u\)-density has measure \(dt/t\) times the analytic factors. Its oriented numerator bound is \(106250|V(v)|\), from \(51000(5/4)(5/3)\): the source after extracting \(t^{-2}\) is \(z_nz_p(z_n+t z_v)\), and the normal ratio has analytic modulus at most \(5/3\). The constant Taylor term vanishes after the full \(n\)-sphere moment above. Keep degrees 1 through \(k\).
* In the second region use \(t=1/|v|\), with exchanged roles in \(t_*,\sigma\). The density has measure \(dt\) times the analytic factors and bound \(3750|u||U(u)|=1800(5/4)(5/3)|u||U(u)|\). The source after extracting \(t^{-1}\) is \(z_u z_p(tz_u+z_n)\). Keep degrees 0 through \(k\).
* In the comparable region order the larger radius \(1/t\) first, the smaller \(\lambda/t\), \(1/8\le\lambda\le1\). The radial two-volume measure is \(\lambda^2t^{-7}dt\,d\lambda\). The stars contribute \(t^{10}/\lambda^5\); the rescaled source has the factor \(t^{-2}\) and remaining bound 2. The Coulomb normal ratio is independent of \(t\) and bounded by 1 on the real angular domain (its diagonal value is immaterial). Thus use measure \(t\,dt\), analytic radius \(\sigma=\lambda/4\), and bound \(2(51000)(1800)\lambda^{-3}\) per order. Keep degrees 0 through \(k\).

Every radial endpoint ratio \(t_*/\sigma\) above is at most \(1/2\) (take \(t_*=1/R\) in the comparable region). Cauchy and integration bound the omitted series respectively by the corresponding analytic majorant times \(2^{-k}/(k+1)\), \(t_*2^{-k}/(k+2)\), and \(t_*^2 2^{-k}/(k+3)\). With \(k=64,R=64\), multiply the first two remainders by \(1/(128\pi)\) after the moving sphere area and use the stated global \(u/v\) constants. For the third use \(1/32\) after both sphere areas, both radial orders, and \(\lambda^{-3}\le512\). The sum of these fully elementary error bounds is below \(10^{-9}\) (rational replay gives a bound under \(5.2\cdot10^{-11}\) using \(\pi>3\)). These bounds concern the omission **after** the Taylor prefixes, not the magnitude of the prefixes.

Each coefficient in the two hierarchical regions is polynomial in the moving unit vector and integrated by rational spherical moments. The remaining \(u\) or \(v\) has algebraic weights including the min endpoint; reciprocal radial parametrization compacts its infinite part, whose algebraic integrability follows from the bounds above. The comparable region retains the ratio variable and an algebraic direction kernel; it is compact and bounded almost everywhere after the normal is included. Thus all finite prefix integrals are constructive candidates for certified cubature. No interval for those integrals or for the middle region has yet been obtained. The companion replays independent original-star identities at three outer radii and three orientations, the leading signed cancellation, and the total radial remainder.

## Dimension of the finite outer prefix after angular reduction

In each hierarchy, the moving large-radius sphere enters each Taylor coefficient polynomially in its unit vector: expand the two normalized stars and the mixed normal at fixed retained vector and fixed \(p\). Exact sphere moments remove that sphere. The global rotation of the retained vector and \(p\) then contracts a finite polynomial tensor; the hierarchy prefix has only two retained variables (radius and its cosine with unit \(p\)), not its original four.

The comparable prefix likewise admits a three-variable chart. Use polar angles \(\theta,\psi\in[0,\pi]\) of \(n,m\) about \(p\), and relative azimuth \(\phi\). The common azimuth factors out after simultaneous rotation. Each Taylor numerator is a finite azimuth trigonometric polynomial; each side distance in its coefficients sees only its own polar angle. The only mixed denominator, after the compatible scaling, is \(\sqrt{A-B\cos\phi}\) with \(A=1+\lambda^2-2\lambda\cos\theta\cos\psi\), \(B=2\lambda\sin\theta\sin\psi\). Apply the finite \(K/E\) reduction or the positive-term Fourier series from the compact chart; the remaining three variables are \(\lambda,\theta,\psi\).

A diagonal-inclusive truncation estimate survives in these coordinates. In the Fourier notation \(d=\sqrt{A-B},D=\sqrt{A+B}\), let \(W=\sin\theta\sin\psi/h\). On \(1/8\le\lambda\le1\), \(D\le2\), \(W\le\sqrt8\), and \(W(1-r)\le8d\): use \(D^2\ge4\lambda\sin\theta\sin\psi\). Also
\[
 d^2=(1-\lambda)^2+2\lambda(1-\cos(\theta-\psi))
 \ge (1-\lambda)^2+\frac{(\theta-\psi)^2}{2\pi^2}.
\]
For fixed \(\theta\), the other two variables thus admit the same radial plane exponential majorant as in the compact Fourier lemma, up to the fixed Jacobian \(\sqrt2\pi\). The explicit normal numerator is \(O(d)\) at zero relative azimuth. Regrouping signed modes at each common \(j\) therefore gives the same integrated \(O(N^{-3})\) absolute bound, with the displayed constants replacing the earlier rectangle weights. No new angular gap is required. This is a reduction of the adapted compact prefix, not a numerical enclosure of it.

[Replay the rescaled star identities and rational tail bound](remaining_nonplanar_entry10_outer_taylor.py).
