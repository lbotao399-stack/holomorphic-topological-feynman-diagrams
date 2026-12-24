# Signed small-retained-to-spare boundary finite part in mode-zero matching

Canonical fixed 2244343341, original physical moving mode
zero, ordinary xy/xu and half yu. For a fixed interval
\(0<b_0<b_1<\infty\), restrict actual spare shell at height r
and its leading matched density to \(b=s/r\in[b_0,b_1]\),
where s is smaller retained height. Keep all angles and
the larger retained height \(v\ge s\). Then the matched
difference on integrating r from 0 to h has coefficient
\[
    \frac1{18\sqrt\pi}\int_{b_0}^{b_1}K(b)\,db
       \quad\text{at } h^3\log(1/h),
\]
where \(K(b)<0\) and the integral is explicit:
\[
\begin{split}
 K(b)&=b\int_{\mathbb R} W(z)\,dz\int_{\mathbb R}
 \frac{2\,dw}{\pi(1+w^2)^2}\,
 [T_b(z,w)+T_b(z,w)^{1/2}j_0(e^{-2d_b})-2],\\
 W(z)&=(1+z^2)^{-3/2},\qquad j_0(m)=J_0(m)/J_0(0),\\
 \cosh d_b&=[1+b^2+(bz-w)^2]/(2b),\qquad
 T_b=b(1+z^2)e^{-d_b}.
\end{split}
\]
Moreover \(K(b)=O(b)\) at zero and
\(K(b)=-16/(15b)+O(b^{-2})\) at infinity. Thus its lower
height face finite part exists:
\[
 \mathcal L=\int_0^1 K(b)\,db+
                 \int_1^\infty [K(b)+16/(15b)]\,db .
\]
No sign of this *renormalized* integral or identity with the
entire mode-zero next coefficient is asserted in this note.

## Physical face limit and normalization

Near anchor3 write spare angle \(\pi+rw\), small retained
angle \(\pi+s z\), large retained angle \(\pi+v z'\);
use \(s=br\) and \(v=r^\alpha\), \(0<\alpha<1\). The leading
retained relative damping \(e^{-h_{xy}}/(s/v)\) tends
to \((1+z'^2)^{-1}\) for both anchor3. The smaller-site
exact normalized damping tends to \(T_b\), and the larger
damping ratio tends to one. For x-small the angular \(J_0\)
ratio tends to one. For y-small it tends to \(j_0(e^{-2d_b})\)
and the small physical damping is square-root. Thus the
two matched terms are exactly the two bracket terms shown,
subtracting 1 from each. The radial differential
\((s/v)\,ds\,dv= r^2 b\log(1/r)\,db\,d\alpha\).
The two exact retained angular normalizations each give
\(1/(8\pi)\), the Lorentz w law is the normalized law
above, and the larger-site angular mass is \(4/3\).
The common physical \(8\pi\sqrt\pi\) before these
angular components gives \(1/(6\sqrt\pi)\) in the shell;
integration in r gives the stated \(1/(18\sqrt\pi)\).

To justify the dominated face limit, on the entire
near-anchor3 arc normalized original angular charges per
retained height are uniformly bounded, as in the global
h³log² proof. The true original spare angular density
including extracted damping powers is bounded by
\(C(1+w^2)^{-2}dw\,dr\). The matched leading has the same
uniform w-tail bound with bounded retained heights. Therefore
truncating w to any fixed large bounded interval loses an
arbitrarily small normalized shell amount, uniformly in r
and the compact b interval. On a fixed w cut, both exact
normalized retained ratios to \(rP_3\) (or its root)
are uniformly bounded: near retained anchor3 compare
the two denominators \(R_i^2+\phi_i^2\) and
\(R_i^2+(\phi_i-t)^2\) using \(|t|/R_i=O_{b_0,W}(1)\);
else apply fixed-angle separation and \(P_3\ge R_i/4\).
Thus the same original normalized \(\nu\) angle profiles
provide tail domination after each retained rescaling.
The region \(v\) close to its lower \(br\) endpoint has
bounded density in \(\alpha\); its width tends to zero.
For both retained at anchor0 fixed rescaled angles, the
normalized original ratio tends to one and gives no
matched difference. Opposite anchors vanish by the
retained distance relative to \(s/v\). Nonanchor retained
tails are dominated and vanish, as in the earlier proof.
Actual outside the spare near3 arc is already
\(o(r^2\log(1/r))\) irrespective of retained support,
by the sharper higher-only exterior proof (applies to
whole original shell there). The leading missing w-tail
outside the spare fixed arc tends to zero at this scale
uniformly in the compact b interval. These observations
justify actual all-angle face convergence.

## Strict sign and finite log subtraction

Put \(\lambda=1/b\), \(A=1+z^2\),
\(V=1+\lambda^2+(z-\lambda w)^2\).
The exact limiting model has
\(T_b=2A/[V+\sqrt{V^2-4\lambda^2}]\).
Write \(G_\lambda(x)=2/[1+\lambda^2+x^2+
\sqrt{(1+\lambda^2+x^2)^2-4\lambda^2}]\).
Then for every \(\lambda>0\),
\(G_\lambda(x)\le (1+x^2)^{-1}\), strictly for x≠0:
compare the square root to \(1+x^2-\lambda^2\)
by squaring when that right side is nonnegative
(the squared gap is \(4\lambda^2 x^2\)).
Thus \(\int W(z)T_b(z,w)dz\) is strictly less than 2:
compare it to the convolution of
\((1+z^2)^{-1/2}\) with \((1+z^2)^{-1}\) at shift
\(\lambda w\), bounded by its maximum at zero by
even decreasing convolution. The latter holds by
layer-cake or monotone truncation, even though the first
factor is not L¹ alone; the convolution here is finite.
Its value at zero is \(\int W=2\).
Weighted Cauchy-Schwarz gives
\(\int W T_b^{1/2}<2\), and \(j_0\le1\).
This proves \(K<0\) and \(|K(b)|\le4b\) for small b.

For b→∞, on \(|w|\le c/\lambda\) use the same exact even
Taylor as earlier. Its fourth-order bound
\(O(\lambda^4(1+|w|)^4)\) is uniform in z:
use a complex \(\lambda\) disk of radius
\(c_1/(1+|w|)\), where \(V/A\) stays uniformly close
to one and \(\sqrt{V^2-4\lambda^2}/A\) has the controlled
principal branch (use \(|z|/A\le1/2\)).
The normalized \(J_0\) is uniformly analytic there because
\(m=(\lambda T_b/A)^2\) is small.
After averaging w→−w, integrate this remainder against
the Lorentz weight on the bounded w region; it is
\(O(\lambda^3)\). For \(|w|>c/\lambda\), the uniformly
bounded angular z integrals of each original term (≤2)
and leading term give \(O(\lambda^3)\) Lorentz tail.
The quadratic coefficient there has numerator growing
at most \(O(1+w^2)\), integrable in z, so truncating its
w integral costs \(O(\lambda^3)\) after multiplying
\(\lambda^2\). The exact total quadratic coefficient
for the two orders with normalized w law is \(-16/15\).
Multiplying by b gives the asserted endpoint expansion
and convergent finite part. No analytic cancellation
between different radial matching faces has been assumed.
