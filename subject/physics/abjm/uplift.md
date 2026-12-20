# Finite Einstein–Maxwell fields on the massive IIA branch

**[P+C]** On every smooth [symmetric AJTZ background](periods.md)
the following is a local bosonic uplift of four-dimensional
Einstein–Maxwell with negative cosmological constant. The
general pure-supergravity truncation result is the corollary
on p. 12 of [Cassani, Josse, Petrini and Waldram](https://arxiv.org/abs/1907.06730).
Here the internal fields and their normalization can be
verified directly, including both Maxwell invariants.

## Fields

Let $g_4$ be Lorentzian, $f=dA$ locally, and use unit AdS radius.
For the stress tensor $T_{\mu\nu}$ the requisite equations are

$$
\begin{aligned}
 T_{\mu\nu}&= f_{\mu\rho} f_\nu{}^\rho
        -\tfrac14 g_{4\,\mu\nu} f_{\rho\sigma} f^{\rho\sigma},\\
 d*_4 f&=0,\qquad
 R_{\mu\nu}(g_4)=-3 g_{4\,\mu\nu}+2T_{\mu\nu}.
\end{aligned}
\tag{1}
$$

Use the [dimensionless string-frame fields](vector.md), with
$e^{2A_{\rm warp}}/(4L^2)=b$ and $z=ip$ for the signed mass
parameter $p=\psi_1$. In the internal metric and all background
forms make the replacement

$$
 \xi=da+A_2-A_1\ \longmapsto\ \xi+2A .
$$

A hat denotes this replacement. The Killing vector is
$k=2\partial_a$ since the [supercharge frequency](graviton.md)
is $1/2$. Thus $A$ gives unit supercharge magnitude.
Take $g_{10}=b g_4+\widehat g_6$ and keep the dilaton fixed.
The NS field strength is

$$
 H=\widehat{dB}-(*_4 f)\wedge dy .
$$

In the oriented orthonormal planes of the internal metric let
$\omega_i=b w_i J_i/4$ for $i=1,2$, with third area
$Z=-dy\wedge\xi/2$. Define the two scalar coefficients of the
RR fluctuation by

$$
 r=y(z-b^{-2}),\qquad t=(zy^2-1)/b .
$$

Let $F_{\rm full}$ denote the background internal RR strengths
and their external four-leg duals, using the volume of $g_4$.
With $\mathcal F=f-i*_4 f$ the **finite** RR strengths are

$$
 \boxed{\displaystyle
 \widehat F_{\rm full}+\operatorname{Re}(\mathcal F\,\widehat R),
 \qquad
 R=\big[r+i t(\omega_1-\omega_2)+r\,\omega_1\omega_2\big]\,(1-iZ).}
\tag{2}
$$

Products of forms are wedges. The highest internal term is
$-ir\,\omega_1\omega_2 Z$. These signs give
$R_4=i*_6R_2$ and $R_6=-i*_6R_0$.

## Linear terms

Use $B=F_2/F_0$ and $U=i r/z$. In the notation $pB=(a_1,a_2,a_3)$
of [the vector calculation](vector.md), $a_3=-(y/b^2)'$,
where a prime denotes $d/dy$. Hence

$$
 \iota_k B-dU=-i\,dy,\qquad
 \iota_k dB=-d(\iota_k B)=0 .
$$

This proves $dH=0$ and gives the NS term in (2)'s coframe.
For $\Omega=e^{-B}(R+U F)$ use $u=r/z$ and let
$r_1=w_1(zy^2-1)/4$, $r_2=-w_2(zy^2-1)/4$, $r_3=-r$
be the coefficients of $R_2/i$. The three coefficients of
$\Omega_2/i$ are $x_j=r_j-a_j u$. With $P_{ij},T$ the
background Page coefficients of [the rotation equations](flavour.md)
and $M_{ij}$ the coefficients of $-\Omega_4$, substitution gives

$$
\begin{aligned}
 x_1+x_2&=-y(1-s)/(zb^2),\\
 x_1'-x_3/2&=-P_{13},\qquad x_2'+x_3/2=-P_{23},\\
 M_{12}'+(M_{13}-M_{23})/2&=T .
\end{aligned}
$$

In the last equation $\iota_k Z=dy$. These equalities give
$d\Omega=-\iota_k(e^{-B}F)$. The NS equation uses the
radial density $P_s$ of [the spin-two operator](graviton.md)
and RR background coefficients $G_{ij},K,V$ of [the singlet](vector.md),

$$
\begin{aligned}
 \left(\frac{P_s}{4b^2}\right)'={}&(K-zV)r+
 \left(zG_{23}+\frac{w_2}{w_1}a_1\right)r_1\\
 &+\left(zG_{13}+\frac{w_1}{w_2}a_2\right)r_2+
 (zG_{12}+Va_3)r_3 .
\end{aligned}
$$

The collapsing sphere coefficient vanishes at each pole,
and $4r_i/w_i=r_3$ there for that sphere. The radial
coefficients are analytic in squared radius. As in the
[flavour-vector regularity argument](flavour.md), boundedness
and the first-order equations extend the fluxes smoothly.

## Quadratic terms in the forms

On invariant forms the exact exterior derivative in the new
frame adds $f\wedge\iota_k$. This follows by expanding
$\widehat\eta=\eta+A\wedge\iota_k\eta$ and using
$\mathcal L_k\eta=0$. From (2),

$$
 \iota_k R=-i\,dy\wedge R .
$$

The quadratic part of the RR Bianchi identity
$(d-H\wedge)F_{\rm total}=0$ is the real part of
$\mathcal F\wedge(-if+*_4 f)\,dy\wedge R$. It vanishes since
$\mathcal F\wedge\overline{\mathcal F}=0$.

Write $E=\alpha^2 e^{-2\Phi}$ for the dilaton weight.
Three background identities suffice for the remaining terms,

$$
 |k|^2=g_6^{yy}=-b C,\qquad
 t^2-r^2=E|k|^2,\qquad
 |t|^2+|r|^2=Eb(2+C).
\tag{3}
$$

Indeed $1+C=y^2/b^2$ and
$E b V=\mu_s/4$ with $\mu_s=(1-y^2)(1-sy^2)$.
For instance $t^2-r^2=-C(b^{-2}-z^2 y^2)$.

For the internal NS equation the new term from the derivative
of $E*_{10}H$ is $E f f\,\iota_k(*_6 dy)$.
It equals $-E|k|^2 f f\,\omega_1\omega_2$.
By [democratic duality](vector.md) the RR quadratic source is

$$
 \tfrac12\operatorname{Re}
   \left[(f f-i f *_4 f)(2R_0 R_4-R_2 R_2)\right]
 =\operatorname{Re}\left[(f f-i f *_4 f)(r^2-t^2)\right]
    \omega_1\omega_2 .
$$

The second identity of (3) gives equality separately on
$f f$ and $f *_4 f$.

## Metric and dilaton

Use $|f|^2=f_{\mu\nu} f^{\mu\nu}/2$ and the string-frame
Einstein equation after the dilaton equation,

$$
 \mathrm{Ric}_{10}+2\nabla d\Phi
 -\tfrac12\langle\iota_{(\cdot)}H,\iota_{(\cdot)}H\rangle
 =\frac{1}{4E}
 \langle\iota_{(\cdot)} F_{\rm total},\iota_{(\cdot)} F_{\rm total}\rangle .
\tag{4}
$$

The inner product on polyforms pairs equal degrees. The RR
trace vanishes by duality. In a horizontal frame the new
bracket of horizontal vectors has vertical part $-f k$.
The Koszul formula contributes $-f_{\mu\nu}k/2$ to the
vertical part of the horizontal connection and
$k_m f_\mu{}^\nu/(2b)$ to the mixed connection, with $k_m$
the internal metric dual. In the horizontal Ricci tensor
the horizontal sectional term contributes $-3/4$ and
the mixed trace $+1/4$ times $|k|^2 f_{\mu\rho}f_\nu{}^\rho/b$.
Thus the curvature terms relative to the vacuum, in the
unscaled horizontal basis, are

$$
\begin{aligned}
 \delta R_{\mu\nu}&=R_{\mu\nu}(g_4)+3g_{4\,\mu\nu}
     -\frac{|k|^2}{2b} f_{\mu\rho} f_\nu{}^\rho,\\
 \delta R_{mn}&=\frac{k_m k_n}{2b^2}|f|^2,\\
 \delta R_{10}&=\frac{R(g_4)+12}{b}
           -\frac{|k|^2}{2b^2}|f|^2 .
\end{aligned}
$$

The mixed equation is the Maxwell divergence times the
Killing covector. Terms in the dilaton Hessian from the new
connection vanish by $k(\Phi)=0$. The change in $|H|^2$ is
$-g_6^{yy}|f|^2/b^2$, cancelling the quadratic scalar curvature
in the dilaton equation since $R(g_4)=-12$.

For the internal part of (4) use the orthonormal frame with
$dy=|k| e^8$, $k=-|k| e_9$ and $Z=e^8 e^9$.
Contracting (2) in a sphere direction gives
$-t^2+r^2+t^2-r^2=0$ in the complex bilinear square.
In direction 8 or 9 it gives $2(t^2-r^2)$.
All off-diagonal symmetric contractions vanish.
Thus the RR quadratic term in (4) equals

$$
 \frac{k_m k_n+(dy)_m(dy)_n}{2b^2}|f|^2 ,
$$

exactly the sum of the internal Ricci change and the NS term.
The pseudoscalar coefficient vanishes by (3).
In external directions
$f_{\mu\rho}f_\nu{}^\rho+(*_4 f)_{\mu\rho}(*_4 f)_\nu{}^\rho=2T_{\mu\nu}$.
The metric and NS terms moved to the right give $|k|^2 T_{\mu\nu}/b$.
The RR term gives $(|r|^2+|t|^2)T_{\mu\nu}/(Eb)$. Their sum is

$$
 \big[-C+(2+C)\big] T_{\mu\nu}=2T_{\mu\nu}.
$$

This proves (1) is sufficient. There are no higher powers
of the curvature in the two-derivative equations in this
frame. Flux quantization on a nontrivial external bundle is
a separate condition.

Run `python subject/physics/abjm/uplift.py` with SymPy.
[All six Maxwell components](uplift.py) · [Results](uplift.log)
