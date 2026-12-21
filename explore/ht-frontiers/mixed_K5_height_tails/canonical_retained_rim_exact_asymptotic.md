# Actual fixed mixed K5 retained rim: sharp log and exact coefficient

Canonical real fixed mixed K5 at Schwinger label 2244343341. This is
a theorem for the original positive moving part of P+Q, NOT a
complex-deformed tube and NOT a finite-cutoff numerical estimate.
It applies to its true positive angular kernel J and, separately,
to its pure mode0. The additive analytic term is not spatially cut.

## Conventions and result

Use H² of curvature -1, common polar height R=sech(rho), ideal
angles 0,pi,pi/2 labeled 0,3,5. Write
[
 P_a(\rho,\theta)=[2(\cosh\rho-\sinh\rho\cos(\theta-\alpha_a))]^{-1}.
]
For x,y,u the original site measures dmu carry respectively powers
(3/2,1/2,1), (3/2,1,1), (1/2,2,1) of (P0,P3,P5), with common
factor (2/pi)dA. In these conventions the fixed scalar moving
integral of P+Q is (128\sqrt\pi) times the integral against the
three measures of
(e^{-h_{xy}-h_{xu}-h_{yu}/2}J(m,n)). As usual
(m=e^{-2h_{yu}}, n=e^{-h_{xy}-h_{xu}-h_{yu}}).
The mode0 version keeps J0(m). Both are bounded by 1, and both
tend to pi/4 as m,n tend to zero.

Let I_xy(epsilon) be its actual positive contribution from
min(R_x,R_y)<epsilon, with the full spare site retained. Then
[
 \boxed{ I_{xy}(\epsilon)=
 (\sqrt\pi/3)\epsilon^2\log(1/\epsilon)
 +o(\epsilon^2\log(1/\epsilon)). }
]
In particular the existing positive annular retained-rim upper
has the optimal qualitative exponent/log, though its finite
constant need not approach the exact coefficient.

## Exact domination for the two-scale limit

Use the verified Busemann transfer, here written directly in
original Poisson kernels. Replace measures by balanced powers
(9/8,9/8,1), (9/8,9/8,1), (5/4,5/4,1), retaining outside the xy
factor the exact damped ratios
[
 F_x=e^{-h_{xu}}
       [P_0(x)/P_0(u)]^{3/8}[P_3(u)/P_3(x)]^{5/8},\qquad
 F_y=e^{-h_{yu}/2}
       [P_0(y)/P_0(u)]^{3/8}[P_3(u)/P_3(y)]^{1/8}.
]
The Busemann inequality (|\log P_a(v)-\log P_a(w)|\le h(v,w))
gives 0<F_x,F_y<=1. Also for r=min(R_x,R_y),s=max(R_x,R_y), one has
(e^{-h_{xy}}\le r/s). Thus after division by r/s the remaining
factor F_x F_y J is bounded by 1 on the balanced product measures.
The balanced spare has finite mass by the explicit height
theorem. Each balanced retained site's azimuth density,
including radial area but per unit dR, has bounded total mass.
More explicitly its nonvanishing limiting pieces come only from
the 0 and 3 anchors, both of site power 9/8 and total site power 13/4.
In a fixed disjoint arc about such an anchor scale
z=(theta-alpha)/R. Then dA=dR dz/R at fixed R, and
(R P_a\to(1+z^2)^{-1}) for the chosen anchor,
while (P_b/R\to [2(1-\cos(\alpha_a-\alpha_b))]^{-1})
for the other anchors. The balanced density per unit dRdz
is uniformly bounded by a fixed multiple of
(1+z²)^(-9/8); the vanishing factor in remaining arcs or complement
is justified by the same angular-height estimates. This supplies
one uniform integrable majorant in the two rescaled angles and the
spare variable. The domination is uniform over all positive r<=s<=1
as needed for the logarithmic sector argument.

At fixed spare u, the exact transfers kill any limit in which a
retained coordinate is aimed at anchor3: near anchor3, respectively
F_x=O(R_x²), F_y=O(R_y), because P3 grows as 1/R and P0 decays as R
and e^{-h_{iu}} is O(R_i). Therefore only both retained sites aimed
at the common anchor0 survive. This argument uses their bounded
balanced foreign-angle masses and is not a priori localization
assumption in original unbalanced profiles.

## Pointwise two-scale limit and the star value

First take the order R_x=r<=R_y=s, with s decreasing to zero and
r/s decreasing to zero. At fixed rescaled angles z_x,z_y and
fixed spare u, the hyperbolic distance formula gives
[
 e^{-h_{xy}}/(r/s)\to(1+z_y^2)^{-1},\quad
 e^{-h_{xu}}/r\to P_0(u),\quad
 e^{-h_{yu}}/s\to P_0(u).
]
For example the numerator of cosh h_xy is
(1-\sqrt{1-r^2}\sqrt{1-s^2}\cos(rz_x-sz_y)\),
which is s²(1+z_y²)/2+o(s²), and the denominator is rs.
The one-site limits use cosh h_iu ~ D_u/R_i with
D_u=cosh rho_u-sinh rho_u cos(theta_u), hence e^{-h_iu}/R_i
tends to 1/(2D_u). In particular J→pi/4 and J0→pi/4.

In original site powers, the per-height/angle factors have the
rescaled leading densities
[
 \frac{r^{-1}}{2\pi}(1+z_x^2)^{-3/2},\qquad
 \frac{s^{-1/2}}{4\pi}(1+z_y^2)^{-3/2}.
]
Indeed the other anchor constants at anchor0 are 1/4 and 1/2;
combine them with the powers and common factor 2/pi.
The two damping powers to u cancel r^{-1} and s^{-1/2},
leaving P0(u)^{3/2}. Therefore the limiting integrated coefficient
after factoring off r/s, before multiplying by physical 128 sqrt(pi),
is
[
 \frac{1}{8\pi^2}\frac{\pi}{4}
 \left[\int_{\mathbb R}\frac{dz}{(1+z^2)^{3/2}}\right]
 \left[\int_{\mathbb R}\frac{dz}{(1+z^2)^{5/2}}\right]
 \int P_0(u)^{3/2}d\mu_u
 =\frac{1}{12\pi}M,
]
where the two elementary integrals are 2 and 4/3. The reverse
height order gives exactly the same coefficient (the chord
correction attaches to the coordinate of greater height; both
anchor0 powers are 3/2). The preceding balanced domination proves
this is a genuine two-variable limit of the integrated coefficient,
not only a fixed-scale formal calculation.

The spare star value is exactly M=pi/32. In the upper half-plane
z=x+iy reached by Cayley transform, the ideal anchors are
infinity,0,-1 and P0=y/2, P3=y/(2|z|²), P5=y/|z+1|².
Thus
[
 M=\frac{1}{8\pi}\int_{\mathbb R}\!dx\int_0^\infty\!
     \frac{y^3\,dy}{(x^2+y^2)^2[(x+1)^2+y^2]} .
]
Use (1/(A^2B)=2\int_0^1 t\,dt/[tA+(1-t)B]^3) (nonnegative
integrands). The shifted denominator is
((x+1-t)^2+y^2+t(1-t)). The x,y integral of
(y^3/(x^2+y^2+c)^3) is pi/(4 sqrt(c)), by first integrating
y to get 1/[4(x²+c)]. The remaining t beta integral is pi/2.
Thus the raw double integral is pi²/4, proving the value.

Finally in either ordered sector the tail is
(\int_0^\epsilon r,dr\int_r^1 F(r,s)\,ds/s), with bounded F
and limit M/(12 pi) before physical normalization.
For any fixed delta>0, s>delta or r/s>delta contributes
O_delta(epsilon²). On the other region F tends uniformly in the
two-variable sense to its constant as delta decreases. Therefore
the leading coefficient for each order is one half its limiting F.
The two orders together and physical normalization give exactly
(128\sqrt\pi\,M/(12\pi)=\sqrt\pi/3).

## Separate spare terminal behavior and what is not proved

The spare tail alone is also linear with an exact positive leading
coefficient:
[
 I_u(\epsilon)=8\pi\sqrt\pi\,\mathcal B\,\epsilon+o(\epsilon),
 \qquad
 \mathcal B=\iint e^{-h_{xy}}d\nu(x)d\nu(y),\quad
 d\nu=(2/\pi)P_0^{3/2}P_3^{3/2}P_5\,dA .
]
Indeed in the spare balanced measure only anchors 0 and 3
survive the scaled angular limit, and at anchor0 both exact
transfers give a vanishing combined factor for fixed x,y:
old/balanced u powers supply R_u^{3/2}, and the outside
dampings supply another R_u^{3/2}. At anchor3 the original u factor
per unit dRdz is (R_u^{-3/2}(1+z²)^{-2}/(2\pi)); the two
dampings tend after division by R_u^{3/2} to
P3(x)P3(y)^{1/2}. Together these shift both x,y measures to nu.
The integral in z is pi/2; together with angular pi/4 and physical
128 sqrt(pi) this gives the coefficient above. Dominated convergence
uses the same balanced F_x,F_y<=1, integrable scaled
(1+z²)^(-5/4) and finite balanced retained measures.
The positive two-site nu period is not evaluated here.

No uniform finite-epsilon asymptotic error constant is claimed,
so these leading coefficients do not replace the current certified
retained/spare numerical tail bounds.
