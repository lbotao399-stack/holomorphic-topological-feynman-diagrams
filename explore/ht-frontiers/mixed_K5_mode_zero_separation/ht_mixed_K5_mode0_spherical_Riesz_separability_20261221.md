# Exact shared spherical separability of the projected mode0 kernels

Canonical fixed real mixed K5 at Schwinger label 2244343341.
This theorem uses the already verified projected mode0 measures,
not the regulator or complex-deformed tube. It produces a
mathematically controlled signed separation, not a new finite
period bound. The active site weights are not assumed uniform.

## Riesz lift after the exact angular and beta projection

For a projected site let p be the planar point, |p|<1, and
R=sqrt(1-|p|²). Lift it to ξ=(p,Rω) on S^5, with
ω in S^3 carrying uniform probability. For a pair set
(A=(1+p\cdot p')/2, B=RR'/2), and
(F(A,B)=[1-A+\sqrt{(1-A)^2-B^2}]^{-1}).
The ordinary projected kernel F equals
[
 \frac1{2\pi}\int_{0}^{2\pi}
 \frac{\sin^2\theta}{1-A-B\cos\theta}\,d\theta
 =2\,\mathbb E_{\omega,\omega'}|\xi-\xi'|^{-2}.
]
The measure on the S³ relative angle is ((2/\pi)\sin²\theta)
on [0,pi]; the displayed integral is half that normalized
expectation. With (v=(1+\xi\cdot\xi')/2), (1-v=|\xi-\xi'|²/4).
The existing half pair kernel is (G(A,B)=E_T F(TA,TB)),
where T has the arcsine Beta(1/2,1/2) law. Since
(E_T(1-Tv)^{-1}=(1-v)^{-1/2}) for 0<=v<1,
[
             G(A,B)=\mathbb E_{\omega,\omega'}|\xi-\xi'|^{-1}.
]
These identities hold off exact collisions and by nonnegative
integrability where appropriate. Independent relative angles
are used only to represent each already-projected pair kernel;
no independence of actual pair distances is supposed.

Projected S^5 Haar probability is
(d\sigma(p)=(2/\pi)(1-|p|²)dp) on the unit disk.
The SO(4)-invariant subspace of L²(S^5) is isometric to
L²(d sigma). Averaging either Riesz operator over SO(4)
therefore gives its restriction to this subspace, exactly
the displayed pair kernels. Its degree-l eigenspace is the
degree-exactly-l orthogonal disk polynomials, dimension l+1:
SO(4)-invariant polynomials restricted to the sphere are
polynomials in p (powers of R² can be eliminated); ordinary
spherical harmonic splitting preserves this SO(4) invariance.
In polar disk coordinates this basis can be realized by
Jacobi radial polynomials times real planar harmonics.

## Explicit diagonal eigenvalues (short independent derivation)

For d=5, zonal Riesz kernel |xi-xi'|^-s has relative
eigenvalue ((s/2)_l/(5-s/2)_l) in degree l.
Let t=xi dot xi'. Its Haar density is proportional to
(1-t²)^a with a=3/2. The normalized degree-l zonal
polynomial is the normalized Jacobi (P_l^{(a,a)}(t)),
with (P_l^{(a,a)}(1)=(a+1)_l/l!). In the Funk--Hecke
one-variable integral, apply Jacobi Rodrigues and
integrate by parts l times. Differentiating
(2^{-s/2}(1-t)^{-s/2}) contributes (s/2)_l and
shifts the t=1 exponent by -l. The remaining beta ratio
is (2^l(a+1)_l/(2a+2-s/2)_l), canceling Rodrigues
normalization; boundary terms vanish since a+1-s/2>0.
The zero eigenvalue is
(2^{-s} B((5-s)/2,5/2)/B(5/2,5/2)) by
u=(1-t)/2. Include the factor two for F. Thus:
[
 \lambda_l(F)=\frac43\frac{(1)_l}{(4)_l}
  =\frac8{(l+1)(l+2)(l+3)},\qquad
 \lambda_l(G)=\frac{256}{105\pi}\frac{(1/2)_l}{(9/2)_l}
  =\frac{16/\pi}{(l+1/2)(l+3/2)(l+5/2)(l+7/2)}.
]
All coefficients are positive, although individual basis
functions and contractions of site multiplication matrices
can have either sign.

## Matched compact trace and explicit degree remainder

Let actual compact site data be (\rho_i=d\mu_i/d\sigma).
On a chosen cutoff with bounded ρ_i, the desired mode0 product
integral (apart from the already known scalar normalization)
is a trace of alternating site multiplication and pair operators,
e.g. (\operatorname{Tr}(M_x F M_y F M_u G)\) in an order
having G on the appropriate half-pair. Equivalently it is the
integral of the three pointwise pair kernels against the
three independent site measures. The equality follows by trace
of Hilbert--Schmidt products, or by approximation with finite
kernels in HS norm and bounded multipliers. In the above common
degree<=L basis each site matrix is a 2D integral
(M_i[a,b]=\int Y_a(p)Y_b(p)d\mu_i(p)\).
All three pair diagonal matrices are explicit. This finite
trace keeps the correlations of all shared sites without cubic
evaluation on a *spatial* product grid; the retained basis
dimension is (L+1)(L+2)/2.

Let F_L,G_L be the degree<=L operators, and let C_i bound
the actual compact ρ_i. The mode0 integral trace error is
bounded explicitly by
[
 C_xC_yC_u\left[
   2\|F-F_L\|_{HS}\|F\|_{op}\|G\|_{HS}
   +\|G-G_L\|_{HS}\|F\|_{op}\|F\|_{HS}
 \right] .
]
This is a telescoping difference with two HS factors in each
term, the other factors bounded; F_L,G_L norms do not exceed
those of F,G. Using multiplicity l+1 and the displayed
eigenvalues, explicit integral-test tails are
[
 \|F-F_L\|_{HS}\le \frac4{(L+1)^2},\qquad
 \|G-G_L\|_{HS}\le \frac{16}{\pi\sqrt3(L+1/2)^3}.
]
For F use the bound 64 sum_{l>L}(l+1)^-5. For G use
l+1<=2(l+1/2) and integral of the inverse seventh power.
Full HS norms can be enclosed by the corresponding one first
summand and these tails; operator norms are the l=0 values.
Directed site matrix errors must also be budgeted separately,
following standard finite-dimensional norm bounds.
No finite signed spectral trace is asserted to be a lower
until its absolute error is included. In particular positive
eigenvalues alone do not imply positive termwise three-site
trace with different site weights.

A genuine all-mode0 complex-free cover can then combine this
compact trace with the independently verified physical retained
and spare radial tails; the present generic C_i constants will
blow up near ideal anchors, so this is not a claimed practical
uniform grid or a .05 finite gain. It gives an exact basis and
a reportable quantitative compact error independent of a B52
spatial triple contraction.
