# A global sharp-order positive higher-mode tail for the fixed mixed K5 period

Canonical real fixed mixed K5 2244343341 only, ordinary xy/xu and half yu.
This is a bound for the complete omitted higher-mode sum of the already
proved paired physical beta/log representation. It does not assert
positivity for unpaired signed Fourier terms or arbitrary HT diagrams,
and it is not an independently recomposed endpoint.

Set z_ij=exp(−h_ij), m=z_yu², n=z_xy z_xu z_yu, so 0≤n≤sqrt(m)≤1.
The exact canonical physically paired elliptic factor is
 J(m,n)=∫_0^1 sqrt((1−w²)(1−m w²))/(1−n w²) dw .
Expanding only the geometric denominator gives coefficients
 J_k(m)=∫_0^1 w^(2k) sqrt((1−w²)(1−m w²)) dw ≥0.
This is a true lower/upper bookkeeping of an uncancelled positive
physical modal sum; it therefore also bounds the absolute tail of
this paired series. No termwise positivity of an unpaired phase
representation or generic source-labelled amplitude was used.
Use monotone convergence at n=1; the analytic factor is finite
there because m=1 necessarily.

For all w in [0,1], wherever displayed ratios are nontrivial,
 (1−n w²)^2−(1−w²)(1−n²w²)=(1−n)^2 w² ≥0.
Since m≥n², the elliptic numerator divided by the denominator is ≤1.
Hence for integer K≥0 the exact higher tail satisfies
   0≤Σ_(k>=K) n^k J_k(m)≤ n^K/(2K+1).
Equality is obtained at n=m=1 in this conditional extreme.

## Physical prefactors in the signed balanced variables

In the established true physical sign pair expansion, the variable
part has external 128sqrt(pi) and factors
 K_xy Fn_x Fn_y (4/pi) J(m,n)
 against balanced site measures μ_(9/8)(dx), μ_(9/8)(dy), μ_(5/4)(du).
Here K_xy=(pi/4)z_xy, so K_xy·4/pi=z_xy≤1 exactly.
Explicit transferred factors (legitimate positive Busemann transfers
of the physical kernel, not a new inequality on signed diagrams) are
 Fn_x = z_xu [P0(x)/P0(u)]^(3/8)[P3(u)/P3(x)]^(5/8),
 Fn_y = sqrt(z_yu)[P0(y)/P0(u)]^(3/8)[P3(u)/P3(y)]^(1/8).
The sum of absolute Poisson log exponents is respectively 1 and 1/2;
each log Poisson factor is hyperbolic 1-Lipschitz. Thus 0<Fn_i≤1,
uniformly across signed Fermi sectors and the coincidence point.
The constants here are those of the paired physical integral,
before any archive ceiling normalization, and no root or rim
convention has been substituted.

In signed Fermi variables c=cos(theta), v=sin(theta),
 P0P3=c²/4, P5=c/[2(cosh s−v)];
so P5≤(1+v)/(2c)≤1/c at all finite chart points. Therefore
 μ_d=(2/pi)(P0P3)^d P5 dA_H
has pointwise dA_H density ≤2/(pi 4^d) when d≥1/2. Its total
mass for d≥1 is independently ≤π/4^d: in signed theta,psi
variables, proved by dA_H=c^(−2) ds dtheta and
sinh s=c tan(psi), the density is
 c^(2d−2)(1+v/cosh s)/(pi 4^d).
The odd posterior integrates to zero on the full symmetric signed
theta interval, while c^(2d−2)≤1. Thus the mass bound is physical,
not inferred from a numerical archive supplier.

## Full all-shape tail, at every K≥2

Use z_xy Fn_x Fn_y≤1, n^K≤exp(−K h_xy−K h_xu), the two site
density maxima for y,u and the total mass bound for x.
The radial integral about any point in hyperbolic two-space is
 ∫ exp(−K h)dA_H=2pi∫_0^∞ exp(−K r)sinh(r)dr=2pi/(K²−1).
Apply it independently to the two non-root variables; no assumption
of independence of the three pair arguments is required. Combining
d_x+d_y+d_u=9/8+9/8+5/4=7/2 yields
   0≤ R_K ≤ 16 pi^(3/2) / [(2K+1)(K²−1)^2].
This covers all ideal anchor regions and triple coincidence in the
whole physical fixed real period. It applies to omission of indices
k≥K (i.e. keep 0 through K−1). For K=12 use π<22/7 and
sqrt(π)<16/9 to get R_12<5632/32207175 <0.000175.
That is an independent tail ceiling, not an endpoint update.

The exponent is sharp for this canonical positive sum: root x in a
fixed small compact disk; y,u each within distance 1/K of x. Then
h_xy,h_xu≤1/K, h_yu≤2/K, so n^K≥exp(−4). For
w∈[1−1/K,1−1/(2K)], w^(2K)≥1/16 for K≥2. The ratio of
the elliptic numerator and denominator is at least
(1−w²)/(1−n w²)≥1/12, because 1−w²≥1/(2K)
and 1−n w²≤4/K+2/K. The interval length is 1/(2K).
All site weights and physical transfers are strictly bounded
below on the resulting fixed compact position region. Each
ball of radius 1/K has area at least π/K². Integrating there
gives a positive lower constant times K^(−5). This is a sharp
order theorem for the positive tail, not a coefficient asymptotic.
