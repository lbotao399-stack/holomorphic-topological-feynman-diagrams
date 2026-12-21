# Exact ratio cusp separates the full uncut DD active and mixed measures

This proves the named uncut Gaussian-width response O(R)=E(R)−2J(R) is not identically zero, without assuming its constant-profile sign. All native time cutoffs are removed. Use the actual source normalizations of DD_UNCUT_GAUSSIAN_WIDTH_IDENTIFIABILITY.md and DD_UNCUT_T_REFLECTION_NATIVE_KERNEL_OBSTRUCTION.md.

Let S=x+y, T=y−x and v=min(|T/S|,|S/T|)∈[0,1]. This is a measurable function of s=(x/y)²: initially set w=x/y; T/S=(1−w)/(1+w), and replacing w by −w reciprocates this ratio. Folding to v thus preserves enough information: if the signed s pushforward vanished, so would the signed v pushforward. We compare the corresponding densities d_E(v),d_J(v) near v=0.

## Active: a nonzero one-sided cusp coefficient

In the active chart S,T are independent centered Gaussians with exponent −h S²−T², and λ=p/(1+h), p~Gamma(4,1). For |T/S|=v<1, pair the two signs T/S=±v. The mark W=sgn(S+T)[fλ(S)−fλ(T)] then reduces on average to fλ(|S|). The unmarked ratio density before the average is 2√h/[π(h+v²)], and, under the ratio constraint, |S|² has law Z/(h+v²), Z~Gamma(1,1) independent of p. Write
  F(h,v)=E[(1+p(h+v²)/((1+h)Z))^(−1/2)].
The reciprocal ratio branch S/T=±v contributes the negative of this expression at h↔1/h, by scaled interchange of independent S,T (λ transforms by the same square scale). Hence including the exact active h law and the source normalization, the full folded density is
  d_E(v)=(5/36)(6/π)∫₀∞ [(1−h²)/(1+h)^4] [√h/(h+v²)] F(h,v) dh.
Then
  d_E(v)=d_E(0)−(5/6)v+o(v),  v↓0.
For proof, fix α∈(1/2,1). Differentiate F with respect to k=h+v² and use z(1+z)^(-3/2)≤C_α z^α and the finite moments of p^α and Z^(-α). Thus |∂_k F|≤C k^(α−1)(1+h)^(-α), so replacing F(h,v) by F(h,0) costs O(v²) after h integration against the other factors, using h^(-1/2) at zero and weight O(h^-2) at infinity. The remaining bounded multiplier b(h)=(1−h²)(1+h)^(-4)F(h,0) tends to one as h↓0. The kernel difference is −v²/[√h(h+v²)], whose integral is −π v; after h=v²u, dominated convergence of b gives the stated coefficient.

## Mixed: the folded ratio density is differentiable and even at zero

At fixed t,r in the fully reduced native mixed measure K_t(r) dr dt, set l=1−t. In units Var X=1 the real variables have independent X and ζ/(2√r), both unit normal, with S=2X+lζ, T=ζ. The joint Gaussian density for S,T is
  (8π√r)^(-1) exp[−((S−lT)²+T²/r)/8].
The Wick factor is 1−l(S−T)²/4 and λ=8pr/(1+t²r). For either signed ratio z=T/S (direct chart) or z=S/T (reciprocal chart), write the absolute value of the denominator variable as √(8Z/k(z)), Z~Gamma(1,1). The unweighted signed ratio density is 1/[π√r k(z)], where
  k_dir(z)=(1−lz)²+z²/r,   k_rec(z)=(z−l)²+1/r.
For |z|≤1/4 the signed mark, after integrating the denominator sign, is fλ(D)−fλ(zD) in the direct chart and its negative in the reciprocal chart, where D=√(8Z/k). The Wick factor is 1−l(1−z)²D²/4 in both charts. Let d_dir(z), d_rec(z) denote these conditional signed densities, with Z,p averaged.

These functions are differentiable on |z|≤1/4. A detailed bound on either derivative follows from the following product-rule bounds, where constants are absolute and the p,Z Gaussian/Gamma moments are finite. The density prefactor is 1/(π√r k); its logarithmic derivative is |k'|/k. The absolute Wick mean, and the absolute Wick moments needed after differentiating f, are bounded by a constant times 1+l/k, with universal Gamma moment factors. Its z derivative is bounded by C(l/k)(1+|k'|/k) after averaging. For the ear derivative due to changing D, use |q f'_λ(q)|≤1 and |D'/D|=|k'|/(2k); the explicit z derivative of fλ(zD) is at most D/√λ. Thus the product rule bounds the derivative absolute value by
  C (√r k)^(-1) (1+l/k) [1+|k'|/k + (1/√k) sqrt((1+t²r)/r)].
For the direct chart k≥(3/4)² and |k'|/k≤C(1+r^(-1/2)), giving derivative ≤C(r^(-1)+r^(-1/2)) on the physical domain r<1/(tl). For the reciprocal chart with t≤1/2, l≥1/2 and k≥(1/4)², |k'|/k≤C, and t²r≤1, giving the same bound. For the reciprocal chart when t≥1/2 use k≥1/r, l/k≤lr≤2, and |k'|/k≤√r. The derivative is bounded by C(√r+r). Corresponding undifferentiated bounds follow from the same product bound without its derivative factors. These estimates are uniform on |z|≤1/4.

They are integrable against the actual K_t(r). Indeed K_t(r)≤C c_t r/(1+t²r)^4 and r<1/(tl); c_t=O(t²) for t↓0 and O((1−t)^(-1/2)) for t↑1, as proved in the native-kernel note. For t≤1/2 use r<2/t and integrate the bound r^(-1)+r^(-1/2), which costs at most C c_t(t^-1+t^-3/2). For t≥1/2 replace the denominator by a constant times (1+r)^4 and all indicated powers are integrable; c_t is integrable in t. Thus the actual time-integrated d_dir(z),d_rec(z) are continuously differentiable near zero by dominated differentiation. Folding to v adds d_dir(v)+d_dir(−v)+d_rec(v)+d_rec(−v), which is even and continuously differentiable. Therefore
  d_J(v)=d_J(0)+o(v).
This conclusion uses the exact physical source envelope and no numerical bound or projective cutoff.

## Consequence

The named signed folded measure has a genuine nonzero cusp:
  d_E(v)−2d_J(v)=[d_E(0)−2d_J(0)]−(5/6)v+o(v).
It cannot vanish as a signed measure on v, regardless of the unknown constant term. Consequently the original signed s=(x/y)² pushforward is nonzero, and uniqueness of the Laplace transform proves O(R) is not identically zero. The fixed signed-annular exterior crossover construction of DD_UNCUT_GAUSSIAN_WIDTH_IDENTIFIABILITY.md now applies unconditionally to this actual named DD label: some physically realizable fixed nonnegative exterior functions with sign-changing effective exterior weight yield opposite signs at two finite Gaussian widths, with the full native conductance integrations. This does not by itself determine the sign for the original tent profiles or at constant width marker R=0.

The [Gaussian-width identifiability criterion](DD_UNCUT_GAUSSIAN_WIDTH_IDENTIFIABILITY.md) gives the signed-annular construction used in the conclusion.
