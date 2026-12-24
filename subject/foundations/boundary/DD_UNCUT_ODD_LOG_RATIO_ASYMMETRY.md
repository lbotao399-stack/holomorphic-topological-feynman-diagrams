# Exact odd logarithmic asymmetry of the full named DD ratio density

Use the actual source-normalized uncut named compensated DD law. Write u=log|x1/x0| and g(u) for its signed density, in the fixed orientation of the local-height theorem. Then, with the same notation as DD_UNCUT_NONNEGATIVE_EXPLICIT_LOCAL_RADIUS.md,
  g(u)−g(−u)=(25/384)u log(1/|u|)+O(u).
Thus the outer side |x1|>|x0| has strictly larger signed density than the reciprocal inner side in a punctured neighborhood of equal ratio. Combined with the known even cusp, the outer density is above its common height g(0) and the inner density below it, for sufficiently small u>0. This is a new directional diagnostic, not an extrapolation of the local positive height to far ratios or the constant-profile integral.

## Exact origin and coefficient

Put z=T/S and let A_E(z), A_J(z) denote the sums of the two signed direct and reciprocal ratio-chart densities (before even folding). The physical log-density is
  g(u)=(1/2)sech²(u/2)[A_E(z)−2A_J(z)], z=−tanh(u/2).
The active S,T are independent with precisions h,1, and λ=p/(1+h), p~Gamma(4,1). In the direct branch the sign-averaged ear at ratio z is fλ(D)−fλ(zD), where D²=Z/(h+z²), Z~Gamma(1,1). The reciprocal branch has the opposite sign and swaps h↔1/h; this leaves exactly the factor b(h)=(1−h²)/(1+h)^4 when integrating over original h. Consequently the odd part (the difference from the reflected z divided by two) is exactly
  A_E^odd(z)=−(5/(12π)) z ∫₀∞ b(h) √[h(1+h)]/(h+z²)^(3/2)
                  H(z²(1+h)/(h+z²)) dh,
  H(ν)=E[√(Z/p) (1+ν Z/p)^(-1/2)].
Here H(0)=E√Z E p^(-1/2)=5π/32, and |H(ν)−H(0)|≤(ν/2)E[(Z/p)^(3/2)] with a finite Gamma moment.

The h integral equals 2H(0) log(1/|z|)+O(1). To verify this, the interval (0,z²) has uniformly bounded integral by the prefactor √h/|z|³ and H bounded; the large h interval (1,∞) has an integrable bound from b(h)=O(h^(-2)). On z²≤h≤1 the remaining kernel equals h^(-1)[1+O(h+z²/h)], since b(h)√(1+h)=1+O(h) and (1+z²/h)^(-3/2)=1+O(z²/h). There H−H(0)=O(z²/h), whose weighted integral is bounded. This gives A_E^odd(z)=−(25/192) z log(1/|z|)+O(z). The mixed chart sum is continuously differentiable across z=0 by the previously established exact native kernel derivative bounds, so its odd part is O(z), with no logarithm. Applying the exact log-coordinate Jacobian yields the claimed g difference. The logarithmic sign therefore cannot be canceled by the full mixed contribution.

## A measured comparison of two nonnegative physical profiles

Choose an interior exterior radius a>0, a fixed nonnegative unit-mass effective exterior annulus even in z0=log(|x0|/a), with density ε^(-1)ρ(z0/ε) for nonnegative even smooth ρ supported in [−1/4,1/4]. Let ψ be nonzero nonnegative even smooth with the same support. Compare the two separate nonnegative even-in-physical-coordinate old-terminal profiles
  ψ(log(|x1|/a)/ε−d) and ψ(log(|x1|/a)/ε+d), with d=2.
They are respectively on the outer and inner sides of the exterior radius, and the same nonnegative exterior is used for both; each resolves the actual label with no conductance cutoff. Let their physical responses in the common orientation be K_out and K_in. By the evenness of ρ and ψ their difference probes exactly g(u)−g(−u). Put u=ε(d+b−w) with b,w in the indicated supports. Then
  K_out−K_in=(25/384)d ε² log(1/ε)∫ψ(b)db+O(ε²)>0
for sufficiently small ε. The first moments of ρ,ψ vanish and ρ has mass one, giving the exact displayed coefficient. This isolates a directional contrast between two actual nonnegative markers; it does not impose a signed exterior profile. If uniformly bounded rather than unit-normalized exterior densities are desired, multiply exterior mass by ε, and the difference has the same sign at order ε³ log(1/ε).
