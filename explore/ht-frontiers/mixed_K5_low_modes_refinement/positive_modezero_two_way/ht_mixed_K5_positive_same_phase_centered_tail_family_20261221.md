# Positive same-phase higher-tail family: scale, parity and collision channel

This defines a positive analytic family of three-site spherical
reductions with the same paired angular kernel as the canonical real
K5 2244343341. The canonical label is an actual Feynman result. The
other choices below are analytic integral models, not assertions
that a neighbouring Schwinger index respects the same pairing.
Signed source factors or negative angular coefficients are not
covered.

## Exact family and real scaling limit

Use three points x,y,u in H² with h_ij their hyperbolic distances.
Let m=exp(−2h_yu), n=exp(−h_xy−h_xu−h_yu), and take the positive
angular tail, with fixed real ν>−1,

    T_(K,ν)(m,n) =
       n^K ∫₀¹ w^(2K+ν) sqrt[(1−w²)(1−m w²)]/(1−n w²) dw.

This is the tail of the honest nonnegative series with coefficients
∫ w^(2k+ν) sqrt[(1−w²)(1−m w²)] dw. It is not a convention for an
unpaired phase term. Multiply this by the fixed weight

    N W_x(x) W_y(y) W_u(u)
      exp[−α h_xy−β h_xu−γ h_yu] Q_x(x,u) Q_y(y,u)

and integrate the complete three-site domain. N>0 is the chosen
normalization, α,β,γ are fixed real exponents, and each Q_i can be
a finite product of actual Poisson ratios P_j(i)/P_j(u) raised to
fixed real powers. They equal one at coincidence. Assume W_u∈L¹,
W_x,W_y are bounded, and all weights are nonnegative and continuous
on H². To get a strictly positive scaling coefficient require
∫ W_x W_y W_u dA>0. More general continuous Q can be used for the
leading term if it is one at coincidence and uniformly bounded by
a fixed exponential of h_xu+h_yu. The canonical parameters here are
ν=0, (α,β,γ)=(1,1,1/2), N=128sqrt(π), with its known Poisson ratios.

Use the same exact normal-coordinate derivation at root u as in
the canonical proof: x=exp_u(X/K), y=exp_u(Y/K), w=exp(−a/K).
Two tangent-area Jacobians give K^-4; dw gives K^-1.
The bounded square-root quotient tends to
sqrt[a(a+|Y|)] / [a+(|X|+|Y|+|X−Y|)/2].
The same quotient is at most one globally because m≥n².
For sufficiently large K, fixed exponent growth and Poisson
log-Lipschitz estimates are absorbed by
exp[−(|X|+|Y|)/2−a] times an integrable root carrier and constants.
This justifies the same limit also in the ideal sectors and across
coincidences; no finite interval is silently extrapolated.
N, the limiting collision-site product, and the universal Euclidean
channel are the only factors that remain. The exact canonical
Euclidean evaluation gave C_E=π²/10, independent of the three
site profiles and edge exponents in this positive model. Therefore

    lim K^5 R_K = (N π²/10) ∫ W_x(u) W_y(u) W_u(u) dA_u.

The K^-5 power comes specifically from 4 relative dimensions,
the single w endpoint, a nonzero limiting optical ratio, and
nonzero collision mass. If the latter vanishes, this theorem only
gives o(K^-5); it does not force a positive leading coefficient.
Extra factors vanishing at w=1 or signed phase cancellation
could also invalidate the positive leading coefficient and are
not covered by the stated family.

## When shifted parity is robust in the exact phase

For this paragraph take finite Poisson-power site profiles, locally
bounded and integrable as above, so the exact site ratios are analytic
on normal coordinates with a uniform coefficient bound. Normal
distance ratio, Jacobians and the separated sinhc quotient are even
in ε at the origin (including uniform control across D=0).
The actual site comparison can be made even by the exact simultaneous
normal inversion about u. Thus any explicit *odd* phase must be
tracked separately; positive measure alone does not make an even
expansion automatic.

Let κ=K+c, ε=1/κ, x=exp_u(εX), y=exp_u(εY), w=exp(−εa).
Set A=|X|, B=|Y|, D_ε=h_xy/ε, L_ε=A+B+D_ε.
Write the exact angular ratio via sinhc as in the canonical proof.
The remaining phase after combining the w Jacobian, the extra w^ν,
and the fixed edge factors is

    exp[−(2a+L_ε)] ·
    exp{−ε[(ν+1−2c)a
              +(β−1/2−c)A + (γ−c)B + (α−1/2−c)D_ε]}.

Consequently the exact reduced family is robustly even at this
centering if

    c=(ν+1)/2,       α=β=(ν+2)/2,       γ=(ν+1)/2.

These conditions are also necessary for disappearance of the odd
phase pointwise on an open positive triangle support: a varies
independently, and A,B,D range over the interior of the usual
triangle inequalities. This is a structural necessity, not a
claim excluding accidental integrated cancellations in other
families. In the matching case the uniform complex local-disk
and real exponential domination proof from the canonical problem
works word for word, with constants depending on the fixed powers,
so each finite asymptotic order in κ^-1 contains only even
corrections after the leading κ^-5. It does not imply a convergent
infinite Taylor series.

For a concrete parity obstruction, set ν=0 and change just α
from 1 to 2 while keeping β=1, γ=1/2 and strictly positive
balanced profiles. With κ=K+1/2 the residual phase is
exp(−ε D_ε). The exact even factors contribute no linear term;
the additional centered odd coefficient equals the negative of
the leading positive Euclidean kernel integral weighted by D.
This is finite and strictly nonzero on a positive subset. Thus
unchanged positivity and the same K^-5 power do not enforce the
centered even law.

## Balanced collision star and an independently checked example

Let W_d=(2/π)(P0 P3)^d P5, using the canonical two opposing anchors
and third perpendicular anchor. For d>1/2, such a profile is
bounded because P0P3=c_theta²/4 and P5≤1/c_theta, and its total
mass is finite by the signed Fermi density
c_theta^(2d−2)(1+sinθ/cosh s)/(π4^d) dθ dψ.
At the ideal endpoint the exponent 2d−2>−1 is exactly sufficient.
Set Dtot=d_x+d_y+d_u and p=2Dtot−4>−1. The collision star is

    M(Dtot) = [Dtot/(2Dtot−2)] ·
              B(1/2,Dtot−3/2)/(π² 4^Dtot).

Derivation with no gamma library: multiplying three Fermi weights,
changing from s to ψ, and pairing θ→−θ gives density

    c_theta^p [cos^4ψ (1+3 sin²θ)
                  + c_theta² cos²ψ sin²ψ] / (π³4^Dtot).

Thus the ψ integral supplies [ (3/8)(4A_p−3A_(p+2))
+ (1/8) A_(p+2)]/(π²4^Dtot), where
A_p=∫_(−π/2)^(π/2) cos^p θ dθ=B(1/2,(p+1)/2).
Use A_(p+2)/A_p=(p+1)/(p+2) to obtain the formula.
It independently agrees with the standard positive three-anchor
star integral with Poisson exponents (Dtot,Dtot,3).

Take the explicit noncanonical analytic choice d_x=d_y=d_u=1,
Q_x=Q_y=1, ν=0, matching edges (1,1,1/2), and choose the same
normalization N=128sqrt(π) for comparison. The Fermi calculation
gives M(3)=3/(512π), and the independent gamma star at actual
exponents (3,3,3) gives the same exact value. Therefore

    lim K^5 R_K = 3π^(3/2)/40,

and the κ=K+1/2 even asymptotic applies. With d=(9/8,9/8,5/4),
the same formula instead gives M(7/2)=7/(960π²)
and the canonical coefficient 7sqrt(π)/75.
No noncanonical Feynman index or modified fixed endpoint is claimed.
