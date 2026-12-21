# Exact two-index coth reduction for rectangular odd bulk
Let Q=diag(a,b)>0 denote dimensionless reciprocal squares (radius already absorbed). For the previous unequal-time axial test at radius one, write D=√(ab) Σ_(m≥1,v∈Z) m² S_mv, where
S_mv=Σ_(u∈Z) (u−v)/[(a(u+1)²+δ)(au²+δ)(au²+t_-)(au²+t_+)],
δ=b(v+1)²+m², t_±=bv²+(m±1)², with the zero-numerator harmonic point omitted. There is a closed exact evaluation of the inner u sum using only real coth values, including arbitrarily thin or wide rectangular lattices. This reduces any remaining intermediate a<b sign study to two integer labels without a slow anisotropic u cutoff. It is not a proof of its sign.

## Reduction and channel grouping
Pair u and −u, put x=a u², and use
R(x)=[−2x−v(x+a+δ)]/[(x+δ)(x+t_-)(x+t_+)(x+ζ)(x+ζ̄)],
ζ=(√δ+i√a)²=δ−a+2i√(aδ).
Then the paired sum is Σ_u R(a u²) with the zero-point prescription below. Indeed the two shifted A denominators are x+a+δ±2au; their product is (x+a+δ)²−4ax=(x+ζ)(x+ζ̄), and combining the signed numerators gives exactly the numerator displayed.
For distinct poles Ω={δ,t_-,t_+,ζ,ζ̄}, define
C_ω=[2ω−v(a+δ−ω)]/Π_(η∈Ω,η≠ω)(η−ω).
Then R(x)=Σ C_ω/(x+ω). Sum each simple fraction with the standard absolutely convergent identity
Σ_(u∈Z)1/(a u²+ω)=π/(√a√ω) coth(π√(ω/a))
for the square root with positive real part. For ζ, √(ζ/a)=√(δ/a)+i, so the coth is exactly real by its iπ period; similarly for the conjugate. Thus the δ and conjugate complex poles share one REAL hyperbolic channel with coefficient
C_δ/√δ+2 Re(C_ζ/(√δ+i√a)).
Only the other two real channels at t_-,t_+ remain. The result is stable in the sense of exact identities (naive floating point can still suffer subtractions near coincident poles).
The two real pole coefficients can be written without complex arithmetic:
C_t=[(v+2)t−v(a+δ)]/[(δ−t)(t_other−t)((δ+a−t)^2+4at)].
Their individual signs do not imply the sign of their combined hyperbolic channels.

## Degenerate and harmonic cases
If δ=t_± (certain integer labels and shapes), use the continuous coalescing limit or the usual repeated-pole derivative:
Σ_u (a u²+ω)^−r = (−1)^(r−1)/(r−1)! times the (r−1)st derivative in ω of the simple coth formula. The two t_± themselves never coincide for m≥1, and ζ,ζ̄ do not collide for a,δ>0. For m=1,v=0 only, t_-=0 and the numerator becomes −2x. Cancel x first, giving
R_red(x)=−2/[(x+δ)(x+t_+)(x+ζ)(x+ζ̄)].
The physical u=0 term was omitted prior to this cancellation. Thus subtract R_red(0)=−2/[δ t_+ (a+δ)^2] from the resulting all-u sum. In particular x=0 is never assigned the analytic-continuation value in the physical series.
All interchanges are justified by the known absolute lattice bounds; after pairing at fixed v,m the rational function decays as O(u^−8). The two-dimensional m,v summation uses the original absolute majorant (or its inversion-fold improvement). This reduction can serve exact interval computation with rational enclosures for the real coth values and explicit residual m,v tails; no floating summation or positivity inference is required.