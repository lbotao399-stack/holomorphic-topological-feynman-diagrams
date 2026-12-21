# All strong-wall Mellin weights and an odd-zeta hierarchy in logarithmic moments

For the exact strong physical wheel wall profile kappa(a)=lim_{b→∞} b² H(a,b)=a L(a)/(8(1+a)^6), define
    K(w)=∫_0^∞ a^w kappa(a) da,    −5/2<Re w<7/2.
Set alpha=w+1. Over the whole strip the exact meromorphic formula, with all interior poles interpreted removably, is
    K(w)=(32 pi²/1819125) {
      [U(alpha)(psi(1−alpha)−psi(1/2))+V(alpha)]/cos(pi alpha)
       + pi W(alpha)/sin(pi alpha) },
where psi is the logarithmic derivative of Gamma, and
    U(a) = 5(4a^4+120a³+539a²+231a+48)/4,
    V(a) = (2a−1)(48a^4−9296a³−156368a²−452984a−157065)/480,
    W(a) = −5 a(a+1)(2a²+138a+331)/4.
This gives the weighted physical strong-wall profile integral for every admissible Mellin weight. Its removable limits reproduce all [six independently evaluated integer moments](ht-contact-H2-wheel-physical-strong-profile-six-mellin-moments-2026-12-21.md).

## Explicit physical odd-zeta channels

Use the logarithmic moments
    M_r = ∫_0^∞ a^(−1/2) (log a)^r kappa(a) da = K^(r)(−1/2).
The absolute endpoint strip justifies every derivative. In particular
    (1091475/(4pi)) M_1 = 13167 zeta(3)+12326−2850 pi²,
    (1091475/(4pi)) M_3 = 349866 zeta(5)
                           +(182700+13167 pi²) zeta(3)
                           +9446 pi²+1104−8550 pi^4.
Thus the two physical graph-profile moments give a triangular exact representation of zeta(3) and zeta(5); at weight five the lower zeta(3) term can be eliminated using the weight-three moment. More generally, M_r contains zeta(r+2) with nonzero coefficient
    [32 pi U(1/2)/1819125] (2^(r+2)−1) r!,
and all other zeta terms have lower arguments. For odd r this produces every odd zeta in a triangular family of absolutely convergent boundary graph integrals. This is an exact representation of constants, not a proof of their irrationality or algebraic independence, and it does not imply that any odd zeta occurs in the unweighted full wheel amplitude.

## Derivation

The [exact signed ray coefficient](ht-contact-H2-wheel-complete-split-one-large-rate-surviving-shape-elementary-channel-2026-12-21.md) is L(a)=256pi/[1819125] [R+(P+J)atan(sqrt(a))−(pi/2)P], with the explicit R, P and J in the [six-moment note](ht-contact-H2-wheel-physical-strong-profile-six-mellin-moments-2026-12-21.md). The exact ray endpoint expansions give kappa(a) proportional to a^(3/2) at zero and to a^(-9/2) at infinity, with nonzero leading constants. Hence all logarithm-weighted derivatives in the open strip are absolutely integrable. Under t=a/(1+a), each angular term becomes a moment I(p,q)=∫_0^1 t^(p−1)(1−t)^(q−1) asin(sqrt t)dt with p+q=6. Start from p=alpha,q=1−alpha and use the two exact shift identities
    I(p+1,q)=[p I(p,q)+B(p+1/2,q+1/2)/2]/(p+q),
    I(p,q+1)=[q I(p,q)−B(p+1/2,q+1/2)/2]/(p+q).
They follow from integration by parts and I(p+1,q)+I(p,q+1)=I(p,q); first work where all endpoint terms vanish. The rational monomials in the ray formula are ordinary Beta shifts.

The unique angle master is elementary in digamma:
    I(alpha,1−alpha)
      = pi [psi(1−alpha)−psi(1/2)]/[2cos(pi alpha)].
For 0<alpha<1/2 put atan(sqrt a)=∫_0^1 sqrt(a)/(1+a u²)du, use the positive absolutely convergent double integral, and apply the rational partial fraction formula in a. Its a integral is pi(1−u^(1−2alpha))/[(1−u²)cos(pi alpha)]. The remaining u integral is half the standard absolutely convergent digamma difference, also immediate from the geometric series after v=u². The resulting expression extends to the strip by the identity theorem. The rational polynomial bookkeeping and known integer checks are hard asserted in the replay.

Near alpha=1/2 write alpha=1/2+epsilon. The Hurwitz digamma series, termwise differentiated on a small disc, gives
    psi(1/2−epsilon)−psi(1/2)
      = −sum_(n≥1) (2^(n+1)−1) zeta(n+1) epsilon^n.
Multiplying by sec(pi alpha)=−csc(pi epsilon) removes one power of epsilon; it follows directly that the unique top zeta argument in the r-th derivative is r+2, with coefficient displayed above. The base formula also makes clear that this zeta hierarchy comes from analytic log moments of a boundary graph profile, not by numerical fitting of isolated periods.

[Exact Mellin and log-moment bookkeeping replay](ht-contact-H2-wheel-physical-strong-profile-all-mellin-zeta-log-moments-2026-12-21-replay.py), including exact reductions at all six integer points and log moments through order three.
