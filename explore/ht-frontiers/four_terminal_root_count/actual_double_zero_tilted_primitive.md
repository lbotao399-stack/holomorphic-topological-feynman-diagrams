# Exact division by an actual phase double zero: a tilted double primitive

For the original separated four-terminal source at a pin belonging to the joined older minimum component, use G(ξ)=e^(−ξ)F(ξ) and let ξ0 be its certified actual double minimum. Write the exact canonical curvature representation
G''(ξ)=∫_0^1 (1-u)^2 ρ(u)e^{−(1-u)ξ}du.
The common pin normalization is positive; fix it consistently. Then at every real δ, including δ=0 by removability,
G(ξ0+δ)/δ² = e^(−ξ0) ∫_0^1 e^(−δ w) T(1−w)dw,
where s=−ξ0,
T(r)=∫_0^r (r−u)ρ(u)e^(−s u)du,
T'(r)=∫_0^r ρ(u)e^(−s u)du.
This is the literal finite-source division, not a fitted two-root diagram. Taylor's exact integral remainder with G=G'=0 gives ∫_0^1(1−v)G''(ξ0+vδ)dv. Substituting w=v(1−u) in that integral produces the triangular kernel (1−u−w) and hence the formula. Fubini follows from the integrability of (1−u)^2ρ and the finite real exponential. This identity also shows directly that T(1−w) is integrable at w=0 even though ρ was only a generalized density globally.

At these pins C=ρ(0)>0, so T initially positive and T' initially positive. At the right, the exact Z(1)>0 implies ρ(u)~−c(1−u)^−5/2 (positive c), hence T(r)~−(4/3)c e^(−s)(1−r)^−1/2 and T'<0 eventual. If the tilted double primitive T has just one sign change +→−, then G has exactly one additional real root and it is simple. To see this without invoking a general theorem, put w*=1−r* at the sign-change point. The derivative of e^(δ w*)G(ξ0+δ)/δ² is a strictly negative integral: (w−w*)T(1−w)>0 on both sides of w*. Therefore the quotient has at most one simple real zero; at δ=0 it is strict positive, and the physical right tail is negative. No second phase multiple root can occur at such a pin.

A practical sufficient criterion: find r_b where ρ is strictly decreasing on [0,r_b], ρ(r_b)<0, and T'(r_b)<0 with
T'(r_b)+(1/s)∫_(r_b)^1 e^(−s u) max(ρ'(u),0)du <0.
Indeed ρ then crosses once before r_b; T' starts increasing, then strictly decreases to a negative value. Beyond r_b any positive density is bounded by the accumulated positive derivative rise, giving the displayed sufficient upper bound after integrating the exponential. Thus T' crosses once, T crosses once, and the source has exactly the ordinary double min and one simple root. This criterion does not follow just from one or three density changes: it requires actual evaluated bounds on the tilted mass. No whole-arc claim is made here.

For a stable exact anchor at r_b, use the normalized left derivative ρ'(u)=−A(u)/(π√u), a polynomial over explicit quadratic radicals (from the localized single-integral proof). Then
T'(r)=C(1−e^(−s r))/s−(2√r/π)∫_0^1 A(r v²)(e^(−s r v²)−e^(−s r))/s dv,
and a similar exact expression for T(r) replaces (e^(−s u)−e^(−s r))/s by (r−u)e^(−s u)/s−(e^(−s u)−e^(−s r))/s². Thus rational Bernstein and interval exponential estimates can certify the criterion without endpoint cancellation from separate A/B density terms.
