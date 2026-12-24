# Compact first finite-discriminant problem in the small-ratio strip

Let D be the finite real discriminant of the same corrected physical source, i.e. (b,t,ξ) with F=F_ξ=0 and real ξ. Over 1<b≤6/5, there is an **attained** earliest finite-discriminant time T*, with exact bounds
  1/25 < T* < 41/50.
In particular there is a nonempty uniform interval past .04 with no finite multiple roots. The upper bound is an actual ordinary negative-phase fold of the named older arm, not an origin crossing or an escape. This is a reduction of the globally earliest finite discriminant to a compact attained problem, not a computation of its point/time and not proof that the earliest discriminant is ordinary.

## Uniform exclusion of both escapes from the first-fold problem

On t≤41/50, the explicit moving near-one wedge excludes all b with 0<δ=1−1/b≤δ_*:=10^−15(9/91)^8. Indeed 1−q≥(1−t)/(1+t)≥9/91. This is an actual two-positive-simple-root wedge, so no finite discriminant can approach the excluded ratio b=1 in the time window. Work on the separated compact pin rectangle 1/(1−δ_*)≤b≤6/5, 1/25≤t≤41/50. All positive pin normalizations are regular there.

For completeness the exact near-left endpoint jet gives a uniform phase bound even at C=0. In the corrected angular source A write P_j=x^j f_j, a=f_0(0), and H_j(x)=f_j(x)/(sqrt(1−x)(1−qx)^(3/2)). The standalone symbolic check asserts
a=32(z−1)(1+z−2q)<0,
f_1(0)=2a, f_0′(0)=−2qa, f_1′(0)=−4qa,
f_2(0)=f_3(0)=f_2′(0)=f_3′(0)=0.
Pushing x v to the Laplace variable y, the j-th interior density term is (−1)^j ∂_y^j[y^j J_j(y)], where J_j(y)=π^−1∫_y^1 H_j(x)x^−3/2 dx. Its expansion is C_j+2H_j(0)/(π sqrt(y))−2H_j′(0)sqrt(y)/π+O(y^(3/2)). The y^−1/2 terms cancel by the two exact constant rows. Since H_0′(0)=(1−q)a/2, H_1′(0)=2H_0′(0), the actual density has expansion
ρ(y)=C_A+ρ_1 sqrt(y)+O(y^(3/2)),        ρ_1=2(1−q)a/π<0.
This holds uniformly on the separated compact pin rectangle, including its C=0 subset. The distant endpoint enters only through the regular finite-part distribution away from this left neighborhood. Hence for s→∞, the differentiated Laplace expansion gives
d/ds [s A(−s)] = −ρ_1 Γ(3/2)/(2 s^(3/2)) + O(s^(−5/2)),
uniformly there. Its strict positive sign at all sufficiently large s excludes A=A_ξ=0 on a whole far-negative ray, independently of the value/sign of C_A. This is why escape through C=0 cannot supply an unattained first finite double at negative infinity. It does not forbid a finite double at the same parameter pin from a separate reason. Differentiating the uniform expansion is justified directly by the Laplace factor; cutoff-away finite-part terms and their derivatives are exponentially suppressed up to polynomial factors on this compact set.

At the right endpoint the exact highest phase coefficient P_3(1)=8(z−1)^3(1−q)^2(1+z−2q)<0, uniformly separated from zero on this same compact domain. After division by the positive tilted angular partition and ξ³, the source converges to this endpoint value times the positive endpoint kernel. Lower-degree terms vanish and the tilted angular law concentrates at x=v=1 uniformly for separated compact pins. Thus the source is negative on a full far-positive ray uniformly, excluding any fold there too. These are compactness tail bounds, not quantitative phase cutoffs.

## What the first point must satisfy

The older physical minimum reaches b=6/5 at t_f∈(.796,.820) from its exact continuous decreasing ratio charts: the t=.796 nested face has b≥1.209 while the t=.820 chart from the right has b<1.200. At this actual ordinary double the known old-arm proof supplies F_ξξ>0 and the positive simple remaining root. In particular the bounded discriminant set is nonempty. The pin and phase exclusions above put all relevant discriminant points in a compact set; it is the closed common zero set of F,F_ξ there. The t projection has a minimum; the complete t≤.04 theorem excludes equality and t_f gives the strict upper bound. This argument supplies a nonempty uniform open interval (.04,T*) without any grid check past .04; no explicit decimal length is inferred.

An earliest point with **ordinary** phase double and interior ratio b<6/5 necessarily satisfies F_b=0. Otherwise the Jacobian of (F,F_ξ) with respect to (b,ξ) at that double has determinant F_b F_ξξ≠0 and yields the same ordinary branch at slightly smaller t, a contradiction. Thus a genuinely earlier point than the known old boundary fold must be sought among b=6/5; interior stationary-in-t-projection ordinary doubles (F=F_ξ=F_b=0); or higher phase multiplicities (F=F_ξ=F_ξξ=0). The named old branch has F_b>0 everywhere and its ratio decreases strictly, so its earliest point within the specified ratio strip is precisely its b=6/5 entry. This does not exclude an unnamed branch.

The separately certified earliest phase-origin crossing near .618385 is a simple zero and does not itself enter D. A C=0 escape is separately excluded as a way of attaining the minimum at infinite phase by the differentiated tail bound above. No claim that either event prevents a coincident finite multiple root in another phase is made.

## Global real-root exclusion on the earlier certified strip

The [small-width four-file chain](../ht-four-terminal-t040/README.md) also rules out negative finite multiple roots. With the positive endpoint exponential removed, the corrected finite-part identity gives an ordinary convergent integral for the second phase derivative, with two powers of the endpoint distance multiplying the density. Those powers both make the endpoint singularity integrable and kill the endpoint counterterms. The left and right negative weighted masses certified in the chain each exceed the entire positive mass. Use the appropriate side for the sign of the real phase; monotonic exponential weights then prove strict concavity for every real phase. The two already certified positive simple crossings exhaust the real roots. This is not an assumption that a positive-only root count extends to negative phase.
