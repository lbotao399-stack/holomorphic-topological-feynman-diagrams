# Explicit finite nonlinear radius for same-wide-five signed K5 at either apex type

Outcome: a genuine uniform finite-noise local inverse with explicit contraction domain and same-region apex-type classification. Constants are deliberately very conservative analytic radii (not realistic experimental noise targets). No repeat of the certified point-rank calculation. Reference remains true right onset in parent notes; now using all five primary levels .001,.040,.134,.455,.999 for either type.

## Shape coordinates, certified caps and measurement normalization

Let Y_i raw, S_i(p) reduced real signed cap primitive in a fixed apex chart (remaining or accumulated convention consistent). The model is Y_i=O+G S_i, with arbitrary complex per-scan constants O and nonzero G; the real model is a special case. Any unknown *common cap-independent* source phase is included in G. There is no way to distinguish such a phase from an unknown external gain without external calibration; shape recovery is invariant to both. Use D(p)=S_4−S_0, N_i(p)=S_i−S_0 for i=1,2,3, y=N/D. For noisy readings estimate y_i as the real part of the complex affine ratio (Ỹ_i−Ỹ_0)/(Ỹ_4−Ỹ_0). At the pin R0∈(0,1)^3 because all adjacent signed increments have same sign. Alternate |D|∈(.19,.20), distinguished |D|∈(.03,.04) at pin with large margins from exact pair increments. These enclosing bounds will hold throughout our full numerical box below.

Use scaled real x coordinates and complex polydisks extending them:
* Alternate: x=(δr,δγ,e)/ρ_a, ρ_a=1/2000=.0005. This is a signed branch attached to one selected alternate vertex; opposite alternate changes e to −e without changing |e|.
* Distinguished: x=(δr/.01,δγ/.01,q/.0001) with q=e². Holomorphy in q on |q|<.0001 follows from evenness in analytic signed e on |e|<.01 (for complex q choose either sqrt, or use the even series). Negative real q is a mathematical extension used only for defining a stable fit; physical output clips q to q≥0.

On the corresponding simultaneous complex unit polydisks, every raw reduced difference N_i or D has modulus less than M_a=10¹⁴ alternate, or M_d=10¹¹ distinguished, proven analytically below. This is a bound on exact signed primitive differences, not on nuisance gain or offset. Let A be the inverse of the real center derivative D_x[N−y0D] with y0=N(0)/D(0). Existing certified raw inverse ℓ1 row upper bounds at unit reduced gain imply ||A||∞≤K=1.2·10⁶ alternate, K=9·10⁶ distinguished in scaled coordinates. Reason: perturb only the three inner raw readings while both outer anchors are held fixed; eliminating the known two linear nuisance directions gives exactly N′−y0D′. Then divide the physical inverse rows by each scale. Thus no rank reevaluation is needed.

## Explicit contraction, fitting region, raw noise and same-region type screen

Take ε,δ as follows; x boxes are max norm and δ is observed-affine-ratio max error:
    alternate: ε=10⁻²³, δ=10⁻²⁹
    distinguished: ε=2·10⁻²¹, δ=10⁻²⁷.
Assume physical true x*=x(p*) satisfies ||x*||∞≤ε/4 (q≥0 for distinguished). The theorem operates on the SAME geometry region for the type classifier and nonlinear fit. For an a priori protocol where apex type is unknown, restrict underlying physical shape to the intersection of these two explicit chart boxes; each branch certificate also holds throughout its own box. The proof even gives classifier correctness and gain denominator separation on the full boxes ||x||∞≤ε.

For any real x in full box, first derivatives of N_i,D bounded by 2M and each second partial by 8M using Cauchy radius at least 1/2 in complex scaled coordinates. Hence for G0(x)=A(N(x)−y0D(x)), G0(0)=0 and ||D G0−I||∞≤κ=144 K M ε. In detail each second entry after subtracting y0D is ≤16M, along a max-norm segment derivative variation entry ≤48Mε and row sum ≤144Mε before left preconditioning. Similarly changes of arbitrary raw cap differences have moduli ≤6Mε. Thus the known exact center |D| intervals (.19,.20) or (.03,.04) persist throughout full box (with actual center intervals .1967…,.03348…); denote bound endpoints dmin,dmax.

Let y* stand for noiseless ratio and ỹ be noisy real-ratio estimand with ||ỹ−y*||∞≤δ. Crucially A(y*−y0)=G0(x*)/D(x*) exactly. Therefore
    ||A(ỹ−y0)||∞ ≤ B=(1+κ) ε/(4 dmin)+Kδ.
Set T(x)=x−A(N(x)−ỹ D(x)). Then ||DT||∞≤L=κ+6M B across the entire ε box; ||T(0)||∞≤dmax B. The explicit rational guards give (L,dmax B/ε) <(.173,.549) alternate and <(.260,.600) distinguished, so T strictly contracts and maps full closed ε box to itself. Iteration can START at pin zero; no inaccessible true initial point is required. There is a unique fixed point ẋ in the box. Its distance to real true x* is bounded by
    ||ẋ−x*||∞ ≤ K dmax ||ỹ−y*||∞/(1−L) ≤ 2 K dmax δ < ε/2.
The corresponding inverse is Lipschitz on this region as well when comparing two y whose reconstructed x lie in the box: freeze T for the first y and use uniform |D|≤dmax to bound the difference ≤2K dmax ||y1−y2||∞. Multiply by physical scale in each coordinate; for alternate, |e| inherits its signed e bound since absolute value is 1-Lipschitz. For distinguished, clipping q to ≥0 does not increase q error and sqrt gives only the expected square-root magnitude bound. For complex noisy data the recovered real shape fits the real ratio projection, not necessarily every noisy complex datum exactly.

If per-reading raw max error is η and m=|Y_4−Y_0| is true raw total, then η≤m/4 implies ratio max error ≤8η/m (both endpoint differences err by at most 2η and noiseless |y_i|≤1 here, since signs of adjacent real increments remain fixed within full box). Measured ḿ=|Ỹ_4−Ỹ_0| instead gives ≤12η/ḿ whenever η≤ḿ/6. Thus explicit phase/gain-free operational threshold is η≤δ ḿ/12; equivalently a sufficient physical representative-bounded threshold is η≤2.375×10⁻³¹|G| alternate or 3.75×10⁻³⁰|G| distinguished. These numbers only prove a finite guaranteed nonlinear region; use exact first-order norms separately for actual experimental comparisons. Once shape is estimated, recover net G and O from the same two anchors, Ĝ=(Ỹ_4−Ỹ_0)/D(p̂), Ô=Ỹ_0−Ĝ S_0(p̂), using clipped physical output if appropriate. This recovers the net common multiplier, never its arbitrary factorization into instrumental gain versus source phase.

Same-region exact type screen H=|late|−(376/25)|early| from the directed wide proof has pin margins >.00749895 distinguished / <−.00749454 alternate, unit reduced gain. On the FULL x boxes, drift in reduced H is bounded by 6Mε(1+376/25)<10⁻⁵, so the same-patch true sign remains. Raw errors change screen by at most 2(1+376/25)η=32.08η. The explicit finite inverse raw thresholds above are vastly tighter than this classification allowance. This proves correct algorithm ordering (classify then choose branch) throughout the exact same guaranteed region, with an independent far larger type-only tolerance.

## Analytic complex polydisk envelope (no numerical integration needed)

Use the actual signed angular primitive density sin³(alpha)/8 times the signed Poisson/Fermi/spectator carrier. Only REAL alpha and azimuth theta in these bounds. Center C0=cosh leg∈(1.787,1.788), S0∈(1.48,1.49), H0=C0²∈(3.193,3.197), sqrt(H0²−1)∈(3.03,3.04), certified from r pin. Whether alternate or distinguished, original leg radii in relevant complex disks |r±e|<.552, where |C′|<5 and |S′|<6.

* Alternate rho=.0005 simultaneous: original radii deviate ≤.001, so δC≤.005, δS≤.006; original |cos(2γ)|<.00101 using sin about π/2. Thus δH<.0204 and H stays in |H|<3.218, Re H>3.172. Alternate radius sqrt((H−1)/(H+1)) differs ≤.0017 by derivative 1/(r′(H+1)²), using |r′|>.716 along that complex path; center r′<.724, so r′<.726. The other radius <.533. The alternate cos(2γ′)=(C_M H−C_F)/(S_M sqrt(H²−1)) has centered value C0/sqrt(C0²+1) within (.86,.89) and perturbation <.024: numerator variation ≤.005·3.218+1.788·.0204+.005, denominator variation ≤.006·3.062+1.49·.022 because sqrt(H²−1) moves by <.022. Positive alternate half-angle roots therefore move in total by <.036 by the square-root derivative (their moduli >.95,.207); each e^(±iγ′) modulus <1.036. Thus the two tip families' elementary angular factors have moduli >.44 and >.24 separately on every real α,θ, and all <2. Their Poisson |P|^(−5/4) is <(.44·.24)^−5 <10⁵. Each pp and inverse has modulus <3, the three score quantities each <3⁸+3⁶<10⁴.
* Distinguished rho=.01 simultaneous in original signed shape: leg perturbations ≤.02 so δC≤.10, δS≤.12, |cos(2γ)|<.021, and δH<.426; beta arguments Re C or Re H >1.68 and modulus <3.7. Both elementary angular factors have modulus >.44 since |r_i| exp(.01) <.552/(1−.01)<.56. Poisson bound .44^−10 and pp modulus <2 (ratio of upper/lower elementary factors .56 envelope); score per term <2⁸+2⁶=320.

In both cases beta amplitudes exact and nonzero: z=1/(C+sqrt(C²−1)) analytic on Re C>1.68 using positive halfplane product sqrt branch, 1/8<|z|<1/1.68, |z²|<.36. The normalized beta series differs from 1 by <.36/(1−.36), so relative beta ratios and quarter-root denominator factors give W<100; the q Fourier product radii and exp(±2iγ) are well inside 1, giving spectator multiplier K<500 by bounding its three finite numerators just as in the verified alternate proof. The physical primitive uses factor ≤1/8 and interval length <2. Hence alternate differences ≤3·100·10⁴·500·10⁵/4<10¹⁴; distinguished ≤3·100·320·500·.44^−10/4<10¹¹. All holomorphic branches are fixed by denominator factor logarithms; taking even q or analytic continuation does not change inequalities.

Short standalone exact rational guards below. All evaluated author EXIT0; no angular computation or rank repeat.
```python

from fractions import Fraction as F
v=F('.552'); assert 4*v/(1-v*v)**2<5 and 2*(1+v*v)/(1-v*v)**2<6
Clo=(1+F('.53157283004977716')**2)/(1-F('.53157283004977716')**2)
Chi=(1+F('.53157283004977719')**2)/(1-F('.53157283004977719')**2)
assert F('1.787')<Clo<Chi<F('1.788')
assert F('1.48')**2<F('1.787')**2-1 and F('1.788')**2-1<F('1.49')**2
assert F('3.193')<F('1.787')**2 and F('1.788')**2<F('3.197')
assert F('3.03')**2<F('3.193')**2-1 and F('3.197')**2-1<F('3.04')**2
assert 2*F('1.8')*F('.005')+F('.005')**2+(F('1.5')+F('.006'))**2*F('.00101')<F('.0204')
assert (F('3.172')-1)/(F('3.218')+1)>F('.716')**2
assert F('.0204')/(F('.716')*(F('3.172')+1)**2)<F('.0017')
assert (F('3.197')-1)/(F('3.197')+1)<F('.724')**2
assert F('3.218')*F('.0204')/F('3')<F('.022')
assert F('3.172')**2-1>9
Db=F('.006')*F('3.062')+F('1.49')*F('.022')
Nb=F('.005')*F('3.218')+F('1.788')*F('.0204')+F('.005')
assert (Nb+F('.89')*Db)/(F('1.48')*F('3.03')-Db)<F('.024')
assert F('.86')**2<F('1.787')**2/(1+F('1.787')**2)
assert F('1.788')**2/(1+F('1.788')**2)<F('.89')**2
assert (1+F('.86')-F('.024'))/2>F('.95')**2
assert (1-F('.89')-F('.024'))/2>F('.207')**2
assert F('.024')/(4*F('.95'))+F('.024')/(4*F('.207'))<F('.036')
assert F('.726')*F('1.036')<F('.76') and F('.533')*F('1.036')<F('.56')
assert (F('.44')*F('.24'))**(-5)<10**5
assert F('.552')/(1-F('.01'))<F('.56')
assert 2*F('1.8')*F('.10')+F('.10')**2+(F('1.5')+F('.12'))**2*F('.021')<F('.426')
assert (F('.44')**(-10))*3*100*320*500/4<10**11
assert F(1)/F('1.68')**2<F('.36')
assert F('571.86')/F('.0005')<1_200_000
assert max(F('2491.72')/F('.01'),F('703.59')/F('.01'),F('897.25')/F('.0001'))<9_000_000
for M,K,E,delta,dmin,dmax in [(10**14,1_200_000,F('1e-23'),F('1e-29'),F('.19'),F('.20')),(10**11,9_000_000,F('2e-21'),F('1e-27'),F('.03'),F('.04'))]:
 k=144*K*M*E
 B=(1+k)*E/(4*dmin)+K*delta
 L=k+6*M*B
 assert L<F(1,2)
 assert dmax*B+L*E<E
 assert 2*K*dmax*delta<E/2
 assert 6*M*E*(1+F(376,25))<F('.00001')
 print(float(k),float(L),float((dmax*B+L*E)/E),float(delta*dmin/8))

```
