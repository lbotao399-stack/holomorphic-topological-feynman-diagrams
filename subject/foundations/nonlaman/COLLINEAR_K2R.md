# A pure-holomorphic collinear leading family at every loop order

In the bare type (2,0) scalar position sector, extend the coupled K_{2,3} graph to K_{2,r+2} for r≥1: high vertices U,V, fixed degree-two vertices x and 0, and r internal degree-two connector vertices w_j on paths U→w_j→V. The loop number is n=r+1. Orient the two outer paths x→U→0 and x→V→0 first, then the r connector paths U→w_j→V in order, with complex-component grouped fibres U,V,w_1,...,w_r. Use a common transverse vector ν with z·ν=0, sources λ_(w_j)=α_jν, λ_U=βν, λ_V=−βν and D=[\bar z,ν]. The coefficient linear in every α_j and quadratic in β is zero for odd r. For even r=2m it is

    [∏α_j β²] A = (−1)^m D^(r+2)/R^(2r+4) × r(r+1) I_r,
    I_r = ∫_(0,1)^4 W² h^(r−1)(1−h)^3
         [ω(1−ω)(s_1−s_2)]^r/Q_0^(r+2) ds_1 ds_2 dω dh.

The proof uses [the same held inverse scales](PURE_HOL_COUPLED_K23.md): each internal connector contributes α_j D(p_1−p_2), the two outer paths contribute −β² D² d_1d_2, and crossing from grouped path fibres to component-grouped fibres gives (−1)^binom(r+2,2). There is no source exponential at this degree, since all sources are transverse to z. The r connector inverse-width measures of shape 1 combine to c^(r−1)dc/(r−1)!, and scale integration produces Γ(r+2)/(r−1)!=r(r+1), with exactly the displayed projective density. Reflection s_i→1−s_i proves the odd-r zero. The even-r integrals are positive in their real normalized variables.

### The first new loop: r=2, n=3

Use the same midpoint variables as in [the two-loop evaluation](PURE_HOL_COUPLED_K23.md): p=ωs_1+(1−ω)s_2, s_1=p+(1−p)a, s_2=p−p b, m=(1−p)a+pb, and fold by the endpoint and branch symmetries. Writing a=s,b=st in one branch sector shows
    I_2 =4∫_(0,1)^3 ds dt dL (1−L)L³ t²/(1−Ls²t)^4
             ×[s³(1−s)(1−st)J_2^0(t)+s²(1−s)^2(1−st)^2 J_3^p(t)],
    J_r^0(t)=∫_0¹ dp/(1−p+pt)^r,
    J_(r+1)^p(t)=∫_0¹ p(1−p)dp/(1−p+pt)^(r+1).
Here L=1−h, J_2^0=1/t and J_3^p=[ln t+(1−t²)/(2t)]/(1−t)^3. In the t moments of the latter, ∫t^n J_3^p dt = J_(n−1) of the two-loop Euler evaluation. For explicit reproduction expand (1−Ls²t)^−4 and integrate L to get c_j=binom(j+3,3)/[(j+4)(j+5)]. The first term is
    4Σ_(j≥0) c_j {1/[(2j+4)(2j+5)(j+2)]−1/[(2j+5)(2j+6)(j+3)]}=1/108.
The second is Σ B_n J_n, n≥1, with
    B_n=Σ_(q=0..min(2,n−1)) 8(−1)^q binom(2,q) c_(n−1−q)/
                             [(2n−q+1)(2n−q+2)(2n−q+3)].
Let D_n=n(n+1)B_n/2. Its shifted-denominator residues are

    a          3        4       1/2      3/2       2         −1/2
    c_a        2      −32/35    5/56     1/80     −6/5       1/80.

The rational term R=Σ D_n(1/n+1/(n+1))/2 now vanishes; the half-base coefficient is again 4/35. The shift contribution with the same Δ(a) as in the two-loop evaluation is
    −781/3780−(8/35)ζ(2)−(4/35)ζ(3)+(32/35)ln2.
Thus the second term is 781/3780−6ζ(3)/35. Together
    I_2=68/315−6ζ(3)/35,
    [α_1α_2β²]A = D^4/R^8 × (36ζ(3)/35−136/105).
The normalized three-loop expression is twice the normalized *two-loop longitudinal* coefficient minus 2/3. These are distinct terminal/source comparisons, not an identification of the two diagrams.

Independent numerical validation: 84³ quadrature of the displayed cube integral gives I_2=0.009806124301556788 vs exact-expression 0.009806118190410634 (approximate ζ3 finite-sum control), absolute difference 6.12e−9. The quadrature discrepancy is not used in the exact proof.

### All later nonzero collinear leading coefficients are rational

For even r≥4 the same midpoint folding gives the above cube with replacements s³→s^(r+1), s²→s^r, t²→t^r, (1−L)→(1−L)^(r−1), denominator power 4→r+2, and J_2^0,J_3^p→J_r^0,J_(r+1)^p. Both p integrals now reduce to finite polynomials after multiplication by t^r:
    t^r J_r^0(t) = (1/(r−1)) Σ_(ℓ=1..r−1) t^ℓ,
    t^r J_(r+1)^p(t) = [1/(r(r−1)(r−2))] Σ_(ℓ=1..r−2) ℓ(r−1−ℓ) t^ℓ.
These follow by direct integration of the rational p primitive; the logarithmic term is present only at r=2. The cube integrals converge absolutely: at the potentially sharp corner s,t,L→1 the numerator has order at least r+1 while denominator has order r+2, giving at worst an inverse-distance singularity in three variables. Other endpoints are harmless using the displayed polynomials. Thus monotone expansion of the denominator and finite beta manipulations are justified.

Put n=j+1 for the geometric series. After doing the h beta integral, r(r+1)I_r is the sum of rational functions in n with common numerator n(n+1)(n+2). The two A-family terms for ℓ=1,...,r−1 have weights +1/(r−1) and −1/(r−1), and shifted denominators, respectively,
    (r+1,r+2,r/2,(r+1)/2,ℓ),
    (r+1,r+2,(r+1)/2,(r+2)/2,ℓ+1).
The B-family for ℓ=1,...,r−2, q∈{0,1,2} has weight
    ℓ(r−1−ℓ) (1,−2,1)_q/[r(r−1)(r−2)]
and shifted denominators
    (r+1,r+2,(r+q−1)/2,(r+q)/2,(r+q+1)/2,ℓ+q).
These beta-series formulas retain every coefficient, not just bounds.

Write r=2m. Any log 2 comes from simple half-shift poles. In A the only half-shift is m+1/2. The two residues give a sum proportional to Σ_(ℓ=1..2m−1)[1/(ℓ−m−1/2)+1/(ℓ−m+1/2)], zero by ℓ↔2m−ℓ. In B the outer half-shifts m−1/2,m+3/2 individually vanish by symmetry of ℓ(2m−1−ℓ); at m+1/2 the q=1 contribution is odd by the same symmetry, while q=0 and q=2 cancel after ℓ↔2m−1−ℓ. Thus no log 2 survives. The only double poles are at integer shifts m,m+1. Define
    F(a)=[n(n+1)(n+2)/((n+r+1)(n+r+2))]_(n=−a).
A contributes residues +2F(m)/(r−1), +2F(m+1)/(r−1). B contributes −2F(m)/(r−1), −2F(m+1)/(r−1) because only ℓ=m−1,m can hit those poles and each relevant weight without the q sign is 1/[4(r−1)]. Hence ζ(2) cancels shift by shift. Remaining harmonic sums are rational finite differences. This proves exact rationality for every even r≥4. Signed normalized examples at r=4,6,8 are +1/60, −19/2520, +107/25200, so ζ(3) at r=2 is isolated in this particular collinear leading family.

## Replay

Run `node subject/foundations/nonlaman/check_collinear_k2r_numeric.js` for the independent three-loop cube quadrature and `node subject/foundations/nonlaman/check_collinear_k2r_exact.js` for exact rational residue checks at r=4,6,8,10,12,14,16. These are selected leading source coefficients, not a classification of all periods of these graphs.
