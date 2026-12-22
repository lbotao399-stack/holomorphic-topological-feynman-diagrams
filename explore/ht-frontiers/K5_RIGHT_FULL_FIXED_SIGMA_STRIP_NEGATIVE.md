# Full fixed-σ finite negative strip by monotonic beta-free profile

For actual right-isosceles sources r∈[.418,.52], **the entire residual toward-median chamber with fixed-slope parameter .48≤σ≤.52 is strictly negative**, throughout its full finite shear span. Here σ=a_M/a_F, b=a_F>0, M toward median, F away far tip, g=atanh b, s=atanh(σb)/g. This extends the prior proof only on b≤.25: exact geometry yields b<.412 for every such placement, and a strengthened derivative budget gives Kcrit_b<0 up to that entire upper bound. Comparison to negative generic quadratic at b→0 proves all finite signs, not just absence of stationary zeros. No conclusions for σ outside this strip, no finite onset uniqueness, no Haar run.

## Exact endpoint bound on b

Use slope coordinates and identities from [the beta-free angular profile](K5_RIGHT_BETA_FREE_ANGULAR_THRESHOLD_PROFILE.md). Set x=p/u, S=sqrt(1+x²), t=Tz, A=1+t x/S, B=1−t/S, and b=T sqrt(1−z²)/(SA). Here T≤.82, z≥3/sqrt13, σ∈[.48,.52], t>.59. For fixed σ, x decreases strictly with t; A increases with x on this branch, because A_x/A>0 follows 2t>S. Therefore for fixed z and σ, increasing T increases b (numerator increases, S and A decrease). For fixed T, σ, b decreases with z by earlier exact nonfolding derivative (b increases with x). At fixed T,z, x increases with σ and SA=S+tx increases, so b decreases with σ. All comparison paths remain on the same branch with t>.59. Thus largest b occurs at T=.82,z=3/sqrt13,σ=.48 in the enlarged admissible parameter rectangle. At this endpoint .682<t<.683. At test x=.141, S>1.009, and x(S+t x)/(S−t)<.48 by using S=1.009 and t=.683 on upper bound (decreasing in S and increasing in t). Hence actual x>.141 and SA>1.009+.682·.141. Therefore b²<(.82)²(4/13)/(1.009+.682·.141)²<(.412)², by exact fractions.

## Score derivative envelopes on y=b²≤.17

Use y=b², f(y)=atanh(sqrt y)/sqrt y, G=y f(y)². Exact series gives f≤1+y/3+y²/[5(1−y)]<1.064 and f′≤1/3+(2/5)y+y²/[2(1−y)]<.419. The ratio of this derivative upper to 1+y/3 increases on this interval (numerator derivative ≥.4, numerator <.419), so f′/f<.397. Also f(σ² y)<1.016, and f(σ² y)≥1+σ²y/3. Differentiate s=σ f(σ² y)/f(y). Its derivative is strictly negative and
    .457<s≤.52,  −.161<s_y<−.099,  G≤.193, 1≤G_y<1.285.
For upper |s_y| use σ[.397−σ²/(3·1.016)], increasing in σ≤.52. For lower |s_y| use s≥.457 and f′/f≥1/(3·1.064), subtracting σ² times derivative upper evaluated at σ² y≤.2704·.17. Lower s follows monotonicity in y and σ and the series numerator lower at y=.17.

Use N=S_apex/G, F=S_far/G, M=−S_median/G. Expand normalized scores q_i(s)+G p_i(s)+G² e_i(s)+E_i(s,G), keeping degree-six cosh term. Signed median polynomials use −M. The q and p terms are from earlier central slab note. Exact sixth numerator polynomials over 11520 for apex, far, signed median respectively:
    −91s⁶+909s⁵−2565s⁴+3510s³−2565s²+909s−91;
    −91s⁶−363s⁵+615s⁴−520s³+300s²−48s+16;
     16s⁶−48s⁵+300s⁴−520s³+615s²−363s−91 .
On [.453,.52] (wider than needed), Bernstein bounds give p0∈(0,.039),p0′>0; pF∈(0,.039),−.037<pF′<0; pM∈(−.17,−.168),|pM′|<.024. Sixth coefficients e0∈(0,.00254),−.004<e0′<0; eF∈(0,.00247),eF′>0; eM∈(−.0145,−.014),|eM′|<.002. Same finite binomial procedure as [the exact central-slab derivative calculation](K5_RIGHT_BETA_FREE_CENTRAL_SHEAR_MONOTONICITY.md) (the checker below gives the exact coefficient lists).

The cosh tail from degree eight and all derivatives have |E|≤.00064 G³, |E_G|≤.002 G², |E_s|≤.011 G³, hence |E_y|<.00011. The coefficient magnitude at each n≥4 is at most m^(2n)/(2n)!, m=3/2; s-derivative magnitude at most 4n times it. Sum geometric tails with maximal G=.193. Thus directly
    N′<0, F′<.217, M′>.160, .624<M<.660, .104<F<.175.
Apex normalized N>0 by earlier chamber result (also immediate for .457≤s≤.52). Details of exact budgets:
```python
from fractions import Fraction as Q
from math import comb, factorial
r=lambda a:Q(a)
T=Q('.82'); x=Q('.141'); S=Q('1.009'); tlo=Q('.682'); thi=Q('.683')
assert tlo*tlo<9*T*T/13<thi*thi
assert 1+x*x>S*S and x*(S+thi*x)/(S-thi)<Q('.48')
assert T*T*4/13 < Q('.412')**2*(S+tlo*x)**2
y=Q('.17'); H=Q('1.064');Y=Q('.52')**2*y
assert 1+y/3+y*y/(5*(1-y))<H
p=Q(1,3)+2*y/5+y*y/(2*(1-y))
assert p<Q('.419') and p/(1+y/3)<Q('.397')
assert 1+Y/3+Y*Y/(5*(1-Y))<Q('1.016')
assert Q('.48')*(1+Q('.48')**2*y/3)/H>Q('.457')
assert Q('.52')*(Q('.397')-Q('.52')**2/(3*Q('1.016')))<Q('.161')
assert Q('.457')*(1/(3*H)-Q('.52')**2*(Q(1,3)+2*Y/5+Y*Y/(2*(1-Y))))>Q('.099')
assert y*H*H<Q('.193') and H*H+2*y*H*p<Q('1.285')
l,h=Q('.453'),Q('.52')
def bern(P):
 n=len(P)-1
 C=[sum(P[j]*comb(j,i)*l**(j-i)*(h-l)**i for j in range(i,n+1)) for i in range(n+1)]
 return [sum(C[i]*Q(comb(j,i),comb(n,i)) for i in range(j+1)) for j in range(n+1)]
def chk(c,q,L,U,dL,dU):
 P=[Q(i,q) for i in c]; Z=bern(P); G=bern([i*P[i] for i in range(1,len(P))])
 assert Q(L)<min(Z)<=max(Z)<Q(U)
 assert Q(dL)<min(G)<=max(G)<Q(dU)
chk([-5,33,-54,33,-5],48,'0','.039','0','.1')
chk([2,-4,15,-13,-5],48,'0','.039','-.037','0')
chk([-5,-13,15,-4,2],48,'-.17','-.168','-.024','.024')
chk([-91,909,-2565,3510,-2565,909,-91],11520,'0','.00254','-.004','0')
chk([16,-48,300,-520,615,-363,-91],11520,'0','.00247','0','.004')
chk([-91,-363,615,-520,300,-48,16],11520,'-.0145','-.014','-.002','.002')
G=Q('.193');Gp=Q('1.285');sp=Q('.161');a=Q(3,2);c=a**8/factorial(8)
assert c/(1-a*a*G/90)<Q('.00064')
assert 3*c/(1-Q(4,3)*a*a*G/90)<Q('.002')
assert 16*c/(1-Q(5,4)*a*a*G/90)<Q('.011')
E=Q('.00064')*G**3
Ep=Q('.002')*G**2*Gp+Q('.011')*G**3*sp
assert Ep<Q('.00011')
assert -Q('.98')*Q('.099')+Q('.039')*Gp+2*G*Q('.00254')*Gp+G**2*Q('.004')*sp+Ep<0
assert Q('1.02')*sp+Q('.039')*Gp+G*Q('.037')*sp+2*G*Q('.00247')*Gp+Ep<Q('.217')
assert -Q('.043')*sp+Q('.168')-G*Q('.024')*sp-G**2*Q('.002')*sp-Ep>Q('.160')
assert (1+Q('.457')-Q('.457')**2)/2-E>Q('.624') and Q(5,8)+Q('.17')*G+Q('.0145')*G**2+E<Q('.660')
assert (1-Q('.52')-Q('.52')**2)/2-E>Q('.104')
assert (1-Q('.457')-Q('.457')**2)/2+Q('.039')*G+Q('.00247')*G**2+E<Q('.175')
assert (1-y)/(1-Q('.59')/Q('1.025'))**2>Q('1.46')**4
assert Q('.52')**2/(4*(1-Q('.52')**2*y))<Q('.071')
D=Q('.160')-Q('2.57')*Q('.217')-Q('.071')*Q('.660')+Q('.77')*(Q('.624')-Q('.183')*Q('2.57')*Q('.175'))+Q('1.46')*Q('.104')/4
assert D==Q(4206291,400000000)>0

print('PASS exact full strip coefficient and geometric bounds')
```

## Strict increasing loss magnitude, completion by b→0

Old central slab geometry bounds are independent of b: x<.223, S<1.025, μ=(log√B)_y>.77, and (log√A)_y<.183μ. For true geometric bases a_M=√B(1−σ² y)^(1/4), a_F=√A(1−y)^(1/4), their ratio ρ=a_F/a_M<2.57 as before and ρ>1.46 since x/σ≤1−.59/1.025 and (1−y)/(1−σ² y)≥.83. Define loss D_loss=a_M M−a_F F>0. Its derivative divided by a_M obeys
    D_loss′/a_M ≥ M′−ρF′−[σ²/(4(1−σ² y))]M + μ(M−.183ρF) + ρF/[4(1−y)] .
Insert exact bounds from above, crucially retaining the last positive term, obtaining >4206291/400000000. Hence D_loss increases strictly and N decreases strictly, so Kcrit=N/D_loss strictly decreases in b. At fixed σ branch continues to b→0,z→1 and preserves toward-median order; all bounds along this continuation. The normalized limits at b=0 exist by the score series, with both numerator and loss positive. Generic small-boost quadratic sign already strictly negative for r≤.52, so limiting Kcrit(0)<k(r). Therefore every finite Kcrit in whole σ strip is below k(r), giving actual strict negative density there. No monotonic sign outside .48≤σ≤.52 proved.
