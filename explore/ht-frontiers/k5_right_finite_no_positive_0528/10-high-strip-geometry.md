# Endpoint high-slope closure; all right sources up to r=.52 exclude positive placements

At r=.52, for every still-admissible finite placement .55≤σ<.65, the beta-free threshold Kcrit decreases strictly with b on the entire interval to b=0. Comparison to the independently verified strict generic quadratic at b=0 forces strictly negative density in this remaining chamber. Combined with the previous slope exclusions and the strict-positive radial endpoint transfer, there is **no positive pointwise placement for any right-isosceles source r≤.52**. This is a pointwise statement, not a Haar computation. No nontrivial zeros at every individual r are ruled out unless separately covered by strict boundary or zero transfer assertions.

## Sharper geometry at the endpoint

Use x=p/u, S=√(1+x²), t=Tz, A=σ(1+x)/(σ+x²), B=xA/σ, L=SA, T=2r/(1+r²). At r=.52 and z≥3/√13 we have .681<t<.82, and .093<x<.192,S<1.019: use monotone corner comparisons in σ=x(S+tx)/(S−t), increasing in x,t and decreasing in S at fixed x,t. The extremal tests are x=.093,S=1.004,t=.82 giving σ<.55 and x=.192,S=1.019,t=.681 giving σ>.65. The latter S is an upper bound for actual S at test x=.192. Along fixed σ one can continue to b=0 keeping these bounds, since z rises to 1 and the projected order is unchanged. Maximum y=b²<.165 is certified using the enlarged endpoint T=.82, z=3/√13, σ=.55, exact x>.161; analogous to the previous maximum b proof.

Define α=A_x/A>0, E=−t_x/t>0 and J=T²/(SA)². Nonfolding and J decreasing give 0<y_x≤2J z² E; thus μ=(log√B)_y≥1/(4J z² xE). Use exact x/(σ−x)=(S/t−1)/(1+x) and 2x²/(σ+x²)<.126 to find
    J z² xE ≤ [1.019 t/1.093−(1/1.093−.126)t²]/[1+.681·.093/1.019]² < 1/(4·1.04).
The quadratic decreases for t≥.681. Also αx=x/(1+x)−2x²/(σ+x²)≤x−2x²/(.65+.192²)≤(.65+.192²)/8<.088. Therefore (log√A)_y= [αx/(1+αx)]μ<.088μ, and ρ=a_f/a_m≤sqrt[(1+.82·.192)/.18]<2.54.

## Relative signs

Normalize scores and geometric loss exactly as before: b=a_F (projected slope), y=b², G=atanh(b)², s=atanh(σb)/atanh b, N=S_apex/G, F=S_far/G, M=−S_median/G, a_m=√B(1−σ²y)^(1/4), a_f=√A(1−y)^(1/4), D=a_m(M−ρF). Permit s∈[.52,.65] along the continuation, so F may be negative; do not assume the former positive far-score guard below .595. On y≤.165, f(y)<1.062, f(σ²y)<1.025, G<.187,G_y<1.28 and −.168<s_y<−.083. The rational Bernstein and cosh guards below yield N_y<0, N>0, F_y<.250, M_y>.162, −.037<F<.113, .613<M<.660. The loss itself satisfies D/a_m>.613−2.54·.113>0. Since both geometric logarithmic derivatives are positive before y tilt, bound the adverse μ term using upper F, and bound the beneficial tilt term below even when F is negative:
    D_y/a_m > .162−2.54·.250−.114·.660+1.04(.613−.088·2.54·.113)−2.54·.037/(4·.835) > .0348.
This gives strict decrease of Kcrit=N/D. The generic strict negative quadratic then closes the endpoint. Earlier no-go covers r≤.418 and radial transfer handles the whole interval between.

## Exact rational guards

Reuse previous central full strip note definitions of Q, bern, chk and factorial. No sampled point signs are used.
```python
R=Q('.52'); T=2*R/(1+R*R)
assert Q('.681')**2<9*T*T/13 and T<Q('.82')
assert 1+Q('.093')**2>Q('1.004')**2
assert Q('.093')*(Q('1.004')+Q('.82')*Q('.093'))/(Q('1.004')-Q('.82'))<Q('.55')
assert 1+Q('.192')**2<Q('1.019')**2
assert Q('.192')*(Q('1.019')+Q('.681')*Q('.192'))/(Q('1.019')-Q('.681'))>Q('.65')
T=Q('.82'); t0=Q('.682'); t1=Q('.683'); x=Q('.161'); S=Q('1.012')
assert t0*t0<9*T*T/13<t1*t1
assert S*S<1+x*x and x*(S+t1*x)/(S-t1)<Q('.55')
assert T*T*4/13<Q('.165')*(S+t0*x)**2
x=Q('.192'); S=Q('1.019'); t=Q('.681')
assert 2*x*x/(Q('.55')+x*x)<Q('.126')
assert (Q('.65')+x*x)/8<Q('.088')
a=S/Q('1.093'); b=1/Q('1.093')-Q('.126')
assert a-2*b*t<0
U=(a*t-b*t*t)/(1+t*Q('.093')/S)**2
assert U<1/(4*Q('1.04'))
assert (1+Q('.82')*x)/Q('.18')<Q('2.54')**2
y=Q('.165'); h=Q('.65'); l=Q('.52'); H=Q('1.062'); Y=h*h*y
p=Q(1,3)+2*y/5+y*y/(2*(1-y))
assert 1+y/3+y*y/(5*(1-y))<H and p/(1+y/3)<Q('.394')
assert 1+Y/3+Y*Y/(5*(1-Y))<Q('1.025')
assert Q('.55')*(1+Q('.55')**2*y/3)/H>l
assert h*(Q('.394')-h*h/(3*Q('1.025')))<Q('.168')
assert l*(1/(3*H)-h*h*(Q(1,3)+2*Y/5+Y*Y/(2*(1-Y))))>Q('.083')
assert y*H*H<Q('.187') and H*H+2*y*H*p<Q('1.28')
assert h*h/(4*(1-h*h*y))<Q('.114')
chk([-5,33,-54,33,-5],48,'0','.039','-.019','.019')
chk([2,-4,15,-13,-5],48,'0','.038','-.135','0')
chk([-5,-13,15,-4,2],48,'-.17','-.1635','0','.076')
chk([-91,909,-2565,3510,-2565,909,-91],11520,'0','.0024','-.0043','0')
chk([16,-48,300,-520,615,-363,-91],11520,'0','.00264','-.0026','.0031')
chk([-91,-363,615,-520,300,-48,16],11520,'-.0145','0','0','.0066')
G=Q('.187'); Gp=Q('1.28'); sp=Q('.168'); a=Q(3,2); c=a**8/factorial(8)
assert c/(1-a*a*G/90)<Q('.00064')
assert 3*c/(1-Q(4,3)*a*a*G/90)<Q('.002')
assert 16*c/(1-Q(5,4)*a*a*G/90)<Q('.011')
E=Q('.00064')*G**3; Ep=Q('.00011')
assert Q('.002')*G**2*Gp+Q('.011')*G**3*sp<Ep
assert -Q('.85')*Q('.083')+Q('.039')*Gp+G*Q('.019')*sp+2*G*Q('.0024')*Gp+G**2*Q('.0043')*sp+Ep<0
assert (-1+3*l-l*l)/2-E>0
assert Q('1.15')*sp+Q('.038')*Gp+G*Q('.135')*sp+2*G*Q('.00264')*Gp+G**2*Q('.0031')*sp+Ep<Q('.250')
assert Q('.1635')-Ep>Q('.162') # M_s quadratic term, pM_s and eM_s give favorable signs
assert (1+h-h*h)/2-E>Q('.613') and Q(5,8)+Q('.17')*G+Q('.0145')*G**2+E<Q('.660')
assert (1-h-h*h)/2-E>-Q('.037')
assert (1-l-l*l)/2+Q('.038')*G+Q('.00264')*G**2+E<Q('.113')
assert Q('.613')-Q('2.54')*Q('.113')>0
assert Q('.162')-Q('2.54')*Q('.250')-Q('.114')*Q('.660')+Q('1.04')*(Q('.613')-Q('.088')*Q('2.54')*Q('.113'))-Q('2.54')*Q('.037')/(4*Q('.835'))>Q('.0348')
```
