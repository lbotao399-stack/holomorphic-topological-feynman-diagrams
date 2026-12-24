# Complete remaining low-slope exclusion

At true right-isosceles r∈[.418,.52], every finite pointwise placement with residual order and σ≤.48 is excluded from positivity. For σ≤.39 this follows from s≤σ and the previous s≤.39 strict negativity. For .39<σ≤.48 and s>.39, the following proof gives strict decrease of Kcrit with b all the way down to b=0 at fixed σ, where the previously verified generic negative quadratic provides Kcrit(0)<k(r). Together with the already verified central and upper strips, only σ>.55 need be investigated at r=.52.

Use exact definitions and binomial bounds from 07-central-strip.md. Maximum b is at σ=.39, T=.82, z=3/√13 by the same monotonic geometric reasoning; x>.115 there by exact testing with S>1.006 and .682<t<.683. Hence y=b²<.18. On y≤.18, f(y)<1.07, f′/f<.402, f(σ²y)<1.015, G≤.207,G_y<1.32, and −.158<s_y<−.089 wherever s≥.39. As b decreases, s increases, so the entire extrapolation to b=0 remains in this score range. Exact normalized sextic checks on .39≤s≤.48 and remainder bounds give N_y<0, F_y<.210, M_y>.145, .144<F<.239, .618<M<.662.

From x≤σ(1−t/S), using S<1.069 and σ≤.48 gives x<.216, S<1.024, then x<.204 and S<1.021. Since σ≥.39, 2x²/(σ+x²)<.193. As in earlier proof this yields μ>.77, log√A derivative bounded by .172μ, 1.45<ρ<2.55. Then the positive loss D has
    D_y/a_m > .145−2.55·.210−.061·.662+.77(.618−.172·2.55·.239)+1.45·.144/4 > .0164.
Thus Kcrit is decreasing. The b→0 comparison only uses the enlarged analytic branch with t>.59; the finite shear cap need not apply along this extrapolation.

## Rational guard additions

Reuse Q, bern, chk and factorial from the central full strip note.
```python
T=Q('.82'); x=Q('.115'); S=Q('1.006'); tlo=Q('.682'); thi=Q('.683')
assert tlo*tlo<9*T*T/13<thi*thi
assert 1+x*x>S*S and x*(S+thi*x)/(S-thi)<Q('.39')
assert T*T*4/13<Q('.18')*(S+tlo*x)**2
y=Q('.18'); H=Q('1.07'); h=Q('.48'); l=Q('.39'); Y=h*h*y
assert 1+y/3+y*y/(5*(1-y))<H
p=Q(1,3)+2*y/5+y*y/(2*(1-y))
assert p/(1+y/3)<Q('.402')
assert 1+Y/3+Y*Y/(5*(1-Y))<Q('1.015')
assert h*(Q('.402')-h*h/(3*Q('1.015')))<Q('.158')
assert l*(1/(3*H)-h*h*(Q(1,3)+2*Y/5+Y*Y/(2*(1-Y))))>Q('.089')
assert y*H*H<Q('.207') and H*H+2*y*H*p<Q('1.32')
chk([-5,33,-54,33,-5],48,'0','.038','0','.1')
chk([2,-4,15,-13,-5],48,'0','.039','-.017','.013')
chk([-5,-13,15,-4,2],48,'-.17','-.165','-.057','.057')
chk([-91,909,-2565,3510,-2565,909,-91],11520,'0','.00262','-.004','.004')
chk([16,-48,300,-520,615,-363,-91],11520,'0','.00234','0','.0042')
chk([-91,-363,615,-520,300,-48,16],11520,'-.0145','0','-.0048','.0048')
G=Q('.207'); Gp=Q('1.32'); sp=Q('.158'); a=Q(3,2); c=a**8/factorial(8)
assert c/(1-a*a*G/90)<Q('.00065')
assert 3*c/(1-Q(4,3)*a*a*G/90)<Q('.002')
assert 16*c/(1-Q(5,4)*a*a*G/90)<Q('.011')
E=Q('.00065')*G**3; Ep=Q('.00013')
assert Q('.002')*G**2*Gp+Q('.011')*G**3*sp<Ep
assert -Q('1.02')*Q('.089')+Q('.038')*Gp+2*G*Q('.00262')*Gp+G**2*Q('.004')*sp+Ep<0
assert Q('.98')*sp+Q('.039')*Gp+G*Q('.017')*sp+2*G*Q('.00234')*Gp+Ep<Q('.210')
assert -Q('.11')*sp+Q('.165')-G*Q('.057')*sp-G**2*Q('.0048')*sp-Ep>Q('.145')
assert (1+l-l*l)/2-E>Q('.618') and Q(5,8)+Q('.17')*G+Q('.0145')*G**2+E<Q('.662')
assert (1-h-h*h)/2-E>Q('.144')
assert (1-l-l*l)/2+Q('.039')*G+Q('.00234')*G**2+E<Q('.239')
assert h*(1-Q('.59')/Q('1.069'))<Q('.216') and 1+Q('.216')**2<Q('1.024')**2
assert h*(1-Q('.59')/Q('1.024'))<Q('.204') and 1+Q('.204')**2<Q('1.021')**2
x=Q('.204'); S=Q('1.021')
assert 2*x*x/(l+x*x)<Q('.193') and Q('.807')/(S*S)>Q('.77')
assert x/(1+x)<Q('.172')
assert (1+Q('.82')*x)/Q('.18')<Q('2.55')**2
assert (1-y)/(1-Q('.59')/S)**2>Q('1.45')**4
assert h*h/(4*(1-h*h*y))<Q('.061')
assert Q('.618')-Q('2.55')*Q('.239')>0
assert Q('.145')-Q('2.55')*Q('.210')-Q('.061')*Q('.662')+Q('.77')*(Q('.618')-Q('.172')*Q('2.55')*Q('.239'))+Q('1.45')*Q('.144')/4>Q('.0164')
```
