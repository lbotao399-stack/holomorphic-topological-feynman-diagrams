# Strict negative upper fixed-slope strip .52≤σ≤.55

For right-isosceles sources r∈[.418,.52], every finite placement in the residual chamber with .52≤σ≤.55 is strictly negative. We use the exact normalization and series in 07-central-strip.md. Unlike the previous strip, here the loss denominator need not increase: controlling its logarithmic derivative suffices because the apex numerator is strictly decreasing by a larger relative amount. Combined, the closed slope strip extends to [.48,.55].

Use y=b², G=atanh(b)², s=atanh(σb)/atanh b, N=S_apex/G, F=S_far/G, M=−S_median/G, a_m=√B(1−σ²y)^(1/4), a_f=√A(1−y)^(1/4), ρ=a_f/a_m, D=a_m M−a_f F. The previous maximum b at σ=.48 controls since at fixed T,z, x grows with σ and b decreases (as SA=S+tx grows). Thus y<.17. The same f series gives .493<s≤.55, −.165<s_y<−.100. The same bounds on G,G_y, and remainder apply. Bernstein bounding each quartic and sextic coefficient and its derivative on [.493,.55] yields:
    0<p0<.039, p0_s>0; 0<pF<.038, −.055<pF_s<0;
    −.17<pM<−.168, |pM_s|<.026;
    0<e0<.0025, −.004<e0_s<0;
    0<eF<.00255, 0<eF_s;
    −.0145<eM<0, |eM_s|<.0021.
Here pM,eM are signed median coefficients as in the previous note. With the same eighth-order remainders, these imply N_y<−.038, 0<N<.182, F_y<.227, .073<F<.141, M_y>.158, .624<M<.660.

Refining x≤σ(1−t/S) using σ≤.55 gives x<.235,S<1.028. Using the old geometry proof, with 2x²/(σ+x²)<.1921 replacing .188, gives μ=(log√B)_y ≥ .8079/S²>.764. Also (log√A)_y<.191μ. From ρ⁴=(σ/x)²(1−y)/(1−σ²y), the same exact rational bounds give 1.45<ρ<2.575. The loss derivative bound is
    D_y/a_m > .158−2.575·.227−.080·.660+.764(.624−.191·2.575·.141)+1.45·.073/4 > −.03,
while D/a_m>.624−2.575·.141>.26. Thus (log Kcrit)_y=(log N)_y−(log D)_y<−.038/.182+.03/.26<0. Continuation to b=0 at fixed σ retains exact geometry, ordering, t bounds and score domain, as in prior note; generic negative quadratic implies Kcrit(0)<k(r). Therefore finite signs are all strict negative on this strip.

## Exact guard changes relative to previous central-strip checker

Paste after previous note's definitions of Q, comb, bern, chk, and f remainder guards (subsequent assertions there need not be modified):
```python
y=Q('.17'); H=Q('1.064'); Y=Q('.55')**2*y
assert 1+Y/3+Y*Y/(5*(1-Y))<Q('1.018')
assert Q('.52')*(1+Q('.52')**2*y/3)/H>Q('.493')
assert Q('.55')*(Q('.397')-Q('.55')**2/(3*Q('1.018')))<Q('.165')
assert Q('.493')*(1/(3*H)-Q('.55')**2*(Q(1,3)+2*Y/5+Y*Y/(2*(1-Y))))>Q('.100')
l,h=Q('.493'),Q('.55')
chk([-5,33,-54,33,-5],48,'0','.039','0','.1')
chk([2,-4,15,-13,-5],48,'0','.038','-.055','0')
chk([-5,-13,15,-4,2],48,'-.17','-.168','-.026','.026')
chk([-91,909,-2565,3510,-2565,909,-91],11520,'0','.0025','-.004','0')
chk([16,-48,300,-520,615,-363,-91],11520,'0','.00255','0','.004')
chk([-91,-363,615,-520,300,-48,16],11520,'-.0145','0','-.0021','.0021')
G=Q('.193'); Gp=Q('1.285'); sp=Q('.165')
E=Q('.00064')*G**3; Ep=Q('.00011')
assert -Q('.9')*Q('.100')+Q('.039')*Gp+2*G*Q('.0025')*Gp+G**2*Q('.004')*sp+Ep<-Q('.038')
assert (-1+3*h-h*h)/2+Q('.039')*G+Q('.0025')*G**2+E<Q('.182')
assert Q('1.05')*sp+Q('.038')*Gp+G*Q('.055')*sp+2*G*Q('.00255')*Gp+Ep<Q('.227')
assert -Q('.05')*sp+Q('.168')-G*Q('.026')*sp-G**2*Q('.0021')*sp-Ep>Q('.158')
assert Q('.624')<(1+l-l*l)/2-E
assert Q(5,8)+Q('.17')*G+Q('.0145')*G**2+E<Q('.660')
assert (1-h-h*h)/2-E>Q('.073')
assert (1-l-l*l)/2+Q('.038')*G+Q('.00255')*G**2+E<Q('.141')
assert h*(1-Q('.59')/Q('1.069'))<Q('.2465')
assert 1+Q('.2465')**2<Q('1.03')**2
assert h*(1-Q('.59')/Q('1.03'))<Q('.235')
x=Q('.235'); S=Q('1.028')
assert 1+x*x<S*S
assert 2*x*x/(Q('.52')+x*x)<Q('.1921')
assert Q('.8079')/(S*S)>Q('.764')
assert x/(1+x)<Q('.191')
assert (1+Q('.82')*x)/Q('.18')<Q('2.575')**2
assert (1-y)/(1-Q('.59')/S)**2>Q('1.45')**4
assert h*h/(4*(1-h*h*y))<Q('.080')
assert Q('.624')-Q('2.575')*Q('.141')>Q('.26')
assert Q('.158')-Q('2.575')*Q('.227')-Q('.080')*Q('.660')+Q('.764')*(Q('.624')-Q('.191')*Q('2.575')*Q('.141'))+Q('1.45')*Q('.073')/4>-Q('.03')
assert -Q('.038')/Q('.182')+Q('.03')/Q('.26')<0
```
