# A 75-fold larger exact tube of all-finite negative scalene sources

Keep apex at 0 and independently move either outer tip of the true r=.528 right reference by Euclidean disk radius at most 7.5×10^−9. Every finite placement of every actual resulting source is strictly negative. This expands the previously certified all-placement radius 10^−10 by 75; larger 10^−7 aperture-specific results are unaffected. In |λ|>3, actual apex-normalized score <−10^−5 g_ref², where g_ref is the full axial spread at the same placement of the exact right reference. Core |λ|≤3 already has its independent wider-tube proof. No Haar computation, no mesh, and no extension of the right radial onset bracket.

## Stronger exact reference margin via the actual normalized score derivative

Use the existing exact finite .528 slope proof and reference residual chamber (.39<s<.595). Along a fixed σ branch, the apex-and-gap normalized score is directly U=N−kD, not merely a sign ratio Kcrit=N/D. In the low, central and high finite slope regions, the certified derivative bounds are N_y<0 and D_y>0, so U decreases strictly. In the upper intermediate slope band .52≤σ≤.55 the exact guards instead give N_y<−.038 and D_y/a_m>−.03. Since a_m=√B(1−σ²y)^(1/4)<1 and k≤1, U_y<−.038+.03<0 also on this band. Thus U(y)≤U(0)≤−.0235/16 throughout the residual chamber, directly from the shifted exact right dispersion Δ>.0235 at r=.528. No lower estimate on the ratio N(y)/N(0) is needed.

The three nonresidual geometry cones from the older tube proof still give margins .39/84, .67·.1/84 and .06/84, all strictly >.00058. The low s≤.39 boundary coefficient guard retains W_F<1.01 and W_M>.396. Improve the high boundary as follows. On .595≤s≤.605, σ≤(25/23)s<.658, so along each line of fixed σ the maximum of A=1+tp is at t=.681 and x<.195 there. This gives W_F<.953√(1+.681·.195)<1.0144. For s≥.605 the global p<.28 gives W_F<1.058. If S_far<0, the old W_F>.8 bound applies instead. All exact quartic-score boundary tests with these two local bands give upper <−.00058. Ties retain that strict quantitative bound by density of strict-order placements at the same finite source, since g remains nonzero. Thus reference signed score is universally <−.00058 g_ref² on |λ|>3.

## Actual shape perturbation

The proof of the older full tube already gives |S_pert−S_ref|<76000 ε g_ref² uniformly for the same exact finite placement (the scalar guards are rechecked below at the larger ε). It uses the finite Cayley slopes and actual normalized weights, not a continuity assertion at v=0. At ε=7.5×10^−9 the loss is ≤.00057 g_ref². This leaves >10^−5 g_ref² of negative margin. Core membership remains unchanged since apex is fixed and its verified tube is much wider.

The two exact standalone comparisons below were independently replayed successfully. First is the .528 derivative/boundary driver with local high-gap weight replacements and −.00058 endpoints; second checks uniform perturbation constants. The new direct residual monotonicity uses those already checked score slopes and existing `.0235` shifted generic comparator.

```python
from math import comb, factorial
def bern(P):
 n=len(P)-1
 C=[sum(P[j]*comb(j,i)*l**(j-i)*(h-l)**i for j in range(i,n+1)) for i in range(n+1)]
 return [sum(C[i]*Q(comb(j,i),comb(n,i)) for i in range(j+1)) for j in range(n+1)]
from fractions import Fraction as Q
T=lambda r:2*r/(1+r*r)
t0=T(Q('.52')); c=Q('.826'); z=Q(5,6)
assert T(Q('.528'))<c and t0*t0*9/13>Q('.681')**2
assert Q('.818')<t0
Fc=lambda T,z:-15+16*T*T+2*T*z-15*T*T*z*z+256*z*z*T/(17*T+z)
assert Q(8704,361)>30*c*c
assert Fc(c,Q('.8'))<0 and Fc(c,z)<Q('.058')
assert 16*Q('.8')/(17*c+Q('.8'))>Q('.862')
assert Q('.818')*(17*Q('.818')+Q('.8'))*(Q('.862')-Q('.78'))**2>Q('.060')
assert Q('.8')*Q('.818')*Q('.78')**4/4>Q('.060')
assert Q('.9495')**4*(1-c*c)*(1-z*z)>Q(1,16)
assert (1+c)/(1-c)<16
assert Q('.9495')**4*(1-c*c)>Q('.67')**4
assert Q('.9495')**2*(1-c)>Q('.396')**2
assert Q('.9495')**2*Q('.83')>Q('.8')**2
assert Q('.953')**2*(1+c*Q('.28'))<Q('1.058')**2
assert Q('.953')**2*(1+Q('.59')*Q('.18'))<Q('1.0144')**2
assert c*c*4/13<Q('.459')**2
tlo,thi=Q('.687'),Q('.688')
assert tlo*tlo<9*c*c/13<thi*thi
for x,S,s,y in [('.114','1.006','.39','.18'),('.139','1.009','.48','.174'),('.15','1.011','.52','.17'),('.158','1.012','.55','.169')]:
 x,S,s,y=map(Q,(x,S,s,y))
 assert S*S<1+x*x and x*(S+thi*x)/(S-thi)<s
 assert c*c*4/13<y*(S+tlo*x)**2
for s,S,rho in [('.48','1.021','2.55'),('.52','1.025','2.50'),('.55','1.028','2.51'),('.65','1.019','2.52'),('.457','1.021','2.55'),('.65','1.042','2.63')]:
 s,S,rho=map(Q,(s,S,rho))
 assert (1+c*s*(1-c/S))/(1-c)<rho*rho
assert 1-Q('.28')**2==Q('.96')**2 and Q('.96')-Q('.28')<Q('.681')
for x,S,s,w in [('.13','1.009','.424','1.01'),('.195','1.019','.658','1.0144')]:
 x,S,s,w=map(Q,(x,S,s,w))
 assert 1+x*x<S*S
 assert x*(S+Q('.681')*x)/(S-Q('.681'))>s
 assert Q('.953')**2*(1+Q('.681')*x)<w*w
assert Q('.605')*Q(25,23)<Q('.658')
R=Q(3,2)**6/700
Ps=[[-5,33,-54,33,-5],[2,-4,15,-13,-5],[-5,-13,15,-4,2]]
def pol(a,b):
 return [(-1+a-b)/2,(3-a-b)/2,(-1-a+b)/2],[(x+a*y+b*z)/48 for x,y,z in zip(*Ps)]
def diff(P):return [k*v for k,v in enumerate(P) if k]
def val(P,s):return sum(p*s**k for k,p in enumerate(P))
for a,l,h,sg in [(Q('1.01'),Q(0),Q('.39'),1),(Q('1.0144'),Q('.595'),Q('.605'),-1),(Q('1.058'),Q('.605'),Q(1),-1),(Q('.8'),Q('.595'),Q(1),-1)]:
 q,p=pol(a,Q('.396'))
 assert min(sg*x for x in bern(diff(p)))>0
 s=h if sg==1 else l
 if a!=Q('.8'):
  assert min(sg*x for x in bern(diff(q)))>0
  assert max(val(q,s),val(q,s)+val(p,s)/4+(1+a+Q('.396'))*R/16)<-Q('.00058')
 else:
  assert q[2]<0 and q[0]-q[1]**2/(4*q[2])<-Q('.008')
  assert val(p,s)<0 and -Q('.008')+(1+a+Q('.396'))*R/16<-Q('.00058')
# Two widened score strips. Sextic Bernstein bounds are unchanged.
for y,H,h,l,s0,fr,fn,spm,spM,G,Gp in [
 ('.174','1.066','.52','.456','.48','.399','1.017','.098','.162','.198','1.30'),
 ('.169','1.064','.65','.52','.55','.396','1.025','.082','.169','.192','1.284')]:
 y,H,h,l,s0,fr,fn,spm,spM,G,Gp=map(Q,(y,H,h,l,s0,fr,fn,spm,spM,G,Gp))
 Y=h*h*y; p=Q(1,3)+2*y/5+y*y/(2*(1-y))
 assert 1+y/3+y*y/(5*(1-y))<H and p/(1+y/3)<fr
 assert 1+Y/3+Y*Y/(5*(1-Y))<fn and s0*(1+s0*s0*y/3)/H>l
 assert h*(fr-h*h/(3*fn))<spM
 assert l*(1/(3*H)-h*h*(Q(1,3)+2*Y/5+Y*Y/(2*(1-Y))))>spm
 assert y*H*H<G and H*H+2*y*H*p<Gp
 E=Q('.00065')*G**3; Ep=Q('.00012'); a=Q(3,2); A=a**8/factorial(8)
 assert A/(1-a*a*G/90)<Q('.00065')
 assert 3*A/(1-Q(4,3)*a*a*G/90)<Q('.002')
 assert 16*A/(1-Q(5,4)*a*a*G/90)<Q('.011')
 assert Q('.002')*G**2*Gp+Q('.011')*G**3*spM<Ep
 if h==Q('.52'):
  assert -Q('.98')*spm+Q('.039')*Gp+2*G*Q('.00254')*Gp+G**2*Q('.004')*spM+Ep<0
  assert Q('1.02')*spM+Q('.039')*Gp+G*Q('.037')*spM+2*G*Q('.00247')*Gp+Ep<Q('.219')
  assert -Q('.044')*spM+Q('.168')-G*Q('.024')*spM-G**2*Q('.002')*spM-Ep>Q('.159')
  assert (1+l-l*l)/2-E>Q('.624') and Q(5,8)+Q('.17')*G+Q('.0145')*G**2+E<Q('.660')
  assert (1-h-h*h)/2-E>Q('.104') and (1-l-l*l)/2+Q('.039')*G+Q('.00247')*G**2+E<Q('.177')
  assert (1-y)/(1-Q('.59')/Q('1.025'))**2>Q('1.46')**4
  assert h*h/(4*(1-h*h*y))<Q('.071')
  assert Q('.159')-Q('2.50')*Q('.219')-Q('.071')*Q('.660')+Q('.77')*(Q('.624')-Q('.183')*Q('2.50')*Q('.177'))+Q('1.46')*Q('.104')/4>Q('.018')
 else:
  assert -Q('.85')*spm+Q('.039')*Gp+G*Q('.019')*spM+2*G*Q('.0024')*Gp+G**2*Q('.0043')*spM+Ep<0
  assert Q('1.15')*spM+Q('.038')*Gp+G*Q('.135')*spM+2*G*Q('.00264')*Gp+G**2*Q('.0031')*spM+Ep<Q('.252')
  assert Q('.1635')-Ep>Q('.162')
  assert (1+h-h*h)/2-E>Q('.613') and Q(5,8)+Q('.17')*G+Q('.0145')*G**2+E<Q('.660')
  assert (1-h-h*h)/2-E>-Q('.037') and (1-l-l*l)/2+Q('.038')*G+Q('.00264')*G**2+E<Q('.113')
  assert h*h/(4*(1-h*h*y))<Q('.114')
  assert Q('.162')-Q('2.52')*Q('.252')-Q('.114')*Q('.660')+Q('1.04')*(Q('.613')-Q('.088')*Q('2.52')*Q('.113'))-Q('2.52')*Q('.037')/(4*Q('.831'))>Q('.034')
# high-strip μ guard with smaller x_min
assert Q('.09')*(Q('1.004')+c*Q('.09'))/(Q('1.004')-c)<Q('.55')
assert 1+Q('.09')**2>Q('1.004')**2
t=Q('.681');S=Q('1.019');x=Q('.09');a=S/(1+x);b=1/(1+x)-Q('.126')
assert a-2*b*t<0 and (a*t-b*t*t)/(1+t*x/S)**2<1/(4*Q('1.04'))

print('PASS: all standalone .528 delta guards')
```

```python
from fractions import Fraction as Q
q=Q
r=q('.528'); c=q('.826'); eps=q(75,10**10); v=q('.303'); d=q('.533')
assert (1+c)/(1-c)<q('1.9')**4 and 1/q('.67')<q('1.9') and 1+c<q('1.9')**2
assert q('.67')+q('.396')>1+q('.06')
assert q('.06')/84>q('.00058') and q('.39')/84>q('.00058') and q('.67')*q('.1')/84>q('.00058')
s=q('.39'); R=q(3,2)**6/700
assert (-1+3*s-s*s)/2-R/16>q('.006')
assert (-1+3*q('.65')-q('.65')**2)/2<q('.264')
assert q('.0235')/16>q('.00058')
assert -q('.038')+q('.03')<0
assert 2/(1-d*d)<3 and 2/(1-d)**2<10
assert ((1+d)/(1-d))**2<11 and 2*d/(1-d*d)<q('1.5')
assert 20**2*11<67**2
assert 2*(q('.528')+eps)/(1+(q('.528')+eps)**2)<q('.83')
assert 1/(1-q('.83')**2)<q('3.22')
assert 2*(10+q('1.5')*v*v*67)<39 and 39*q('3.22')<126
assert 2*r*r/(1+r)**4>q('.31')**2
assert 2*q('.31')/(1+11*v*v)>q('.30') and 126/q('.30')==420
assert q('1.36')/(1-11*eps)<q('1.37') and q('1.36')*11/(1-11*eps)<16
assert q('2.72')**2+q('.138')<8 and q('2.7')**-2<q('.138')
assert q('2.72')**2/4<2 and q('2.72')**3/4<q('5.1') and 8+q('1.5')*q('5.1')<16
assert (1+2*q('1.37'))*24*840*(1+840*eps)+2*16*12<76000
assert q('.00058')-76000*eps==q('.00001')
print("PASS full-aperture negative scalene perturbation bounds")
```
