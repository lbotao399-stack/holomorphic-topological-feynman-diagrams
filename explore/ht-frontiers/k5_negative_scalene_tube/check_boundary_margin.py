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
assert Q('.953')**2*(1+c*Q('.28'))<Q('1.06')**2
assert Q('.953')**2*(1+Q('.59')*Q('.18'))<Q('1.02')**2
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
for x,S,s,w in [('.13','1.009','.424','1.01'),('.195','1.019','.653','1.02')]:
 x,S,s,w=map(Q,(x,S,s,w))
 assert 1+x*x<S*S
 assert x*(S+Q('.681')*x)/(S-Q('.681'))>s
 assert Q('.953')**2*(1+Q('.681')*x)<w*w
assert Q('.60')*Q(25,23)<Q('.653')
R=Q(3,2)**6/700
Ps=[[-5,33,-54,33,-5],[2,-4,15,-13,-5],[-5,-13,15,-4,2]]
def pol(a,b):
 return [(-1+a-b)/2,(3-a-b)/2,(-1-a+b)/2],[(x+a*y+b*z)/48 for x,y,z in zip(*Ps)]
def diff(P):return [k*v for k,v in enumerate(P) if k]
def val(P,s):return sum(p*s**k for k,p in enumerate(P))
for a,l,h,sg in [(Q('1.01'),Q(0),Q('.39'),1),(Q('1.02'),Q('.595'),Q('.6'),-1),(Q('1.06'),Q('.6'),Q(1),-1),(Q('.8'),Q('.595'),Q(1),-1)]:
 q,p=pol(a,Q('.396'))
 assert min(sg*x for x in bern(diff(p)))>0
 s=h if sg==1 else l
 if a!=Q('.8'):
  assert min(sg*x for x in bern(diff(q)))>0
  assert max(val(q,s), val(q,s)+val(p,s)/4+(1+a+Q('.396'))*R/16)<-Q('.0002')
 else:
  assert q[2]<0 and q[0]-q[1]**2/(4*q[2])<-Q('.008')
  assert val(p,s)<0 and -Q('.008')+(1+a+Q('.396'))*R/16<-Q('.0002')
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
