from math import comb, factorial
def bern(P):
 n=len(P)-1
 C=[sum(P[j]*comb(j,i)*l**(j-i)*(h-l)**i for j in range(i,n+1)) for i in range(n+1)]
 return [sum(C[i]*Q(comb(j,i),comb(n,i)) for i in range(j+1)) for j in range(n+1)]
from fractions import Fraction as Q
T=lambda r:2*r/(1+r*r)
t0=T(Q('.52')); c=Q('.829'); z=Q(5,6)
assert T(Q('.5316'))<c and t0*t0*9/13>Q('.681')**2
assert Q('.818')<t0
Ft=lambda T,z:-15+16*T*T+4*T*z+z*z*((16-Q('1.732'))**2/17-15*T*T)
assert Q('1.732')**2<3
assert (16-Q('1.732'))**2/17-15*c*c>0
assert Ft(c,z)<0 and -15+16*c*c+2*c*z<0
assert Q('.9495')**4*(1-c*c)*(1-z*z)>Q(1,16)
assert (1+c)/(1-c)<16
assert Q('.9495')**4*(1-c*c)>Q('.67')**4
assert Q('.9495')**2*(1-c)>Q('.392')**2
assert Q('.9495')**2*Q('.83')>Q('.8')**2
assert Q('.953')**2*(1+c*Q('.28'))<Q('1.058')**2
assert Q('.953')**2*(1+Q('.59')*Q('.18'))<Q('1.02')**2
assert c*c*4/13<Q('.46')**2
tlo,thi=Q('.6897'),Q('.6898')
assert tlo*tlo<9*c*c/13<thi*thi
for x,S,s,y in [('.113','1.006','.39','.18'),('.138','1.009','.48','.174'),('.149','1.011','.52','.172'),('.157','1.012','.55','.169')]:
 x,S,s,y=map(Q,(x,S,s,y))
 assert S*S<1+x*x and x*(S+thi*x)/(S-thi)<s
 assert c*c*4/13<y*(S+tlo*x)**2
for s,S,rho in [('.48','1.021','2.55'),('.52','1.025','2.52'),('.55','1.028','2.53'),('.65','1.019','2.54'),('.457','1.021','2.55'),('.65','1.042','2.63')]:
 s,S,rho=map(Q,(s,S,rho))
 assert (1+c*s*(1-c/S))/(1-c)<rho*rho
assert 1-Q('.28')**2==Q('.96')**2 and Q('.96')-Q('.28')<Q('.681')
for x,S,s,w in [('.13','1.009','.424','1.0'),('.195','1.019','.658','1.0144')]:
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
x=Q('.095');S=Q('1.0045')
assert S*S<1+x*x and x*(S+c*x)/(S-c)<Q('.595')
assert Q('.9495')**2*(1-c/S)>Q('.396')**2
for a,l,h,sg in [(Q('1.0'),Q(0),Q('.39'),1),(Q('1.0144'),Q('.595'),Q('.605'),-1),(Q('1.058'),Q('.605'),Q(1),-1),(Q('.8'),Q('.595'),Q(1),-1)]:
 m=Q('.392') if sg==1 else Q('.396')
 q,p=pol(a,m)
 assert min(sg*x for x in bern(diff(p)))>0
 s=h if sg==1 else l
 if a!=Q('.8'):
  assert min(sg*x for x in bern(diff(q)))>0
  assert val(q,s)<0 and val(q,s)+val(p,s)/4+(1+a+m)*R/16<-Q('.00058')
 else:
  assert q[2]<0 and q[0]-q[1]**2/(4*q[2])<-Q('.008')
  assert val(p,s)<0 and -Q('.008')+(1+a+m)*R/16<-Q('.00058')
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
  assert Q('.159')-Q('2.52')*Q('.219')-Q('.071')*Q('.660')+Q('.77')*(Q('.624')-Q('.183')*Q('2.52')*Q('.177'))+Q('1.46')*Q('.104')/4>Q('.012')
 else:
  assert -Q('.85')*spm+Q('.039')*Gp+G*Q('.019')*spM+2*G*Q('.0024')*Gp+G**2*Q('.0043')*spM+Ep<0
  assert Q('1.15')*spM+Q('.038')*Gp+G*Q('.135')*spM+2*G*Q('.00264')*Gp+G**2*Q('.0031')*spM+Ep<Q('.252')
  assert Q('.1635')-Ep>Q('.162')
  assert (1+h-h*h)/2-E>Q('.613') and Q(5,8)+Q('.17')*G+Q('.0145')*G**2+E<Q('.660')
  assert (1-h-h*h)/2-E>-Q('.037') and (1-l-l*l)/2+Q('.038')*G+Q('.00264')*G**2+E<Q('.113')
  assert h*h/(4*(1-h*h*y))<Q('.114')
  assert Q('.162')-Q('2.54')*Q('.252')-Q('.114')*Q('.660')+Q('1.03')*(Q('.613')-Q('.088')*Q('2.54')*Q('.113'))-Q('2.54')*Q('.037')/(4*Q('.831'))>Q('.02')
# high-strip μ guard with smaller x_min
assert Q('.088')*(Q('1.0038')+c*Q('.088'))/(Q('1.0038')-c)<Q('.55')
assert 1+Q('.088')**2>Q('1.0038')**2
t=Q('.681');S=Q('1.019');x=Q('.088');a=S/(1+x);b=1/(1+x)-Q('.126')
assert a-2*b*t<0 and (a*t-b*t*t)/(1+t*x/S)**2<1/(4*Q('1.03'))

print('PASS: all standalone .5316 aperture guards (no generic sign asserted)')

# Upper sigma .52-.55: expanded y, inherited score Bernstein polynomials.
y=Q('.172'); H=Q('1.065'); l=Q('.493'); h=Q('.55'); Y=h*h*y
p=Q(1,3)+2*y/5+y*y/(2*(1-y))
assert 1+y/3+y*y/(5*(1-y))<H and p/(1+y/3)<Q('.398')
assert 1+Y/3+Y*Y/(5*(1-Y))<Q('1.018')
assert Q('.52')*(1+Q('.52')**2*y/3)/H>l
assert h*(Q('.398')-h*h/(3*Q('1.018')))<Q('.165')
assert l*(1/(3*H)-h*h*(Q(1,3)+2*Y/5+Y*Y/(2*(1-Y))))>Q('.100')
G=Q('.196'); Gp=Q('1.29'); sp=Q('.165'); Ep=Q('.00012'); E=Q('.00065')*G**3
assert y*H*H<G and H*H+2*y*H*p<Gp
assert -Q('.9')*Q('.100')+Q('.039')*Gp+2*G*Q('.0025')*Gp+G**2*Q('.004')*sp+Ep<-Q('.038')
assert Q('1.05')*sp+Q('.038')*Gp+G*Q('.055')*sp+2*G*Q('.00255')*Gp+Ep<Q('.229')
assert -Q('.05')*sp+Q('.168')-G*Q('.026')*sp-G**2*Q('.0021')*sp-Ep>Q('.158')
assert Q('.624')<(1+l-l*l)/2-E
assert Q(5,8)+Q('.17')*G+Q('.0145')*G**2+E<Q('.660')
assert (1-h-h*h)/2-E>Q('.073')
assert (1-l-l*l)/2+Q('.038')*G+Q('.00255')*G**2+E<Q('.141')
assert h*h/(4*(1-h*h*y))<Q('.080')
assert Q('.624')-Q('2.53')*Q('.141')>Q('.26')
assert Q('.158')-Q('2.53')*Q('.229')-Q('.080')*Q('.660')+Q('.764')*(Q('.624')-Q('.191')*Q('2.53')*Q('.141'))+Q('1.45')*Q('.073')/4>-Q('.03')
assert Q('.038')>Q('.03')
print("PASS upper sigma updated guard")

# Uniform direct score decrease U_y < -.008 in the first, second, and fourth strips,
# and by -.038+.03 in the upper-partial strip.
assert -Q('1.02')*Q('.089')+Q('.038')*Q('1.32')+2*Q('.207')*Q('.00262')*Q('1.32')+Q('.207')**2*Q('.004')*Q('.158')+Q('.00013') < -Q('.008')
assert -Q('.98')*Q('.098')+Q('.039')*Q('1.30')+2*Q('.198')*Q('.00254')*Q('1.30')+Q('.198')**2*Q('.004')*Q('.162')+Q('.00012') < -Q('.008')
assert -Q('.85')*Q('.082')+Q('.039')*Q('1.284')+Q('.192')*Q('.019')*Q('.169')+2*Q('.192')*Q('.0024')*Q('1.284')+Q('.192')**2*Q('.0043')*Q('.169')+Q('.00012') < -Q('.008')
x=Q('.06');S=Q('1.0017')
assert S*S<1+x*x and x*(S+c*x)/(S-c)<Q('.39')
assert Q('.65')/Q('.818')<Q('.795')
assert Q('.795')*(1+1/x)/2<Q('7.1')
assert Q('1.36')*Q('.795')/2<Q('.55')
assert 1+c<Q('1.36')**2
assert (1-Q('.39')-Q('.39')**2)/2<Q('.23')
assert (1-Q('.65')-Q('.65')**2)/2>-Q('.23')
assert Q('.5')*(Q('1.36')*Q('.23')+Q('.625'))+Q('.55')*Q('.23')+Q('7.1')*Q('.625')<6
assert (Q('.5')+(1-Q('.77'))/(4*Q('.77'))+c/2-Q('.843'))/(1-c*c)<Q('.5')
assert Q('.874')**2*(2-Q('.831')**2)>1 and c<Q('.831')
assert Q('.909')-Q('.874')/(1-Q('.029'))>0
assert Q('.818')/(Q('1.069')+c*Q('.374'))>Q('.59')
assert 4*Q('.59')**2==Q('1.3924')
assert 12/Q('.008')==1500
print('PASS uniform slope and explicit first-onset shear divergence guards')

r=Q('.5316'); C=(1+r*r)/(1-r*r); Tc=2*r/(1+r*r)
eta=Q('.9381'); m=((1-r)/(1+r))**2; M=Q('.029')
v=(1+Tc)/eta-1
assert 0<v and v*v<1-C**-4
L=1-M/4-Q(5,128)*M*M-Q(7,512)*M**3/(1-M)
J=1-m/4-Q(5,128)*m*m
assert eta*(J/L)**2<Q('.953')**2
print('PASS beta upper through .5316')
