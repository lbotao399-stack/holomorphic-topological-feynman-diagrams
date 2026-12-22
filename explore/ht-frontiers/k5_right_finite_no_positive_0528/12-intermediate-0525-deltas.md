# Finite right-source analytic extension to .525: aperture and coupled-angle proof

This staged proof gives strictly negative finite placements on r∈[.52,.525], with exact rational delta guards below. In particular it strengthens .522 without a grid. It does not use generic positivity to infer finite positivity or generic negativity alone to infer finite negativity. For independent replay, first use the published/prior .522 note and four slope notes for unchanged groundwork. The new gates below replace the exact constants where stated.

## Small shear: retain the fourth-order directional defect

Let c=.8232 and T∈[T(.52),c], z≤3/√13<5/6. Since sqrt(1−q²)≤1−q²/2−q⁴/8, the original core bound improves to D(p)−16D(q) ≤ F(T,z)−T(17T+z)(q+16z/(17T+z))²−zTq⁴/4, with the same F as before. F increasing (same derivative guard) is strictly negative if z≤.8, otherwise F(T,z)≤F(c,5/6)<.026. For z≥.8, q*:=16z/(17T+z)>.858. If |q|≤.78 then the square defect exceeds .05. If |q|≥.78 the fourth-order defect exceeds .05. Thus strict tip pair ratio <2 remains valid. Apex inverse lower uses enlarged k>.9495. Existing ties and wrong-order cones apply, and for z≥3/√13 one still has t>.681, p<.35 and g<.5. The other right leg geometry is unchanged.

## Sharper angle/weight coupling

The exact inverse σ/x=(S+tx)/(S−t), together with S≥1 and x≤σ(1−t/S), gives
   ρ²≤σ/x≤[1+tσ_max(1−t/S_max)]/(1−t).
The right-hand expression increases with t∈[0,c]: derivative numerator equals 1+σ_max[(1−1/S_max)+(1−t)²/S_max]>0. At c this gives ρ<2.48 for central, 2.485 for upper partial, 2.50 for high, and keeps all old low-strip and beta-free block ratio bounds. This uses coupling, not separate maxima for x and t. The finite correction estimates are therefore strengthened even where enlarged y raises the normalized score derivative budgets.

The actual weights obey .8<W_F<1.082 and W_M>.399. The high-s bound s≥.595 uses 1.082, .399 when S_F≥0 and .8, .399 when S_F<0. Both give strict negativity by the same cosine quadrature with the quartic/derivative guards below. The low-s proof s≤.39 uses 1.02,.399 instead of 1.02,.4 and remains strictly negative; the S_F≥0 gate on s≤.39 is unchanged. The remaining beta-free block proof for .39<s<.595 uses the same geometric, not physical, weights, so the old bounds still hold via the sharpened ratio. Hence σ<.65.

## Slope updates

At the enlarged corner T=c,z=3/√13, exact x lower tests depend on the strip’s left σ endpoint. New y=b² caps: .18 for .39–.48, .172 for .48–.52, .17 for .52–.55 (separate test at .52), and .167 for .55–.65. The first and third then use prior score guards unchanged with improved ρ (hence old cap works). The central score guards use G<.196,G_y<1.29, .456<s≤.52, −.162<s_y<−.098; normalized F_y<.219,M_y>.159,.104<F<.176,.624<M<.660, N_y<0. With ρ<2.48 and old geometric μ, the loss derivative remains positive. In the high strip, x>.092 by the new endpoint corner test, x<.192 and S<1.019 as before. The coupled geometric μ>1.04 and derivative coefficient .088 still hold. Use G<.189,G_y<1.28, −.169<s_y<−.083, .52<s≤.65; normalized F_y<.250, M_y>.162, −.037<F<.113,.613<M<.660, N_y<0. The loss derivative remains strict with ρ<2.50. Then each Kcrit decreases on the finite branch and compares to the independent strict generic Q at b=0, which holds through .531. No radial transfer or upper shear bound needed in this new strip.

## Rational guards (reuse Q, bern, comb, factorial, and chk)

```python
from fractions import Fraction as Q
T=lambda r:2*r/(1+r*r)
t0=T(Q('.52')); c=Q('.8232'); z=Q(5,6)
assert T(Q('.525'))<c and t0*t0*9/13>Q('.681')**2
assert Q('.818')<t0
Fc=lambda T,z:-15+16*T*T+2*T*z-15*T*T*z*z+256*z*z*T/(17*T+z)
assert Q(8704,361)>30*c*c
assert Fc(c,Q('.8'))<0 and Fc(c,z)<Q('.026')
assert 16*Q('.8')/(17*c+Q('.8'))>Q('.858')
assert Q('.818')*(17*Q('.818')+Q('.8'))*(Q('.858')-Q('.78'))**2>Q('.05')
assert Q('.8')*Q('.818')*Q('.78')**4/4>Q('.05')
assert Q('.9495')**4*(1-c*c)*(1-z*z)>Q(1,16)
assert (1+c)/(1-c)<16
assert Q('.9495')**4*(1-c*c)>Q('.67')**4
assert Q('.9495')**2*(1-c)>Q('.399')**2
assert Q('.9495')**2*Q('.83')>Q('.8')**2
assert Q('.953')**2*(1+c*Q('.35'))<Q('1.082')**2
assert Q('.953')**2*(1+Q('.59')*Q('.18'))<Q('1.02')**2
assert c*c*4/13<Q('.458')**2
tlo,thi=Q('.6849'),Q('.685')
assert tlo*tlo<9*c*c/13<thi*thi
for x,S,s,y in [('.114','1.006','.39','.18'),('.14','1.009','.48','.172'),('.15','1.011','.52','.17'),('.16','1.012','.55','.167')]:
 x,S,s,y=map(Q,(x,S,s,y))
 assert S*S<1+x*x and x*(S+thi*x)/(S-thi)<s
 assert c*c*4/13<y*(S+tlo*x)**2
for s,S,rho in [('.48','1.021','2.55'),('.52','1.025','2.48'),('.55','1.028','2.485'),('.65','1.019','2.50'),('.457','1.021','2.55'),('.65','1.042','2.63')]:
 s,S,rho=map(Q,(s,S,rho))
 assert (1+c*s*(1-c/S))/(1-c)<rho*rho
R=Q(3,2)**6/700
Ps=[[-5,33,-54,33,-5],[2,-4,15,-13,-5],[-5,-13,15,-4,2]]
def pol(a,b):
 return [(-1+a-b)/2,(3-a-b)/2,(-1-a+b)/2],[(x+a*y+b*z)/48 for x,y,z in zip(*Ps)]
def diff(P):return [k*v for k,v in enumerate(P) if k]
def val(P,s):return sum(p*s**k for k,p in enumerate(P))
for a,l,h,sg in [(Q('1.02'),Q(0),Q('.39'),1),(Q('1.082'),Q('.595'),Q(1),-1),(Q('.8'),Q('.595'),Q(1),-1)]:
 q,p=pol(a,Q('.399'))
 assert min(sg*x for x in bern(diff(p)))>0
 s=h if sg==1 else l
 if a!=Q('.8'):
  assert min(sg*x for x in bern(diff(q)))>0
  assert val(q,s)<0 and val(q,s)+val(p,s)/4+(1+a+Q('.399'))*R/16<0
 else:
  assert q[2]<0 and q[0]-q[1]**2/(4*q[2])<-Q('.009')
  assert val(p,s)<0 and -Q('.009')+(1+a+Q('.399'))*R/16<0
# Two widened score strips. Sextic Bernstein bounds are unchanged.
for y,H,h,l,s0,fr,fn,spm,spM,G,Gp in [
 ('.172','1.065','.52','.456','.48','.398','1.016','.098','.162','.196','1.29'),
 ('.167','1.063','.65','.52','.55','.395','1.025','.083','.169','.189','1.28')]:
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
  assert (1-h-h*h)/2-E>Q('.104') and (1-l-l*l)/2+Q('.039')*G+Q('.00247')*G**2+E<Q('.176')
  assert (1-y)/(1-Q('.59')/Q('1.025'))**2>Q('1.46')**4
  assert h*h/(4*(1-h*h*y))<Q('.071')
  assert Q('.159')-Q('2.48')*Q('.219')-Q('.071')*Q('.660')+Q('.77')*(Q('.624')-Q('.183')*Q('2.48')*Q('.176'))+Q('1.46')*Q('.104')/4>Q('.0259')
 else:
  assert -Q('.85')*spm+Q('.039')*Gp+G*Q('.019')*spM+2*G*Q('.0024')*Gp+G**2*Q('.0043')*spM+Ep<0
  assert Q('1.15')*spM+Q('.038')*Gp+G*Q('.135')*spM+2*G*Q('.00264')*Gp+G**2*Q('.0031')*spM+Ep<Q('.250')
  assert Q('.1635')-Ep>Q('.162')
  assert (1+h-h*h)/2-E>Q('.613') and Q(5,8)+Q('.17')*G+Q('.0145')*G**2+E<Q('.660')
  assert (1-h-h*h)/2-E>-Q('.037') and (1-l-l*l)/2+Q('.038')*G+Q('.00264')*G**2+E<Q('.113')
  assert h*h/(4*(1-h*h*y))<Q('.114')
  assert Q('.162')-Q('2.50')*Q('.250')-Q('.114')*Q('.660')+Q('1.04')*(Q('.613')-Q('.088')*Q('2.50')*Q('.113'))-Q('2.50')*Q('.037')/(4*Q('.833'))>Q('.045')
# high-strip μ guard with smaller x_min
assert Q('.092')*(Q('1.004')+c*Q('.092'))/(Q('1.004')-c)<Q('.55')
assert 1+Q('.092')**2>Q('1.004')**2
t=Q('.681');S=Q('1.019');x=Q('.092');a=S/(1+x);b=1/(1+x)-Q('.126')
assert a-2*b*t<0 and (a*t-b*t*t)/(1+t*x/S)**2<1/(4*Q('1.04'))
```
