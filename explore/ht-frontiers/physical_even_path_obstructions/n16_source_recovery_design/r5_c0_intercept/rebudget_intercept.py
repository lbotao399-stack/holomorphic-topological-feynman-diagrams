"""Proof-budget arithmetic only; does not evaluate or read the merged tensor/NPY."""
from fractions import Fraction as F
from hashlib import sha256
from math import isqrt
from pathlib import Path
import argparse,json
p=argparse.ArgumentParser();p.add_argument('--accepted',required=True,type=Path);p.add_argument('--measure',required=True,type=Path)
a=p.parse_args()
if not __debug__:p.error('assertions required')
def read(f,h=None):
 b=f.read_bytes()
 if h:assert sha256(b).hexdigest()==h,f
 return json.loads(b)
q=read(a.accepted/'intercept_box.json','2adae5f3cfec95bbb12b4409ad3b935eac0f3e8c429ab5ebfc4724d781a70e8b')
d=read(a.accepted/'newtonR5C0Intercept.moments.90-95-95-110.json',q['rectangleSHA'])
e=read(a.accepted/'newtonR5C0Intercept.json.envelope.json',q['envelopeSHA'])
m=read(a.measure,'a18261242339b4481c5ebc2d06ed8ce280cbbfd4d1e9f3e88255b61042676da0')
C=F(*map(int,e['C'])); anal=list(map(F,d['analytic'])); arith=F(d['arithmetic']); current=sum(anal)+arith
N=[90,95,95,110]; L=[45,39,39,29]
R=list(map(F,m['trueMaxAdjacentRatios']))
def ceilroot(q,B=10**12):
 n=isqrt(q.numerator*B**2//q.denominator)
 upper=F(n,B)
 if upper**2<q:upper+=F(1,B)
 assert upper**2>=q
 return upper
def err(C,V,rr,N,L):
    M=(rr+1/rr)/2
    eta=(1-(M-1)*(V-1)/2)/(1+(M-1)*(V+1)/2)
    if eta<=0:return None
    assert 0<eta<1<M
    # M^-5/2 eta^-37/2 as rational factors times rigorously upper sqrt.
    mag=M**(-2)*eta**(-19)*ceilroot(eta/M)
    return 576*C*L*mag*rr**(1-2*N)/(rr-1)
choices=[]
for i,(v,n,ll) in enumerate(zip(R,N,L,strict=True)):
    # Search only candidate rational ellipse parameters, not integrals.
    ts=[(err(C,v,x,n,ll),x) for x in map(lambda k:F(k,1000),range(1060,1421))]
    y,r=min(t for t in ts if t[0] is not None)
    assert y<anal[i]
    choices.append({'rho':str(r),'old':str(anal[i]),'alt':str(y),
                    'old_approx':float(anal[i]),'alt_approx':float(y)})
cand=sum(F(v['alt']) for v in choices)+arith
assert cand<=current
print(json.dumps(dict(C=str(C),oldRadius=str(current),oldRadiusApprox=float(current),arithmetic=str(arith),
   arithmeticApprox=float(arith),arithmeticShareApprox=float(arith/current),choices=choices,
   alternativeRadius=str(cand),alternativeRadiusApprox=float(cand),
   scope='candidate proof arithmetic only; existing accepted box remains unchanged'),sort_keys=True,indent=2))
