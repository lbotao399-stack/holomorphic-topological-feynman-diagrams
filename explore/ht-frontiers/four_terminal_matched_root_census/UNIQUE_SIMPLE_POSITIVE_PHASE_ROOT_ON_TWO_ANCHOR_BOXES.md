# Exact unique simple positive root on a genuine deep-anchor rectangle

For |eta−49/240|<=1/100000 and |delta−.0035734998067|<=.00000003, the physical-angular H has exactly one positive real zero. It is simple and downward, with phase in (631,633). Applies at the independently proven exact negative double fold near phase −59.73, but neither matches nor certifies negative fold branches outside this box. This is a continuous rectangular coefficient proof, not a node-only sign plot. The positive phase root depends real-analytically on the parameters in the interior by the implicit function theorem.

Proof: see [the verified infinite coefficient cone](POSITIVE_PHASE_NEGATIVE_TAYLOR_COEFFICIENT_TAIL.md) (all c_n<0 once n delta>=3) and the fixed eta proof for the ratio recurrence and monotonic q argument. Here full two-variable source polynomial is translated to the δ, eta center and y=1−x. Exact directed coefficient intervals: c_n>0 n<=631, c_n<0 n>=633, one uncertain c_632, forcing H/w^632 to decrease strictly. Directed H(620)>0 and H(645)<0 certify existence and location. For these value tests, divide w^n/(n+1)! by its positive peak weight at n=w−1. Compute exact normalized terms n<=1200 from I_n/I_0 by directed products of endpoint moment ratios, exploiting monotonic q for that product. Absolute c_n/I_0<=A_U(1+n)^3 where A_U is the directed shifted polynomial coefficient norm. Beyond n=1200, ratio of peak-normalized weight times (1+n)^3 is below 2/3, because w(n+2)^2/(n+1)^3 strictly decreases. Thus omitted normalized tail is bounded using factor three and first omitted absolute term; no actual coefficient sign needed for this value enclosure.

Author exact EXIT0: n=631 positive ~[3.3687e−10,4.49093e−10], n=632 straddles ~[-4.7135e−11,6.5348e−11], n=633 negative ~[-4.3284e−10,-3.2008e−10]. Peak-scaled H(620)/I_0 ~[1.4598e−7,1.4961e−7], H(645)/I_0 ~[-1.7391e−7,-1.7003e−7]. Replay `python checker.py scaled_u.json 49/240 .0035734998067 .00000003 .00001` and verify the separately pinned infinite cone. Use default assertions. The script is only claimed for that parameter box unless additional arguments independently return PASS.

```python
from pathlib import Path
import sys,json,hashlib,sympy as Y
from fractions import Fraction as F
from itertools import product
from math import comb
raw=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest()=='c181f3112f6b8b165727214f51c9a0273bb06851f09cc71fb8117cb155aeb413'
U=json.loads(raw)
d,e,x,u=Y.symbols('d e x u')
zz=Y.Poly(1-d,d,e,x,u);kk=Y.Poly((1-d*e)/2,d,e,x,u);xx=Y.Poly(x,d,e,x,u);du=Y.Poly(d*u,d,e,x,u)
A=[]
for j,L in enumerate(U):
 A.append(sum(Y.Rational(n,b)*xx**i*zz**p*kk**q for ((i,p,q),n,b) in L))
PP=-sum(A[j]*du**(3-j) for j in range(4))
m=min(i for (i,j,k,l),c in PP.terms());print('delta factor power',m)
Q0={(i-m,j,k,l):F(c) for (i,j,k,l),c in PP.terms()}
from math import prod
eta=F(sys.argv[2]) if len(sys.argv)>2 else F(49,240)
d0=F(sys.argv[3]) if len(sys.argv)>3 else 1-F('.9964265001933')
r=F(sys.argv[4]) if len(sys.argv)>4 else F('.00000003')
re=F(sys.argv[5]) if len(sys.argv)>5 else F(0)
El,Eh=eta-re,eta+re
q=lambda d,e:(2-d)*(1-e*d)/2
Dlo,Dhi=d0-r,d0+r
qL,qH=q(Dhi,Eh),q(Dlo,El)
CAP=16000; S=2**200
def iv(f):
 u=F(f)*S;return u.__floor__(),u.__ceil__()
def mul(a,b):
 v=[a[i]*b[j] for i in range(2) for j in range(2)];return min(v)//S,-(-max(v)//S)
def add(a,b):return a[0]+b[0],a[1]+b[1]
def prodmom(T,n,p):
 V=iv(1)
 for i in range(p):V=mul(V,T[n+i])
 return V
def moment(T,n,p):
 V=(0,0)
 for i in range(p+1):V=add(V,mul(iv((-1)**i*comb(p,i)),prodmom(T,n,i)))
 return V
def rb(qv,N):
 z,b=qv.numerator,qv.denominator
 T=[None]*(N+6); R=(0,S)
 for n in range(CAP,-1,-1):
  a=2*(n+1)*b+2*n*z
  c=(2*n+1)*z
  U=(2*n+1)*b*S*S
  R=(U//(a*S-c*R[0]),-(-U//(a*S-c*R[1])))
  if n<=N+5:T[n]=R
 return T
assert F('.0034')<=Dlo<=Dhi<=F('.02') and F('.204')<=El<=Eh<=F('.232')
N=max(1200,(3/Dlo).__ceil__()); TL,TH=rb(qL,N),rb(qH,N)
from collections import defaultdict
P=[]
for j,V in enumerate(A):
 coeff=defaultdict(F)
 for (a,b,c,nu),val in V.terms():
  assert nu==0 and c>=j
  for i in range(a+1):
   C=F(val)*comb(a,i)*d0**(a-i)
   for jj in range(b+1):
    D=C*comb(b,jj)*eta**(b-jj)
    for p in range(c-j+1):coeff[i,jj,p]+=D*comb(c-j,p)*(-1)**p
 T={}
 for (i,jj,p),c in coeff.items():
  t=c*r**i*re**jj; old=T.get(p,(0,0))
  new=iv(t) if i==0 and jj==0 else iv(abs(t))
  if i==jj==0: A0=new
  elif i%2 or jj%2:A0=(-new[1],new[1])
  elif t>=0:A0=(0,new[1])
  else:A0=(-new[1],0)
  T[p]=add(old,A0)
 P.append(T)
C=[]
for n in range(N+1):
 M={}
 for T in P:
  for p in T:
   if p not in M:
    # x^k moments increase with q, so (1-x)^p moments decrease.
    M[p]=(max(0,moment(TH,n,p)[0]),moment(TL,n,p)[1])
 V=(0,0)
 for j,T in enumerate(P):
  fall=prod(n-h for h in range(j))
  for p,c in T.items():V=add(V,mul(iv(fall),mul(c,M[p])))
 C.append(V)
 sg=lambda v:1 if v[0]>0 else -1 if v[1]<0 else 0
sig=[sg(v) for v in C]
trans=[(i,sig[i],sig[i+1],tuple(float(F(z,S)) for z in C[i]),tuple(float(F(z,S)) for z in C[i+1])) for i in range(N) if sig[i]!=sig[i+1]]
print('absolute positive normalized moments at start',tuple(float(F(v,S)) for v in C[0]))
print('directed transitions',trans)
a=max(i for i,j in enumerate(sig) if j==1);b=min(i for i,j in enumerate(sig) if j==-1)
assert a<b and b-a<=2 and all(t==1 for t in sig[:a+1]) and all(t==-1 for t in sig[b:])
print('PASS exact one Taylor sign variation for the whole delta strip',a,b)

# Evaluate H(w)/I0 mod a positive peak-normalizing factor.
A_U=sum(max(-c[0],c[1]) for T in P for c in T.values())
prodR=[iv(1)]
for n in range(N):
 prodR.append((mul(prodR[-1],TL[n])[0],mul(prodR[-1],TH[n])[1]))
def s_at(w):
 W=[None]*(N+2);peak=w-1;W[peak]=iv(1)
 for n in range(peak,0,-1):W[n-1]=mul(W[n],iv(F(n+1,w)))
 for n in range(peak,N+1):W[n+1]=mul(W[n],iv(F(w,n+2)))
 V=(0,0)
 for n in range(N+1):V=add(V,mul(W[n],mul(C[n],prodR[n])))
 assert F(w*(N+3)**2,(N+2)**3)<F(2,3)
 E=mul((0,A_U),W[N+1])[1]*3*(N+2)**3
 return V[0]-E,V[1]+E 
expect={631:+1,633:-1}
for w,sign in expect.items():
 V=s_at(w);print('H directed peak-relative',w,tuple(float(F(z,S)) for z in V))
 assert V[0]>0 if sign>0 else V[1]<0
print('PASS positive root inside',tuple(expect))
```

Sharper author EXIT0 on the same whole box: change only `expect={620:+1,645:-1}` to `expect={631:+1,633:-1}`. Then peak-scaled H(631)/I0 lies [1.0145e-8,1.3869e-8] and H(633)/I0 lies [-1.5377e-8,-1.1633e-8]. The unique simple positive root is in (631,633).

Independent cold checking passed the full positive Taylor sign split and the sharper positive-root location. A second box at the opposite finite anchor also passed: |η−.231842|≤10^(-5), |δ−.0187313203657|≤3·10^(-8). There the coefficients through n=122 are positive and those from 123 onward negative; the unique simple positive root lies in (105,145). To replay the opposite box, pass the corresponding two centers and the same two radii on the command line and set `expect={105:+1,145:-1}`. This does not assert positive-axis uniqueness between the two boxes, nor any negative branch connection.
