#!/usr/bin/env python3
"""Exact archive point check, synthetic attenuation check, optional separately authorized merge."""
import argparse,gzip,hashlib,json,os,sys,tempfile
from fractions import Fraction as F
from itertools import product
from math import comb,lcm,prod
from pathlib import Path
sys.set_int_max_str_digits(0)
def sha(b):return hashlib.sha256(b).hexdigest()
def idx(I,b):
 v=0
 for i in I:v=b*v+i
 return v
def horner(P,x,b,p=None):
 for a in reversed(x):
  Q=[]
  for i in range(0,len(P),b):
   q=0
   for z in reversed(P[i:i+b]):q=(q*a+z)%p if p else q*a+z
   Q.append(q)
  P=Q
 assert len(P)==1
 return P[0]
def bpoint(P,x,p,n=13):
 # Native Bernstein point evaluation, not the monomial assembly formula.
 for a in reversed(x):
  u=a*pow(a+9,-1,p)%p
  W=[comb(n,j)*pow(u,j,p)*pow(1-u,n-j,p)%p for j in range(n+1)]
  P=[sum(v*w for v,w in zip(P[i:i+n+1],W,strict=True))%p for i in range(0,len(P),n+1)]
 assert len(P)==1
 return P[0]
def counts(n,d):
 return [prod(comb(n,j) for j in I)*9**(d*n-sum(I)) for I in product(range(n+1),repeat=d)]
def raise_by_A(P,n,A,d=4):
 N=n+2;out=[0]*N**d;offs=[idx(I,N) for I in product(range(2),repeat=d)]
 for I,v in zip(product(range(n+1),repeat=d),P,strict=True):
  if v:
   z=idx(I,N)
   for h,q in zip(offs,A,strict=True):out[z+h]+=v*q
 return out
def synthetic():
 n,d=2,2;Z=[3,-1,7,1,2,-3,0,4,5];A=[5,0,4,1]
 B=[v*w for v,w in zip(Z,counts(n,d),strict=True)]
 for _ in range(3):B=raise_by_A(B,n,A,d);n+=1
 for x in ([1,13],[2,5]):
  p=1000033;a=horner(A,x,2,p)
  scalar=bpoint(Z,x,p,n=2)*prod(a0+9 for a0 in x)**2*a**3
  assert (horner(B,x,n+1,p)-scalar)%p==0
 print('synthetic native compact controls vs expanded monomials, two points: exact mod pass')
def read(S,m,pts):
 z=m.read_bytes();assert sha(z)=='68cb0db1741d40917a16c63bb8f98e79ff831b1acf4a9d6e7709055c0089400a'
 M=json.loads(z);assert M['kind']=='existing-array-plan-only' and len(M['entries'])==37
 z=pts.read_bytes();assert sha(z)=='4a59ce9f79ed9552966c51084571f0b960d84ef34b96255de1f08ab4b7b4fa5c'
 R=[json.loads(l) for l in z.decode().splitlines()]
 assert {(v['prime'],v['fixture']) for v in R}=={(p,i) for p in (1000003,1000033) for i in (0,1)} and len(R)==4
 for j in R:
  assert j['X']==([11,4,13,6] if j['fixture']==0 else [3,12,5,17])
  assert j['candidateSHA']=='eab0ddc95b6295c4ed46926f1d905bf153c0d9fad8ceac42cf28852db08fae2e'
  assert j['intercept']==(j['c0']+4824*j['T1']*pow(15625,-1,j['prime']))%j['prime']
 return M,R
def collect(S,M,R,emit=False):
 A,D=M['determinantRawA'],M['determinantRawD']
 assert len(A)==len(D)==16 and min(A+D)>=0 and min(A[0],D[0])>0
 psc=lambda j:F(j['weight'],int(j['native_scale'])) if isinstance(j['weight'],int) else F(j['weight'])/int(j['native_scale'])
 den=[psc(j)/(9**52 if j['chart']=='compact13' else 1) for j in M['entries']]
 L=lcm(*(v.denominator for v in den))
 if emit:
  C=[0]*14**4;P=[0]*17**4;W=counts(13,4)
 vals=[0]*len(R)
 for item,f in zip(M['entries'],den,strict=True):
  path=S/item['path'];z=path.read_bytes();assert sha(z)==item['sha256'],path.name
  compact=item['chart']=='compact13';j=json.loads(gzip.decompress(z) if compact else z);del z
  assert j['scale']==item['native_scale']
  B=list(map(lambda x:int(x,36),j['P']));del j
  assert len(B)==(14**4 if compact else 17**4)
  for i,r in enumerate(R):
   p=r['prime'];x=r['X'];a=horner(A,x,2,p);d=horner(D,x,2,p)
   assert (a,d)==(r['a'],r['d'])
   if compact:
    v=bpoint(B,x,p)*pow(prod(a0+9 for a0 in x),13,p)*pow(a,3,p)
   else:v=horner(B,x,17,p)
   g=f.numerator*pow(f.denominator,-1,p)%p
   vals[i]=(vals[i]+g*v)%p
  if emit:
   f=int(L*f)
   if compact:
    for i,(w,v) in enumerate(zip(W,B,strict=True)):C[i]+=f*w*v
   else:
    for i,v in enumerate(B):P[i]+=f*v
 for n,r in zip(vals,R,strict=True):
  p=r['prime'];f=pow(r['a'],11,p)*pow(r['d'],7,p)
  assert n*pow(f,-1,p)%p==r['intercept'],(r['prime'],r['fixture'])
 if not emit:return vals
 for j in (13,14,15):C=raise_by_A(C,j,A)
 P=[a+b for a,b in zip(P,C,strict=True)]
 for n,r in zip(vals,R,strict=True):
  p=r['prime']
  assert horner(P,r['X'],17,p)*pow(L,-1,p)%p==n
 return L,P,vals
def base36(n):
 if n==0:return '0'
 s='-' if n<0 else '';T=[];n=abs(n)
 while n:n,r=divmod(n,36);T.append('0123456789abcdefghijklmnopqrstuvwxyz'[r])
 return s+''.join(reversed(T))
if __name__=='__main__':
 ap=argparse.ArgumentParser()
 ap.add_argument('--synthetic',action='store_true')
 ap.add_argument('--root',type=Path);ap.add_argument('--manifest',type=Path);ap.add_argument('--points',type=Path)
 ap.add_argument('--verified-points-sha');ap.add_argument('--output',type=Path);ap.add_argument('--authorized-exact-merge-only',action='store_true')
 q=ap.parse_args()
 if q.synthetic:
  assert not q.root and not q.output and not q.authorized_exact_merge_only
  synthetic();sys.exit(0)
 assert q.root and q.manifest and q.points and q.verified_points_sha==sha(q.points.read_bytes())
 M,R=read(q.root,q.manifest,q.points)
 if not q.output:
  assert not q.authorized_exact_merge_only
  val=collect(q.root,M,R)
  print(json.dumps(dict(kind='actual-archive-point-check-only',points=R,numeratorResidues=val),sort_keys=True))
 else:
  assert q.authorized_exact_merge_only and not q.output.exists()
  # One exclusive CPU must be imposed by the caller; no threads are started here.
  assert len(os.sched_getaffinity(0))==1 and os.getpriority(os.PRIO_PROCESS,0)>=17
  import resource
  _,hard=resource.getrlimit(resource.RLIMIT_AS)
  cap=512*1024**2
  if hard!=resource.RLIM_INFINITY:cap=min(cap,hard)
  resource.setrlimit(resource.RLIMIT_AS,(cap,hard))
  L,P,vals=collect(q.root,M,R,emit=True)
  j=dict(degree=16,k='R5C0Intercept',scale=str(L),normalization=M['target'],
   determinantRawA=list(map(str,M['determinantRawA'])),determinantRawD=list(map(str,M['determinantRawD'])),
   sourceManifestSHA=sha(q.manifest.read_bytes()),pointReceiptSHA=q.verified_points_sha,
   denominator='a^(23/2)d^7',P=list(map(base36,P)))
  with tempfile.NamedTemporaryFile(dir=q.output.parent,delete=False) as t:
   tmp=Path(t.name);t.write((json.dumps(j,separators=(',',':'))+'\n').encode());t.flush();os.fsync(t.fileno())
  os.link(tmp,q.output);tmp.unlink()
  print(json.dumps(dict(kind='exact-merge-no-contraction',sha=sha(q.output.read_bytes()),scale=str(L),controls=len(P),numeratorResidues=vals)))
