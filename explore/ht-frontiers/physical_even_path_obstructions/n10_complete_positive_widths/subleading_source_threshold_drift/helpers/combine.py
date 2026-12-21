import argparse,gzip,hashlib,json
from fractions import Fraction as F
from pathlib import Path
from math import comb,lcm,prod
from itertools import product
p=argparse.ArgumentParser()
p.add_argument('--shared',type=Path,required=True)
p.add_argument('--out',type=Path,required=True)
args=p.parse_args(); shared=args.shared
def sha(x):return hashlib.sha256(x).hexdigest()
def get(folder,name):
 f=shared/folder/name; raw=f.read_bytes()
 pins[str(f.relative_to(shared))]=sha(raw)
 return json.loads(gzip.decompress(raw) if name.endswith('.gz') else raw)
pins={}; N='ht_even_definite_newton_20261221'
n6,n7=[get(N,f'newton{k}.json') for k in (6,7)]
assert all(o['degree']==16 and o['fixedXi']==1000 and o['g0']==1 and o['baseR']==1 and o['k']==k and len(o['P'])==17**4 for k,o in [(6,n6),(7,n7)])
assert all(n6[key]==n7[key] for key in ['determinantRawA','determinantRawD'])
A,D=[list(map(int,n6[key])) for key in ['determinantRawA','determinantRawD']]
BITS=list(product(range(2),repeat=4))
sources=[]
for k in range(1,6):
 name=('ht_n10_limiting_source1_4_20261221' if k<=4 else 'ht_n10_limiting_source5_20261221')
 s=get(name,f'source_compact_{k-1 if k<=4 else 0}.json.gz')
 if k<=4:assert s['limitingSourcePower']==k
 sources.append((k,F(1),s))
D1=F(prod(range(5,18,2)),2**7)
for k in (6,7):
 sources.append((k,D1,get('ht_n10_source_taylor_20261221/pure_lambda',f'source_compact_{k}.json.gz')))
sources.append((6,F(-1),get('ht_n10_formal_r0_source6_20261221','source_compact_0.json.gz')))
for k,w,s in sources:
 assert s['sourceReference']==1000 and len(s['P'])==14**4
 assert all(int(u)==v*9**sum(bits) for key,coeff in [('A0',A),('D1',D)] for bits,u,v in zip(BITS,s[key],coeff,strict=True))
parts=[(-F(1,720*int(n6['scale'])),n6),(F(1,180*int(n7['scale'])),n7)]
def w(k):return (1000*k+F(k*(k-1),12))/1000**k
weights=[-u*w(k)/(int(s['scale'])*9**52) for k,u,s in sources]
S=lcm(*(v.denominator for v,_ in parts),*(v.denominator for v in weights))
def intw(f):assert (f*S).denominator==1;return int(f*S)
P=[sum(intw(v)*int(o['P'][i],36) for v,o in parts) for i in range(17**4)]
CO=list(product(range(14),repeat=4))
factors=[prod(comb(13,i) for i in I)*9**(52-sum(I)) for I in CO]
base=[0]*14**4
for (k,u,s),f in zip(sources,weights,strict=True):
 fac=intw(f)
 for i,(q,b) in enumerate(zip(s['P'],factors,strict=True)):base[i]+=fac*int(q,36)*b
def mul(n,b):
 to=[0]*(n+1)**4; shift=[sum(x*(n+1)**(3-i) for i,x in enumerate(I)) for I in BITS]
 for I,v in zip(product(range(n),repeat=4),b,strict=True):
  if v:
   j=sum(x*(n+1)**(3-i) for i,x in enumerate(I))
   for d,a in zip(shift,A,strict=True):to[j+d]+=a*v
 return to
for n in range(14,17):base=mul(n,base)
P=[x+y for x,y in zip(P,base,strict=True)]
# Independent exact raw evaluations by last-axis Horner; source values use degree-13 Bernstein
# weights directly at u_j=X_j/(X_j+9), not the coefficient conversion.
def collapse(c,controls):
 for W in controls[::-1]:
  n=len(W);c=[sum(c[i+j]*W[j] for j in range(n)) for i in range(0,len(c),n)]
 return c[0]
anchors=[]
for X in [(1,1,1,1),(8,2,5,9),(1000,)*4]:
 def vals(n):return [[x**i for i in range(n)] for x in X]
 a=collapse(A,vals(2))
 powers=[[comb(13,i)*F(x,x+9)**i*F(9,x+9)**(13-i) for i in range(14)] for x in X]
 # Clear axis-specific denominators channel-wise to avoid 300,000 Fraction operations.
 pw=[[int(v*(x+9)**13) for v in line] for x,line in zip(X,powers,strict=True)]
 rhs=sum(v*collapse([int(t,36) for t in o['P']],vals(17)) for v,o in parts)
 for k,u,s in sources:
  rhs-=w(k)*u*a**3*F(collapse([int(t,36) for t in s['P']],pw),int(s['scale'])*9**52)
 assert rhs==F(collapse(P,vals(17)),S),X
 anchors.append(dict(X=X,exactRawNumerator=str(rhs)))
def b36(x):
 s='';neg=x<0;x=abs(x)
 while x:x,r=divmod(x,36);s='0123456789abcdefghijklmnopqrstuvwxyz'[r]+s
 return ('-' if neg else '')+(s or '0')
out=dict(kind='signed-subleading-Sinfty',k='Sinf1',degree=16,scale=str(S),determinantRawA=list(map(str,A)),determinantRawD=list(map(str,D)),P=list(map(b36,P)),inputSHA=pins,anchors=anchors)
args.out.write_text(json.dumps(out,separators=(',',':')))
print('exact source and Newton fixtures PASS', [(a['X'],len(a['exactRawNumerator'])) for a in anchors], 'scale',S)
print(sha(args.out.read_bytes()))

