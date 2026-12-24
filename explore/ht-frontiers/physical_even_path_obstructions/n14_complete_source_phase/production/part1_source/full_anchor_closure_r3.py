"""Exact degree-16 r3 closure, independent of numerical integration."""
import argparse,gzip,hashlib,json
from fractions import Fraction as F
from pathlib import Path
from itertools import product
from math import comb,lcm,prod
p=argparse.ArgumentParser()
p.add_argument('--shared',type=Path,required=True)
p.add_argument('--grid',type=Path)
a=p.parse_args(); S=a.shared; pins={}
def get(folder,name):
 is_grid=folder==a.grid
 f=(a.grid if is_grid else S/folder)/name
 b=f.read_bytes(); pins['grid/'+name if is_grid else str(Path(folder)/name)]=hashlib.sha256(b).hexdigest()
 return json.loads(gzip.decompress(b) if name.endswith('.gz') else b)
N=[get('ht_even_definite_newton_20261221',f'newton{i}.json') for i in (0,1,2)]
keys=['determinantRawA','determinantRawD']
A,D=[list(map(int,N[0][key])) for key in keys]
assert all(N[0][j]==N[1][j] for j in keys)
P='ht_n10_source_taylor_20261221/pure_lambda'
C4,C5,C6,C7=[get(P,f'source_compact_{k}.json.gz') for k in (4,5,6,7)]
R5=get('ht_n10_limiting_source5_20261221','source_compact_0.json.gz')
Z6=get('ht_n10_formal_r0_source6_20261221','source_compact_0.json.gz')
B5=get('ht_all_even_threshold_drift_20261221/tensors','newtonB5.json')
assert B5['k']=='B5' and all(B5[j]==N[0][j] for j in keys)
Q1=F(prod(range(5,18,2)),2**7)
R4=get('ht_n10_limiting_source1_4_20261221','source_compact_3.json.gz')
B4=get('ht_all_even_threshold_drift_20261221/tensors','newtonB4.json')
L4=get('ht_even_r2_four_channel_candidate_20261221/work/production','newtonR2C4.json')
C=[(4,F(10,1000**4),R4),(4,-Q1/1000**4,C4),
   (5,F(14,3*1000**5),R5),(5,Q1/1000**5,C5),
   (6,3*Q1/1000**6,C6),(6,F(-2,1000**6),Z6),(7,Q1/1000**7,C7)]
direct=[(4,F(2,int(B4['scale'])),B4),(4,F(16,10**28*int(L4['scale'])),L4),
        (5,F(2,int(B5['scale'])),B5)]
assert all(z['degree']==16 and all(z[j]==N[0][j] for j in keys) for _,_,z in direct)
bits=list(product(range(2),repeat=4))
for _,_,z in C:
 assert z['sourceReference']==1000 and len(z['P'])==14**4
 for key,v in [('A0',A),('D1',D)]:
  assert list(map(int,z[key]))==[x*9**sum(i) for x,i in zip(v,bits)]
def ev(v,W):
 for w in reversed(W):v=[sum(x*y for x,y in zip(v[j:j+len(w)],w)) for j in range(0,len(v),len(w))]
 assert len(v)==1
 return v[0]
def raw(x,n):return [[z**i for i in range(n)] for z in x]
pre={}
for line in (l for l in Path(__file__).with_name('pilot.log').read_text().splitlines() if l.startswith('{"p":')):
 row=json.loads(line);x=tuple(map(int,row['rawX']))
 if x not in pre:
  h,d=ev(A,raw(x,2)),ev(D,raw(x,2))
  W=[[comb(13,i)*z**i*9**(13-i) for i in range(14)] for z in x]
  v=[F(0)]*8
  for j,w,c in C:v[j]+=w*F(ev([int(y,36) for y in c['P']],W)*h**3,int(c['scale'])*9**52)
  for j,w,z in direct:v[j]+=w*ev([int(y,36) for y in z['P']],raw(x,17))
  pre[x]=[z/(h**11*d**7) for z in v]
 for j in range(4,8):
  z=pre[x][j];q=row['p'];assert z.numerator*pow(z.denominator,-1,q)%q==row['QsqrtA_pure'][j],(x,q,j)
print('Six independently pinned raw-point high-channel probes passed.')
if not a.grid:raise SystemExit(0)
m=[F(1)]+[F(0)]*7
for _ in range(6):m=[sum(comb(j,i)*m[i]/(j-i+1) for i in range(j+1)) for j in range(8)]
m=[sum(comb(j,i)*1000**(j-i)*m[i] for i in range(j+1)) for j in range(8)]
parts=[(F(w,int(n['scale'])),n) for w,n in zip((1,2,1),N,strict=True)]+[(m[k]*w,z) for k,w,z in direct]
for k in range(4):
 d=get(a.grid,f'newtonR3C{k}.json')
 assert d['scale']==str(64*3**(7-k)) and d['k']=='R3C'+str(k) and all(d[j]==N[0][j] for j in keys)
 parts.append((m[k]*F(3**(7-k),10**28*int(d['scale'])),d))
weights=[m[k]*w/(int(z['scale'])*9**52) for k,w,z in C]
sc=lcm(*(w.denominator for w,_ in parts),*(w.denominator for w in weights))
out=[0]*17**4
for w,z in parts:
 q=int(sc*w)
 for i,v in enumerate(z['P']):out[i]+=q*int(v,36)
base=[0]*14**4
W=[prod(comb(13,i) for i in I)*9**(52-sum(I)) for I in product(range(14),repeat=4)]
for (_,_,z),w in zip(C,weights):
 q=int(sc*w)
 for i,v in enumerate(z['P']):base[i]+=q*W[i]*int(v,36)
for n in range(14,17):
 b=[0]*(n+1)**4
 off=[sum(v*(n+1)**(3-i) for i,v in enumerate(I)) for I in bits]
 for I,v in zip(product(range(n),repeat=4),base):
  if v:
   j=sum(x*(n+1)**(3-i) for i,x in enumerate(I))
   for h,c in zip(off,A):b[j+h]+=c*v
 base=b
assert all(x+y==0 for x,y in zip(out,base,strict=True))
print(json.dumps(dict(count=len(out),exact_zero=True,pins=pins),sort_keys=True))
