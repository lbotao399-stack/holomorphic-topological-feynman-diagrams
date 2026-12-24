import argparse,gzip,hashlib,json
from fractions import Fraction as F
from pathlib import Path
from math import comb,lcm,prod
from itertools import product
p=argparse.ArgumentParser()
p.add_argument('--shared',type=Path,required=True)
p.add_argument('--tensor-dir',type=Path,required=True)
p.add_argument('--reference',type=Path,required=True)
args=p.parse_args();shared=args.shared
def get(d,n):return json.load(gzip.open(shared/d/n)) if n.endswith('.gz') else json.loads((shared/d/n).read_bytes())
raw=args.reference.read_bytes()
assert hashlib.sha256(raw).hexdigest()=='8383efd47e8bd26dcd41b1fce8bba385ea3823c97991809788b90960b07877df'
ref=json.loads(raw); A=list(map(int,ref['determinantRawA']))
D1=F(prod(range(5,18,2)),2**7)
src=[(k,F(1),get('ht_n10_limiting_source1_4_20261221' if k<=4 else 'ht_n10_limiting_source5_20261221',f'source_compact_{k-1 if k<=4 else 0}.json.gz')) for k in range(2,6)]
src += [(6,D1,get('ht_n10_source_taylor_20261221/pure_lambda','source_compact_6.json.gz')),(6,F(-1),get('ht_n10_formal_r0_source6_20261221','source_compact_0.json.gz'))]
w=[v*F(k*(k-1),12*1000**k*int(s['scale'])*9**52) for k,v,s in src]
den=lcm(12,int(ref['scale']),*(q.denominator for q in w))
bits=list(product(range(2),repeat=4))
base=[0]*14**4
factors=[prod(comb(13,j) for j in I)*9**(52-sum(I)) for I in product(range(14),repeat=4)]
for (_,_,P),x in zip(src,w,strict=True):
 fac=x*den;assert fac.denominator==1
 assert all(int(a)==b*9**sum(q) for a,b,q in zip(P['A0'],A,bits,strict=True))
 for i,(v,f) in enumerate(zip(P['P'],factors,strict=True)):base[i]+=int(fac)*int(v,36)*f
for n in range(14,17):
 out=[0]*(n+1)**4
 shifts=[sum(v*(n+1)**(3-i) for i,v in enumerate(q)) for q in bits]
 for I,v in zip(product(range(n),repeat=4),base,strict=True):
  if v:
   j=sum(x*(n+1)**(3-i) for i,x in enumerate(I))
   for d,x in zip(shifts,A):out[j+d]+=x*v
 base=out
for k in range(7):
 v=json.loads((args.tensor_dir/f'newtonB{k}.json').read_text())
 assert v['k']=='B'+str(k) and v['rawSourcePower']==k and v['scale']=='12' and v['degree']==16
 assert v['determinantRawA']==ref['determinantRawA'] and v['determinantRawD']==ref['determinantRawD']
 for i,p in enumerate(v['P']):base[i]-=(den//12)*int(p,36)
assert all(x==-(den//int(ref['scale']))*int(y,36) for x,y in zip(base,ref['P'],strict=True))
print('S∞(1) exact cross-normalization PASS for all 83,521 aligned raw coefficients')

