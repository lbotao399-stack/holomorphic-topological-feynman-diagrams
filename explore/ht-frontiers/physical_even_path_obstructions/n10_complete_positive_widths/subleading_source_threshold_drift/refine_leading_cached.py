import argparse,gzip,json,hashlib
from itertools import product
from math import comb,prod
from pathlib import Path
p=argparse.ArgumentParser()
p.add_argument('--source',type=Path,required=True)
p.add_argument('--out',type=Path,required=True)
p.add_argument('--exponent',type=int,required=True)
args=p.parse_args();k=args.exponent
raw=args.source.read_bytes();o=json.loads(gzip.decompress(raw))
assert o['limitingSourcePower']==k and o['sourceReference']==1000 and len(o['P'])==14**4
bidx=list(product(range(2),repeat=4))
A,D=[[int(z)//9**sum(I) for z,I in zip(o[key],bidx,strict=True)] for key in ['A0','D1']]
assert all(int(z)==q*9**sum(I) for key,P in [('A0',A),('D1',D)] for z,q,I in zip(o[key],P,bidx,strict=True))
b=[int(z,36)*prod(comb(13,i) for i in I)*9**(52-sum(I)) for z,I in zip(o['P'],product(range(14),repeat=4),strict=True)]
for n in range(14,17):
 c=[0]*(n+1)**4
 sh=[sum(v*(n+1)**(3-j) for j,v in enumerate(I)) for I in bidx]
 for I,v in zip(product(range(n),repeat=4),b,strict=True):
  if v:
   j=sum(x*(n+1)**(3-i) for i,x in enumerate(I))
   for t,q in zip(sh,A,strict=True):c[j+t]+=v*q
 b=c
def base36(x):
 d='0123456789abcdefghijklmnopqrstuvwxyz';a='';s=x<0;x=abs(x)
 while x:x,r=divmod(x,36);a=d[r]+a
 return ('-' if s else '')+(a or '0')
doc=dict(k='R'+str(k),degree=16,scale=str(int(o['scale'])*9**52*1000**k),P=list(map(base36,b)),
         determinantRawA=list(map(str,A)),determinantRawD=list(map(str,D)),sourceSHA=hashlib.sha256(raw).hexdigest())
args.out.write_text(json.dumps(doc,separators=(',',':')))
print(hashlib.sha256(args.out.read_bytes()).hexdigest())

