import argparse,gzip,hashlib,json
from fractions import Fraction as F
from pathlib import Path
from math import comb,prod
p=argparse.ArgumentParser()
p.add_argument('source',type=Path);p.add_argument('lifted',type=Path)
args=p.parse_args();raw=args.source.read_bytes();S=json.loads(gzip.decompress(raw))
L=json.loads(args.lifted.read_text())
assert L['sourceSHA']==hashlib.sha256(raw).hexdigest() and S['limitingSourcePower']==1 and L['k']=='R1'
def vals(C,ax):
 for U in ax[::-1]:
  C=[sum(z*u for z,u in zip(C[i:i+len(U)],U,strict=True)) for i in range(0,len(C),len(U))]
 return C[0]
for X in [(1,1,1,1),(8,2,5,9),(1000,1000,1000,1000)]:
 a=vals(list(map(int,L['determinantRawA'])),[[1,x] for x in X])
 # Evaluate old compact degree-13 controls with their separate (x+9) power weights cleared.
 W=[[comb(13,k)*x**k*9**(13-k) for k in range(14)] for x in X]
 old=F(vals([int(z,36) for z in S['P']],W),int(S['scale'])*9**52)
 new=F(vals([int(z,36) for z in L['P']],[[x**k for k in range(17)] for x in X]),int(L['scale']))
 assert new==a**3*old/1000
print('Independent exact raw Bernstein-to-lift normalization at three anchor points PASS')

