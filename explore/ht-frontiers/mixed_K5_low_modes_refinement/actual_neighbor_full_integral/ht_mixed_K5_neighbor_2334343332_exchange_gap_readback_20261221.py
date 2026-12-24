"""Exact physical gap lower and neighbor upper from matched canonical ledger."""
from fractions import Fraction as F
from hashlib import sha256
from math import isqrt
import json
from pathlib import Path
P=Path(__file__).resolve().parent
ns=[
 ('ht_mixed_K5_neighbor_2334343332_exchange_gap1_20261221',
  '39a1916d5b38defe2e68de7cbd4843779a014ce882773c1a6550c21e06f41348',
  'd79ff0b4ca541273c9e909681ead8ca81f8b8738b4bc92e5eb1a977461176df0'),
 ('ht_mixed_K5_neighbor_2334343332_exchange_gap2_20261221',
  '39466bf468670e2f9063d4adce79f3f0764a6ed4b0a948f2237d1dd8b4bd5144',
  'ec83b751095dd4381076a7e1330ab7c1f5d921417f0f93c691de8a69d0582cb9')]
def pin(path,h):
    v=(P/path).read_bytes();assert sha256(v).hexdigest()==h,path
    return v
vals=[]
for n,c,j in ns:
    pin(n+'.cjs',c);r=json.loads(pin(n+'.json',j).splitlines()[0])
    assert (r['B0'],r['J0'],r['NM'],r['siteCells'])==(20,10,1,[40000]*3)
    assert 0<r['total']<=r['modes'][0]
    vals.append(F(r['total'])) # exact round-tripped binary64 directed lower
lo=F('3.14159265358979323846264338327950288')
hi=F('3.14159265358979323846264338327950289')
D=10**60
def root(x,up):
    y=isqrt(x.numerator*D*D//x.denominator);return F(y+int(up),D)
k=256*lo*root(lo,0)
G=[k*v for v in vals]
assert G[0]>F('.15568884095063057') and G[1]>F('.17041900612823810')
delta=sum(G)
U0=sum(map(F,['1.19222125016237','.03388437320351078',
              '.00302209298225','.000117568017020512',
              '.036842695096826677','.029307756671908778']))
U=U0+F('.02859991405618950')+F('.000811315116367944')
assert U==F('1.324806965306444191')
factor=4*hi*root(hi,1)/3
def out(v,up):
    T=10**18; q=v.numerator*T
    z=-((-q)//v.denominator) if up else q//v.denominator
    return f'{z//T}.{z%T:018d}'
print('square lower 1',out(G[0],False),'square lower 2',out(G[1],False))
print('matched physical delta lower',out(delta,False))
print('strict neighbor mode0 upper',out(U0-delta,True))
print('strict neighbor whole J/4 upper',out(U-delta,True))
print('strict neighbor original I upper',out((U-delta)*factor,True))
