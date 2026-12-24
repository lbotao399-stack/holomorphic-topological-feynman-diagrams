"""R5 intercept normalization/positive moment audit. No contraction occurs."""
import argparse,hashlib,json,sys
from fractions import Fraction as F
from pathlib import Path
from math import comb,prod
p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True)
S=p.parse_args().root
if not __debug__:p.error('assertions required')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def get(p):return json.loads(p.read_bytes())
plan=S/'ht_all_even_threshold_drift_20261221/r5_c0_intercept_arrays.json'
assert sha(plan)=='68cb0db1741d40917a16c63bb8f98e79ff831b1acf4a9d6e7709055c0089400a'
M=get(plan); A,D=M['determinantRawA'],M['determinantRawD']
assert len(A)==len(D)==16 and min(A+D)>0
base=S/'ht_n10_signed_compact_controls_20261221.json'
assert sha(base)=='a5580eacd5f69c5252fc8b561deb796687f25faa45dae49cfa0eee469bc2abb0'
old=get(base)
assert [int(v) for v in old['A0']]==[a*9**i.bit_count() for i,a in enumerate(A)]
assert [int(v) for v in old['D1']]==[d*9**i.bit_count() for i,d in enumerate(D)]
Z=S/'ht_r4_exact_roadmap_20261221/r4_private_post_20261221/directed_accepted'
for k in range(8):
    z=get(Z/f'newtonR4C{k}.json')
    assert z['degree']==16 and z['denominator']=='a^(23/2)d^7'
    assert [int(x) for x in z['determinantRawA']]==A and [int(x) for x in z['determinantRawD']]==D
t1=S/'ht_even_definite_newton_20261221'
nodes=t1/'nodes.json'; notm=t1/'moments-90-95-95-110.npy'; meta=t1/'moments-90-95-95-110.receipt.json'
n,m=sha(nodes),sha(notm)
assert n=='b73f34aad4abf71d75c3227a1b438611badb519ae326ecec87bf0b42dbc1cceb'
assert m=='4ce27121fbef0da0f329fcdbcce5783bb89d17a0e122f0f7620afcfbca41ffbf'
r=get(meta); L=r['L']; sizes=r['orders']
assert (r['nodeSHA'],r['momentSHA'],L,sizes,r['shape'])==(n,m,[45,39,39,29],[90,95,95,110],[17]*4)
# Inspect only saved weights, never form the signed dot product.
import numpy as np
weights=np.load(notm,allow_pickle=False)
assert weights.shape==tuple(r['shape']) and np.all(np.isfinite(weights)) and np.all(weights>0)
assert float(weights.min())==r['min'] and float(weights.max())==r['max']
def bits(i):return [(i>>(3-j))&1 for j in range(4)]
def modified(v):
  return [F(v[i],v[0])*prod(l**b for l,b in zip(L,bits(i),strict=True)) for i in range(16)]
R=[23,27,27,35]
proof_max=[]
for j,cap in enumerate(R):
    adj=[]
    for v in (modified(A),modified(D)):
       assert 1<=min(v)<=max(v)<10**5
       mask=1<<(3-j)
       for i in range(16):
          if not i&mask:
             a,b=v[i|mask],v[i]
             assert F(1,cap)<a/b<cap
             adj.extend((a/b,b/a))
    proof_max.append(max(adj))
# Independently recompute full error rectangle from known envelope and compare each term.
rho=tuple(map(F,['4/3','21/16','21/16','51/40']))
def budget(C):
    es=[]
    for ll,rr,nN,cc in zip(L,rho,sizes,R,strict=True):
       s=(rr-1)**2/(4*rr)
       u,Flo=1+s*(cc+1),1-s*(cc-1)
       assert 0<Flo<u
       es.append(576*C*ll*(u/Flo)**19*rr**(1-2*nN)/(rr-1))
    return es,C*1296/(2**41-1)+F(1,10**100)
for k in range(8):
    name=f'newtonR4C{k}'
    E=get(Z/(name+'.json.envelope.json'))
    receipt=get(Z/(name+'.moments.90-95-95-110.json'))
    assert E['inputSHA']==receipt['tensorSHA']==sha(Z/(name+'.json'))
    ea,er=budget(F(*map(int,E['C'])))
    assert tuple(ea)==tuple(map(F,receipt['analytic'])) and er==F(receipt['arithmetic'])
# Mock common-denominator assembly: two expanded + two compact (already point-aligned).
p=[(-11,3,F(7,9)), (13,71,F(-9,7)), (-301,53,F(2,31)), (509,13,F(7,37))]
from math import lcm
M0=lcm(*((w/s).denominator for v,s,w in p))
assert F(sum(v*int(M0*w/s) for v,s,w in p),M0)==sum(F(v)*w/s for v,s,w in p)
print(json.dumps(dict(positiveMomentEntries=int(weights.size),degree16R4GramMatches=8,
 positiveDeterminantMin=[min(A),min(D)],ellipseAdjacentRatiosOutwardCap=R,
 trueMaxAdjacentRatios=list(map(str,proof_max)),fixedReceiptRectangles=8,
 scope='read-only positive measure and exact error arithmetic; no physical contraction'),sort_keys=True))
