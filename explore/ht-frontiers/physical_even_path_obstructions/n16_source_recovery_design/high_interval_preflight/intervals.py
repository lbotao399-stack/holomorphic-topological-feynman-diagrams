"""Exact R4 high-channel enclosure from existing predecessor interval receipts only."""
from fractions import Fraction as F
import argparse,hashlib,json,sys
from pathlib import Path
from math import comb,factorial,prod
sys.set_int_max_str_digits(0)
ap=argparse.ArgumentParser();ap.add_argument('--prereq-root',required=True,type=Path)
args=ap.parse_args();S=args.prereq_root;p=Path(__file__).resolve().parent
if not __debug__:raise SystemExit('assertions required')
pins=json.loads((p/'receipt_pins.json').read_text())
seen=set()
def get(n):
    b=(S/n).read_bytes()
    assert hashlib.sha256(b).hexdigest()==pins[n],n
    seen.add(n);return json.loads(b)
def ordered(x):
    a,b=map(F,x); assert a<b;return a,b
def add(*xs):return tuple(sum(d) for d in zip(*xs))
def mul(c,x):return tuple(sorted(c*v for v in x))
def sub(x,y):return add(x,mul(-1,y))
def meet(x,y):
    return ordered((max(x[0],y[0]),min(x[1],y[1])))
def radius(x): return (x[1]-x[0])/2
def report(x):return list(map(str,x))
def box(d):return ordered((d['lower'],d['upper']))
P='ht_n10_source_taylor_20261221/pure_lambda/source_polynomial_receipt.json'
L='ht_n10_limiting_source1_4_20261221/limiting_k14_receipt.json'
Bbase='ht_all_even_threshold_drift_20261221/tensors'
R2='ht_even_r2_four_channel_candidate_20261221/work/production'
R3='ht_r3_source_only_release_20261221/part3_receipts'
mkey='.moments.90-95-95-110.json'
U,V=get(P),get(L)
assert U['source_variable']=='t=xi/1000' and len(U['coefficient_intervals'])==8
assert V['physicalLimitingSourcePowers']==[1,2,3,4]
J=F(prod(range(5,18,2)),2**7)
Q1={k:mul(J/1000**k,ordered(U['coefficient_intervals'][k])) for k in range(3,8)}
R={k:mul(F(1,1000**k),ordered(V['coefficient_intervals'][k-1])) for k in (3,4)}
R[5]=mul(F(1,1000**5),ordered(get('ht_n10_limiting_source5_20261221/leading_k5_receipt.json')['coefficient_interval']))
Z6=mul(F(1,1000**6),ordered(get('ht_n10_formal_r0_source6_20261221/formal_source6_receipt.json')['coefficient_interval']))
R[6]=sub(Q1[6],Z6);R[7]=Q1[7]
B={k:box(get(f'{Bbase}/newtonB{k}{mkey}')) for k in range(3,7)}
Q2={k:mul(F(2**(7-k),10**28),box(get(f'{R2}/newtonR2C{k}{mkey}'))) for k in (3,4)}
Q3={3:mul(F(3**4,10**28),box(get(f'{R3}/newtonR3C3{mkey}')))}
assert seen==set(pins)
recipe=json.loads((p/'recipe.json').read_text())['raw_Q4']
out={};boxes={}
for k in range(3,8):
    # R6 = pure r1 coefficient minus independently indexed Z6. Keep this split
    # in the error budget so the genuinely distinct input widths are visible.
    weights={j:F(v) for j,v in recipe[str(k)].items()}
    dat={'R':R[k],'B':B.get(k),'Q1':Q1[k],'Q2':Q2.get(k),'Q3':Q3.get(k)}
    if k==6:
        t=weights.pop('R');weights.update(Q1=t,Z6=-t);dat['Z6']=Z6
    if k==7:
        weights['Q1']=weights.pop('R')
    qscale=F(10**28,4**(7-k))
    errs={tag:radius(mul(qscale*w,dat[tag])) for tag,w in weights.items()}
    direct=add(*(mul(qscale*w,dat[tag]) for tag,w in weights.items()))
    budget='Hermite recipe'
    if k==6:
        alternate=mul(qscale,add(mul(4,Q1[k]),mul(-3,Z6)))
        tight=meet(direct,alternate)
        if radius(tight)<radius(direct):
            budget='intersection with independent finite-count recipe 4Q1,6−3Z6'
        direct=tight
    boxes[k]=direct
    out[str(k)]={'box':report(direct),'uncorrelatedInputHalfWidths':{s:str(v) for s,v in errs.items()},
                 'largestHalfWidth':max(errs,key=errs.get),'method':budget}
def moment(k,w,y):
    # Exact heat shift for sum of eight uniforms divided by four; at y=0
    # avoid removable 0/0 by retaining the pure value.
    if not y:return w**k
    delta=y/4
    return F(factorial(k),factorial(k+8))*sum((-1)**(8-j)*comb(8,j)*(w+j*delta)**(k+8) for j in range(9))/delta**8
samples=[]
for w,y in [(F(0),F(1)),(F(1,4),F(1)),(F(1),F(1)),(F(1),F(0))]:
    weights={k:moment(k,w,y) for k in boxes}
    ans=add(*(mul(weights[k],v) for k,v in boxes.items()))
    samples.append(dict(w=str(w),y=str(y),highOnly=report(ans),heatWeights={k:str(v) for k,v in weights.items()},
        largestChannel=max(boxes,key=lambda k:weights[k]*radius(boxes[k]))))
print(json.dumps(dict(normalization='10^28·4^-7 Q(4,4z,0)',highOnly=True,channels=out,samples=samples),sort_keys=True,indent=2))
