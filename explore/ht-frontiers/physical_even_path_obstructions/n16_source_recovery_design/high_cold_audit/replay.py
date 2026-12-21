"""Cold rational point replay using frozen r1–r3 artifacts. No active r4 file access."""
import argparse,gzip,hashlib,json
from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
from math import comb,prod,factorial
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--prereq-root',type=Path,required=True)
args=p.parse_args()
if not __debug__:p.error('run with Python assertions enabled')
S=args.prereq_root.resolve()
packet=Path(__file__).resolve().parent
recipe=json.loads((packet/'recipe.json').read_bytes())
pins=json.loads((packet/'input_sha256.json').read_bytes())
seen=set()
def pinned(relative):
 if relative not in pins or Path(relative).is_absolute() or '..' in Path(relative).parts:
    raise ValueError(f'unpinned resource: {relative}')
 data=(S/relative).read_bytes()
 if hashlib.sha256(data).hexdigest()!=pins[relative]:
    raise ValueError(f'exact predecessor hash mismatch: {relative}')
 seen.add(relative)
 return data
@lru_cache(None)
def load(folder,name):
 data=pinned(f'{folder}/{name}')
 return json.loads(gzip.decompress(data) if name.endswith('.gz') else data)
def eval_poly(vals,x,side):
    # Independent direct tensor contraction, no shared merger or checker implementation.
    for v in reversed(x):
        w=[v**i for i in range(side)]
        vals=[sum(a*b for a,b in zip(vals[j:j+side],w,strict=True)) for j in range(0,len(vals),side)]
    return vals[0]
def comp(z,x,a,A,D):
    for key,tensor in [('A0',A),('D1',D)]:
        assert [int(v) for v in z[key]]==[v*9**i.bit_count() for i,v in enumerate(tensor)]
    assert z['sourceReference']==1000
    # Multiaxis raw chart u=x/(9+x): after removing (1-u)^13 per axis
    # each factor is choose(13,j)*(x/9)^j; retain common 9^52 separately.
    vals=[int(v,36) for v in z['P']]
    for xx in reversed(x):
        w=[comb(13,j)*xx**j*9**(13-j) for j in range(14)]
        vals=[sum(v*w0 for v,w0 in zip(vals[i:i+14],w,strict=True)) for i in range(0,len(vals),14)]
    return F(a**3*vals[0],int(z['scale'])*9**52)
def raw_family(z,x,A,D):
    assert tuple(map(int,z['determinantRawA']))==A and tuple(map(int,z['determinantRawD']))==D
    assert z['degree']==16
    return F(eval_poly([int(v,36) for v in z['P']],x,17),int(z['scale']))
def moments_explicit(n,N):
    # Generalized Irwin--Hall inclusion–exclusion by endpoint antiderivatives,
    # not convolution of power series or moment recurrence.
    return [F(factorial(k),factorial(k+n))*sum((-1)**(n-j)*comb(n,j)*(1000+j)**(k+n) for j in range(n+1))
       for k in range(N+1)]
def extrapolate(k,r,R,S,q1,q2,q3):
    # Newton interpolation with a double node at zero. Subtract the Hermite
    # jet, divide by t², then build ordinary divided differences.
    if k==7:return R
    t=F(1,r)
    if k==6:return r*R+S
    n=6-k
    xx=[F(1,j) for j in range(1,n+1)]
    yy=[(v*x**(7-k)-R-S*x)/x**2 for v,x in zip([q1,q2,q3][:n],xx,strict=True)]
    for d in range(1,n):
       for j in range(n-1,d-1,-1):yy[j]=(yy[j]-yy[j-1])/(xx[j]-xx[j-d])
    p=yy[-1]
    for j in range(n-2,-1,-1):p=yy[j]+(t-xx[j])*p
    return r**(7-k)*(R+t*S+t*t*p)
T='ht_even_definite_newton_20261221'
D0='ht_all_even_threshold_drift_20261221/tensors'
P='ht_n10_source_taylor_20261221/pure_lambda'
E2='ht_even_r2_four_channel_candidate_20261221/work/production'
E3='ht_r3_source_engineering_20261221/production'
N=[load(T,f'newton{i}.json') for i in range(4)]
A,DD=[tuple(map(int,N[0][k])) for k in ('determinantRawA','determinantRawD')]
qscale1=F(prod(range(5,18,2)),2**7)
m6=moments_explicit(6,7);m8=moments_explicit(8,7)
assert m8==list(map(F,recipe['raw_Q4_anchor_weights']))
assert (m8[1],m8[2]-m8[1]**2)==(1004,F(2,3))
rows=[json.loads(v) for v in pinned('ht_r3_source_only_release_20261221/part1_source/pilot.log').decode().splitlines() if v.startswith('{"p":')]
assert len(rows)==6
for x in sorted({tuple(map(int,z['rawX'])) for z in rows}):
 a,d=(eval_poly(t,x,2) for t in (A,DD))
 rf=lambda z:raw_family(z,x,A,DD)
 cp=lambda z:comp(z,x,a,A,DD)
 q1={k:qscale1*cp(load(P,f'source_compact_{k}.json.gz'))/1000**k for k in range(3,8)}
 q2={k:2**(7-k)*rf(load(E2,f'newtonR2C{k}.json'))/10**28 for k in (3,4)}
 q3={k:3**(7-k)*rf(load(E3,f'newtonR3C{k}.json'))/10**28 for k in range(4)}
 B={k:rf(load(D0,f'newtonB{k}.json')) for k in range(3,7)}
 B[7]=F(0)
 R={k:cp(load('ht_n10_limiting_source1_4_20261221',f'source_compact_{k-1}.json.gz'))/1000**k for k in (3,4)}
 R[5]=cp(load('ht_n10_limiting_source5_20261221','source_compact_0.json.gz'))/1000**5
 Z6=cp(load('ht_n10_formal_r0_source6_20261221','source_compact_0.json.gz'))/1000**6
 R[6]=q1[6]-Z6
 R[7]=q1[7]
 SS={k:B[k]-F(k*(k-1),12)*R[k] for k in range(3,8)}
 assert SS[6]==Z6 # Independent finite and first-jet construction agree.
 for k in range(4,8):
   q3[k]=extrapolate(k,3,R[k],SS[k],q1[k],q2.get(k),None)
 for k in range(3,8):
   w=recipe['raw_Q4'][str(k)]
   dat={'R':R[k],'B':B[k],'Q1':q1[k],'Q2':q2.get(k),'Q3':q3[k]}
   assert extrapolate(k,4,R[k],SS[k],q1[k],q2.get(k),q3[k])==sum(F(v)*dat[j] for j,v in w.items())
 # Exact physical F3+Q3 sum, rather than comparing integrated interval boxes.
 assert sum(m6[k]*q3[k] for k in range(8))+sum(w*rf(N[j]) for j,w in enumerate((1,2,1)))==0
 for row in [v for v in rows if tuple(map(int,v['rawX']))==x]:
    p=row['p']
    for k in range(8):
        v=q3[k]/(a**11*d**7)
        assert v.numerator*pow(v.denominator,-1,p)%p==row['QsqrtA_pure'][k],(x,p,k)
assert set(pins)==seen, sorted(set(pins)-seen)
print('PASS: three frozen r3 widths × two primes × eight channels; exact F3+Q3 at all three; all r4 high formulas via independent interpolation and all V8 heat moments')
