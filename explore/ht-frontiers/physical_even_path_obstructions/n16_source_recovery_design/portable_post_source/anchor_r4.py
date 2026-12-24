"""Unlaunched: exact r4 high source reconstruction and independent fixed-source anchor."""
import argparse,gzip,hashlib,json,os,tempfile
from fractions import Fraction as F
from itertools import product
from math import comb,lcm,prod
from pathlib import Path
from make_high_recipe import exactrecipe,moments

T1='ht_even_definite_newton_20261221'
DR='ht_all_even_threshold_drift_20261221/tensors'
P='ht_n10_source_taylor_20261221/pure_lambda'
R2='ht_even_r2_four_channel_candidate_20261221/work/production'
R3='ht_r3_source_engineering_20261221/production'
KEYS=('determinantRawA','determinantRawD')
BITS=list(product(range(2),repeat=4))
W13=[prod(comb(13,i) for i in I)*9**(52-sum(I)) for I in product(range(14),repeat=4)]
J=F(prod(range(5,18,2)),2**7)
SZ=17**4

def main():
 p=argparse.ArgumentParser()
 p.add_argument('--shared',type=Path,required=True)
 p.add_argument('--grid',type=Path,required=True)
 p.add_argument('--pinned-inputs',type=Path,required=True)
 p.add_argument('--emit-high',type=Path)
 args=p.parse_args()
 if not __debug__:p.error('assertions required')
 pins={}
 expected=json.loads(args.pinned_inputs.read_text())
 def get(folder,name):
    k=f'{folder}/{name}'
    raw=((args.grid if folder=='grid' else args.shared/folder)/name).read_bytes()
    pins[k]=hashlib.sha256(raw).hexdigest()
    if pins[k]!=expected[k]['sha256']:raise ValueError(f'input hash mismatch: {k}')
    z=json.loads(gzip.decompress(raw) if name.endswith('.gz') else raw)
    if any(z.get(j)!=x for j,x in expected[k]['tags'].items()):raise ValueError(f'input tags mismatch: {k}')
    return z
 N=[get(T1,f'newton{i}.json') for i in range(4)]
 A,D=[list(map(int,N[0][k])) for k in KEYS]
 def aligned(z,k):
    assert z['degree']==16 and z['k']==k and len(z['P'])==SZ
    assert all(z[j]==N[0][j] for j in KEYS)
    return z
 def compact(z):
    assert z['sourceReference']==1000 and len(z['P'])==14**4
    for key,v in [('A0',A),('D1',D)]:
      assert list(map(int,z[key]))==[x*9**sum(i) for x,i in zip(v,BITS)]
    return z
 C={k:compact(get(P,f'source_compact_{k}.json.gz')) for k in range(3,8)}
 R={k:compact(get('ht_n10_limiting_source1_4_20261221',f'source_compact_{k-1}.json.gz')) for k in (3,4)}
 R[5]=compact(get('ht_n10_limiting_source5_20261221','source_compact_0.json.gz'))
 Z6=compact(get('ht_n10_formal_r0_source6_20261221','source_compact_0.json.gz'))
 B={k:aligned(get(DR,f'newtonB{k}.json'),f'B{k}') for k in range(3,7)}
 Q23={(r,k):aligned(get(folder,f'newtonR{r}C{k}.json'),f'R{r}C{k}')
      for r,k,folder in [(2,3,R2),(2,4,R2),(3,3,R3)]}
 low={k:aligned(get('grid',f'newtonR4C{k}.json'),f'R4C{k}') for k in range(3)}
 assert set(expected)==set(pins)
 assert len({z['rawManifestSHA'] for z in low.values()})==1
 rec=exactrecipe()
 staged={}
 def expand(k,raw_parts,compact_parts):
    aligned_parts=[(F(f,int(q['scale'])),q) for f,q in raw_parts]
    beta_parts=[(F(f,int(q['scale'])*9**52),q) for f,q in compact_parts]
    L=lcm(*(x.denominator for x,_ in aligned_parts),*(x.denominator for x,_ in beta_parts))
    v=[0]*SZ
    for c,z in aligned_parts:
      c=int(L*c)
      for j,b in enumerate(z['P']):v[j]+=c*int(b,36)
    base=[0]*14**4
    for c,z in beta_parts:
      c=int(L*c)
      for j,b in enumerate(z['P']):base[j]+=c*W13[j]*int(b,36)
    for n in range(14,17):
      bumped=[0]*(n+1)**4
      offsets=[sum(v*(n+1)**(3-i) for i,v in enumerate(I)) for I in BITS]
      for I,v0 in zip(product(range(n),repeat=4),base):
        if v0:
          j=sum(x*(n+1)**(3-i) for i,x in enumerate(I))
          for h,a in zip(offsets,A):bumped[j+h]+=a*v0
      base=bumped
    ans=[x+y for x,y in zip(v,base,strict=True)]
    staged[k]=(L,ans)
 for k in range(3):
    expand(k,[(F(4**(7-k),10**28),low[k])],[])
 for kk,recipe in rec.items():
    k=int(kk); raw=[]; compact0=[]
    for tag,f in recipe.items():
      f=F(f)
      if tag=='R':
        if k<=5:compact0.append((f/1000**k,R[k]))
        elif k==6:compact0.extend(((f*J/1000**k,C[k]),(-f/1000**k,Z6)))
        else:compact0.append((f*J/1000**k,C[k]))
      elif tag=='B':raw.append((f,B[k]))
      elif tag=='Q1':compact0.append((f*J/1000**k,C[k]))
      else:
        r=int(tag[-1]); raw.append((f*F(r**(7-k),10**28),Q23[r,k]))
    expand(k,raw,compact0)
 old=staged[6]
 expand(6,[],[(4*J/1000**6,C[6]),(F(-3,1000**6),Z6)])
 alternate=staged[6]
 assert all(alternate[0]*x==old[0]*y for x,y in zip(old[1],alternate[1],strict=True)), 'independent degree-one k6 channel'
 staged[6]=old
 mm=moments(7)
 LL=lcm(*(F(w,int(z['scale'])).denominator for w,z in zip((1,3,3,1),N)),
        *((m/L).denominator for m,(L,_) in zip(mm,(staged[k] for k in range(8)))))
 result=[0]*SZ
 for i,(f,z) in enumerate(zip((1,3,3,1),N)):
    aligned(z,i)
    c=int(LL*F(f,int(z['scale'])))
    for j,b in enumerate(z['P']): result[j]+=c*int(b,36)
 for k,(L,coef) in staged.items():
    c=int(LL*mm[k]/L)
    for j,b in enumerate(coef): result[j]+=c*b
 if any(result):raise ValueError('original independent F4+Q4 closure failed')
 exports={}
 if args.emit_high:
    assert args.emit_high.resolve()==args.grid.resolve(), 'write high into the dedicated merged directory only'
    def base36(n):
      if not n:return '0'
      neg=n<0;n=abs(n);s=''
      while n:
        n,r=divmod(n,36); s='0123456789abcdefghijklmnopqrstuvwxyz'[r]+s
      return '-'+s if neg else s
    for k in range(3,8):
      L,vs=staged[k]; f=F(10**28,4**(7-k)*L)
      z=dict(kind='r4-pure-integrated-source',k=f'R4C{k}',degree=16,scale=str(f.denominator),
          determinantRawA=list(map(str,A)),determinantRawD=list(map(str,D)),P=[base36(v*f.numerator) for v in vs],
          denominator='a^(23/2)d^7',definition='10^28 * 4^(-7) * [z^k] Q(4,4z,0)',
          exactAnchorClosure=True,rawManifestSHA=low[0]['rawManifestSHA'])
      b=(json.dumps(z,separators=(',',':'))+'\n').encode()
      name=f'newtonR4C{k}.json';dst=args.emit_high/name
      if dst.exists():
        if dst.read_bytes()!=b:raise ValueError(f'immutable high output mismatch: {name}')
      else:
        with tempfile.NamedTemporaryFile(dir=dst.parent,delete=False) as handle:
          tmp=Path(handle.name);handle.write(b);handle.flush();os.fsync(handle.fileno())
        os.link(tmp,dst);tmp.unlink()
      exports[name]=hashlib.sha256(b).hexdigest()
    fd=os.open(args.emit_high,os.O_RDONLY)
    try:os.fsync(fd)
    finally:os.close(fd)
 print(json.dumps(dict(count=SZ,exact_zero=True,pins=pins,highTensorSHA=exports),sort_keys=True))
if __name__=='__main__':main()
