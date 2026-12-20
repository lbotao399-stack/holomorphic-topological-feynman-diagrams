#!/usr/bin/env python3
"""Exact weight-18 next-to-top ray for nine independent stars."""
import bz2,hashlib,io,json,re
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as F
import period_external_hoffman_rank_replay as Q
import period_external_hoffman_indecomposable_replay as R
from period_ordinary_simple_pole_Fourier import master,st
import subprocess

def download(n,sz):
 u=f'https://www.nikhef.nl/~form/datamine/mzv/complete/mzv{n}.prc.bz2'
 def fetch(a):
  b=min(a+899999,sz-1)
  r=subprocess.check_output(['curl','-fsSL','--max-time','60','--retry','3','-r',f'{a}-{b}',u])
  assert len(r)==b-a+1,(a,b,len(r))
  return r
 with ThreadPoolExecutor(max_workers=6) as T:return b''.join(T.map(fetch,range(0,sz,900000)))

T={}

n=18
W=master(8,0,1,False)
digest=hashlib.sha256(json.dumps([(k,str(v)) for k,v in sorted(W.items())],separators=(',',':')).encode()).hexdigest()
assert len(W)==2775 and digest=='ffce686c590d352b3e3987296c8fe3a10bb9e00cb3d0a5db575a81a1f69fa7a5'
for m,p,q,factor in [((0),1,0,0),(1,1,0,1),(1,0,1,1)]:
 U=master(8,p,q,bool(m)); assert U=={k:factor*v for k,v in W.items() if factor}
def zvec(v):return Q.linear(*[(c,Q.z(*k)) for k,c in v.items()])
H=[Q.z(*a) for a in Q.hoffman(n)]
D=[zvec(st(a,b)) for j in range(2,n//2+1) for a in Q.hoffman(j) for b in Q.hoffman(n-j)]
E=zvec(W)
raw=download(18,16518881)
assert hashlib.sha256(raw).hexdigest()=='d1ba7d7db9ca3574f51c272c6564e53ec2bbd8eb27b26fe8ce826bebdd08f34a'
need={x for v in H+D+[E] for x in v}
need|={tuple(1-a for a in x[::-1]) for x in need}
pat=re.compile(rb'Fill mzv18\(([^)]*)\)\s*=([\s\S]*)')
with bz2.BZ2File(io.BytesIO(raw)) as stream:
 carry=b''
 while True:
  block=stream.read(1024*1024)
  if not block:break
  rows=(carry+block).split(b';')
  carry=rows.pop()
  for row in rows:
   m=pat.search(row)
   if not m:continue
   x=tuple(map(int,m[1].split(b',')))
   if x in need:T[x]=Q.parse(m[2].translate(None,b' \n\t\r'+bytes((92,))))
assert len(T)==3724
H,D,E=[Q.coords(h,T) for h in H],[Q.coords(d,T) for d in D],Q.coords(E,T)
print('W18 ranks',len(H),R.rank(H),R.rank(D),R.rank(D+[E]),R.rank(H+D+[E]),flush=True)
print('W18 primitive',[(k,c) for k,c in E.items() if all(k not in d for d in D)],flush=True)
print('W18 E',E,flush=True)

assert len(H)==R.rank(H)==R.rank(H+D+[E])==65
assert R.rank(D)==R.rank(D+[E])==57
assert E=={(b'z2^6', b'z3^2'): F(1712815865856, 5005), (b'z2^5', b'z3', b'z5'): F(-2201308102656, 847), (b'z2^4', b'z3', b'z7'): F(-8672182272, 11), (b'z2^3', b'z3^4'): F(637009920, 11), (b'z2^3', b'z3', b'z9'): F(150782312448, 7), (b'z2^3', b'z5', b'z7'): F(-7142473728, 7), (b'z2^2', b'z3^3', b'z5'): F(-4273274880, 11), (b'z2^2', b'z3^2', b'z5z3'): F(-2972712960, 11), (b'z11', b'z2^2', b'z3'): F(-548935114752, 11), (b'z2^2', b'z3', b'z5z3z3'): F(7431782400, 11), (b'z2^2', b'z5', b'z9'): F(-26542080, 1), (b'z2^2', b'z7^2'): F(34920087552, 5), (b'z2', b'z3^3', b'z7'): F(-48306585600, 11), (b'z2', b'z3^2', b'z5^2'): F(-14863564800, 11), (b'z2', b'z3^2', b'z7z3'): F(-11147673600, 11), (b'z2', b'z3', b'z5', b'z5z3'): F(19508428800, 11), (b'z13', b'z2', b'z3'): F(3998331832320, 11), (b'z2', b'z3', b'z7z3z3'): F(3715891200, 11), (b'z2', b'z3', b'z5z5z3'): F(-5202247680, 11), (b'z11', b'z2', b'z5'): F(-125179084800, 1), (b'z2', b'z7', b'z9'): F(261900656640, 1), (b'z3^3', b'z9'): F(121968107520, 11), (b'z3^2', b'z5', b'z7'): F(-175095889920, 11), (b'z3^2', b'z9z3'): F(5986713600, 11), (b'z3', b'z5^3'): F(735989760, 1), (b'z3', b'z5', b'z7z3'): F(-16973660160, 11), (b'z3', b'z5z3', b'z7'): F(-6851174400, 1), (b'z15', b'z3'): F(-5562805305840, 11), (b'z3', b'z9z3z3'): F(3313336320, 11), (b'z3', b'z7z3z5'): F(5741383680, 11), (b'z5^2', b'z5z3'): F(-1021870080, 1), (b'z13', b'z5'): F(222448079808, 1), (b'z5', b'z7z3z3'): F(-2521497600, 1), (b'z5', b'z5z5z3'): F(2821423104, 1), (b'z11', b'z7'): F(-430735728528, 1), (b'z5z3z3', b'z7'): F(5820014592, 1), (b'z9^2',): F(-115070748800, 3), (b'z3^6',): F(216760320, 11), (b'z3^2', b'z6z4z1z1'): F(1857945600, 11), (b'z3', b'z6z4z3z1z1'): F(1857945600, 11)}
