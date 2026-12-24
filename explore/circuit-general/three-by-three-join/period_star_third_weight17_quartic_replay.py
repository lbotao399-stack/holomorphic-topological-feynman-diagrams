#!/usr/bin/env python3
"""Exact primitive check for the quartic third ray at weight seventeen."""
import bz2,hashlib,json,re,subprocess
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as F
import period_external_hoffman_rank_replay as Q
import period_external_hoffman_indecomposable_replay as R
from period_ordinary_simple_pole_Fourier import ordinary,master,st

def download(n,sz):
 u=f'https://www.nikhef.nl/~form/datamine/mzv/complete/mzv{n}.prc.bz2'
 def fetch(a):
  b=min(a+899999,sz-1)
  r=subprocess.check_output(['curl','-fsSL','--max-time','60','--retry','3','-r',f'{a}-{b}',u])
  assert len(r)==b-a+1,(a,b,len(r))
  return r
 with ThreadPoolExecutor(max_workers=6) as T:return b''.join(T.map(fetch,range(0,sz,900000)))

T={}

n=17
V=ordinary([((-1,0,-1,0,6,1,3),'1'),((-1,0,-1,0,6,2,2),'-1')])
W=master(8,0,0,False)
assert len(V)==915 and hashlib.sha256(json.dumps([(k,str(v)) for k,v in sorted(V.items())],separators=(',',':')).encode()).hexdigest()=='f4f109151b32102140feaa632dccfe7e63cd05a598f90373d868d3365d36f5ac'
def zvec(v):return Q.linear(*[(c,Q.z(*k)) for k,c in v.items()])
H=[Q.z(*a) for a in Q.hoffman(n)]
D=[zvec(st(a,b)) for j in range(2,n//2+1) for a in Q.hoffman(j) for b in Q.hoffman(n-j)]
R0=zvec(W); E=zvec(V); Z=Q.z(17)
raw=download(17,5046702)
assert hashlib.sha256(raw).hexdigest()=='f494e25799c8fd02503a4b41ae643a9bb2411eb32aac56d13a2a7fff16d7d918'
need={x for v in H+D+[Z,R0,E] for x in v}
need |= {tuple(1-a for a in x[::-1]) for x in need}
for m in re.finditer(rb'Fill mzv17\(([^)]*)\)\s*=([^;]*);',bz2.decompress(raw)):
 x=tuple(map(int,m[1].split(b',')))
 if x in need:T[x]=Q.parse(m[2].translate(None,b' \n\t\r'+bytes((92,))))
H,D,Z,R0,E=[Q.coords(x,T) for x in H],[Q.coords(x,T) for x in D],Q.coords(Z,T),Q.coords(R0,T),Q.coords(E,T)
print('W17 third-shelf ranks',len(H),R.rank(H),R.rank(D),R.rank(D+[Z]),R.rank(D+[Z,R0]),R.rank(D+[Z,R0,E]),R.rank(H+D+[Z,R0,E]),flush=True)
print('W17 D2 primitive',[(k,c) for k,c in E.items() if all(k not in d for d in D+[Z])],flush=True)
print('W17 D2 full',E,flush=True)

assert len(H)==R.rank(H)==R.rank(H+D+[Z,R0,E])==49
assert R.rank(D)==42 and R.rank(D+[Z])==43 and R.rank(D+[Z,R0])==44 and R.rank(D+[Z,R0,E])==45
assert E=={(b'z2^7', b'z3'): F(3921828446208, 125125), (b'z2^6', b'z5'): F(6419080030699061248, 3709330625), (b'z2^5', b'z7'): F(-34261829172928512, 8152375), (b'z2^4', b'z3^3'): F(-34062336, 25), (b'z2^4', b'z9'): F(-35850185069162496, 3705625), (b'z2^3', b'z3^2', b'z5'): F(382205952, 7), (b'z2^3', b'z3', b'z5z3'): F(-19464192, 5), (b'z11', b'z2^3'): F(95604322534815744, 1037575), (b'z2^3', b'z5z3z3'): F(49545216, 5), (b'z2^2', b'z3^2', b'z7'): F(-1052614656, 5), (b'z2^2', b'z3', b'z5^2'): F(-141115392, 1), (b'z2^2', b'z3', b'z7z3'): F(-26763264, 1), (b'z2^2', b'z5', b'z5z3'): F(-170311680, 1), (b'z13', b'z2^2'): F(156725964889330176, 105875), (b'z2^2', b'z7z3z3'): F(77856768, 1), (b'z2^2', b'z5z5z3'): F(-136249344, 1), (b'z2', b'z3^2', b'z9'): F(-2444636160, 1), (b'z2', b'z3', b'z5', b'z7'): F(-3544104960, 1), (b'z2', b'z3', b'z9z3'): F(-132464640, 1), (b'z2', b'z5^3'): F(-1498116096, 1), (b'z2', b'z5', b'z7z3'): F(-1796161536, 1), (b'z2', b'z5z3', b'z7'): F(-1009704960, 1), (b'z15', b'z2'): F(-14835924320452608, 4235), (b'z2', b'z9z3z3'): F(1241333760, 1), (b'z2', b'z7z3z5'): F(1540694016, 1), (b'z3^4', b'z5'): F(-14561280, 1), (b'z3^3', b'z5z3'): F(-1622016, 1), (b'z11', b'z3^2'): F(4753203264, 1), (b'z3^2', b'z5z3z3'): F(-3096576, 1), (b'z3', b'z5', b'z9'): F(4509957120, 1), (b'z3', b'z7^2'): F(-18809280, 1), (b'z11z3', b'z3'): F(2211840, 1), (b'z5^2', b'z7'): F(-666708191848704, 21175), (b'z5', b'z9z3'): F(-10728826912768, 4235), (b'z5', b'z6z4z1z1'): F(145981440, 1), (b'z7', b'z7z3'): F(-2328307200, 7), (b'z5z3', b'z9'): F(1641940992, 1), (b'z17',): F(93401019460780588, 63525), (b'z11z3z3',): F(-25489419264, 847), (b'z9z5z3',): F(-256105046016, 4235), (b'z9z3z5',): F(-16427938403328, 21175), (b'z7z5z5',): F(120543383840256, 148225), (b'z5z3z3z3z3',): F(-166330368, 1), (b'z6z6z3z1z1',): F(24330240, 1)}
