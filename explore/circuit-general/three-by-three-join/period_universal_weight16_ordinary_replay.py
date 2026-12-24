#!/usr/bin/env python3
"""Exact ordinary square Mellin and weight-16 quotient for B30."""
from fractions import Fraction as F
import bz2,hashlib,re,json
import period_external_hoffman_rank_replay as Q
import period_external_hoffman_indecomposable_replay as R
from period_universal_branch_jump_mellin import products,ordinary_vector
T=Q.load()
import hashlib,subprocess
from concurrent.futures import ThreadPoolExecutor
def download(n,sz):
 u=f'https://www.nikhef.nl/~form/datamine/mzv/complete/mzv{n}.prc.bz2'
 def fetch(a):
  b=min(a+899999,sz-1)
  r=subprocess.check_output(['curl','-fsSL','--max-time','60','--retry','3','-r',f'{a}-{b}',u])
  assert len(r)==b-a+1,(a,b,len(r))
  return r
 with ThreadPoolExecutor(max_workers=6) as T:return b''.join(T.map(fetch,range(0,sz,900000)))

V=ordinary_vector(products(8,(0,0)))
digest=hashlib.sha256(json.dumps([(k,str(v)) for k,v in sorted(V.items())],separators=(',',':')).encode()).hexdigest()
assert len(V)==9894 and digest=='13fb9885572551c0f8ed745936d66c85d21834b63d49207fd35a86465c377d95'
E=Q.coords(Q.linear(*[(v,Q.z(*k)) for k,v in V.items()]),T)
assert E=={(b'z2^8',): F(269919784280037408768, 9008374375), (b'z2^5', b'z3^2'): F(81489494016, 121), (b'z2^4', b'z3', b'z5'): F(67108995072, 11), (b'z2^4', b'z5z3'): F(150995238912, 275), (b'z2^3', b'z3', b'z7'): F(1206613573632, 77), (b'z2^3', b'z5^2'): F(-329267773440, 77), (b'z2^3', b'z7z3'): F(-72668233728, 77), (b'z2^2', b'z3', b'z9'): F(-5581135872, 1), (b'z2^2', b'z5', b'z7'): F(-8761076342784, 55), (b'z2^2', b'z9z3'): F(-21909749760, 1), (b'z11', b'z2', b'z3'): F(-6653326417920, 11), (b'z2', b'z5', b'z9'): F(-33044579389440, 11), (b'z2', b'z7^2'): F(-20239987415040, 11), (b'z11z3', b'z2'): F(-481670737920, 1), (b'z13', b'z3'): F(48803683936608, 55), (b'z11', b'z5'): F(38801088356256, 11), (b'z7', b'z9'): F(409548675170880, 121), (b'z13z3',): F(5988297703680, 11), (b'z11z5',): F(-7669867864320, 121), (b'z2', b'z9z5'): F(1178011607040, 11), (b'z3^3', b'z7'): F(-16311214080, 11), (b'z3^2', b'z5^2'): F(-27962081280, 11), (b'z3^2', b'z7z3'): F(6990520320, 11), (b'z3', b'z7z3z3'): F(31668019200, 11), (b'z3', b'z5z5z3'): F(-183570333696, 55), (b'z5', b'z5z3z3'): F(-43178655744, 11), (b'z7z3z3z3',): F(-115302113280, 11), (b'z5z5z3z3',): F(123666186240, 11), (b'z8z6z1z1',): F(48933642240, 11), (b'z3', b'z5', b'z5z3'): F(585252864, 1)}
H=[Q.coords(Q.z(*a),T) for a in Q.hoffman(16)]
D=[Q.coords(Q.P(a,b),T) for j in range(2,9) for a in Q.hoffman(j) for b in Q.hoffman(16-j)]
assert len(H)==R.rank(H)==R.rank(H+D+[E])==37
assert R.rank(D)==32 and R.rank(D+[E])==33
print('B30 exact ordinary coefficients and indecomposable rank:',E,flush=True)

