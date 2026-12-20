#!/usr/bin/env python3
"""Check the compact offline exact z15 column and derive the packed modular input."""
import hashlib,json,base64,zlib,struct,sys
from fractions import Fraction as F
from period_diagonal_modular_block_replay import st,hoff,hw
P=2147483647
assert len(sys.argv) in (2,3)
J=zlib.decompress(base64.b64decode(open(sys.argv[1],'rb').read()))
assert hashlib.sha256(J).hexdigest()=='27bbaac8b519517b79d47623809ad7ccddbd373909378bbdf277eab477067e83'
rows=json.loads(J);assert len(rows)==4096
D={tuple((w>>i)&1 for i in range(14,-1,-1)):F(n,d) for w,n,d in rows}
assert len(D)==4096 and all(k[0]==0 and k[-1]==1 for k in D)
def val(a):
   w=hw(a)
   return D[w if w in D else tuple(1-x for x in w[::-1])]
assert val((15,))==1
for j in range(2,8):
 for a in hoff(j):
  for b in hoff(15-j):
   assert sum(c*val(w) for w,c in st(a,b))==0
M=b''.join(struct.pack('<II',w,n*pow(d,-1,P)%P) for w,n,d in rows)
assert hashlib.sha256(M).hexdigest()=='77d3c73da0e253ac36aed5c06d3f408dbdec33d40f4812013c9c1a0d015c7ac0'
if len(sys.argv)==3:
 with open(sys.argv[2],'wb') as out:out.write(M)
print('Authenticated compact exact W15 column: full lower-product checks passed; modular bytes',len(M))
