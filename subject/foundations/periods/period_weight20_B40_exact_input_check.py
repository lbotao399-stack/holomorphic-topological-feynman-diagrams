#!/usr/bin/env python3
"""Check the compact offline exact z17 column and derive the packed modular input."""
import hashlib,json,base64,zlib,struct,sys
from fractions import Fraction as F
from period_diagonal_modular_block_replay import st,hoff,hw
P=2147483647
assert len(sys.argv) in (2,3)
J=zlib.decompress(base64.b64decode(open(sys.argv[1],'rb').read()))
assert hashlib.sha256(J).hexdigest()=='2bfe6f554c41c4fb75d973e48e6003e87c4fa413f363aad1d0ed051e8255cf46'
rows=json.loads(J);assert len(rows)==16384
D={tuple((w>>i)&1 for i in range(16,-1,-1)):F(n,d) for w,n,d in rows}
assert len(D)==16384 and all(k[0]==0 and k[-1]==1 for k in D)
def val(a):
   w=hw(a)
   return D[w if w in D else tuple(1-x for x in w[::-1])]
assert val((17,))==1
assert [val(a) for a in [(7,5,5),(9,3,5),(9,5,3),(11,3,3),(5,3,3,3,3),(6,6,3,1,1)]]==[0]*6
for j in range(2,9):
 for a in hoff(j):
  for b in hoff(17-j):
   assert sum(c*val(w) for w,c in st(a,b))==0
M=b''.join(struct.pack('<II',w,n*pow(d,-1,P)%P) for w,n,d in rows)
assert hashlib.sha256(M).hexdigest()=='3152b378b78d3ebe8792bcb8c7f00bf33da992eb58d24fcaccafae121db48866'
if len(sys.argv)==3:
 with open(sys.argv[2],'wb') as out:out.write(M)
print('Authenticated compact exact W17 column: full lower-product checks passed; modular bytes',len(M))
