#!/usr/bin/env python3
"""Exact weight-fifteen universal I3 moment."""
from fractions import Fraction as F
import period_external_hoffman_rank_replay as Q
import period_external_hoffman_indecomposable_replay as R
from period_universal_branch_jump_mellin import products,ordinary_vector
Q.FILES={'mzv15.prc.bz2':'737ab40563ec6bcb0e64d7918de69588408c51428600d49a6a0677a355a8c747'}
T=Q.load()
V=ordinary_vector(products(6,(0,1)))
import json,hashlib
assert len(V)==7099 and hashlib.sha256(json.dumps([(k,str(v)) for k,v in sorted(V.items())],separators=(',',':')).encode()).hexdigest()=='6cf5d7158483c797654e63655e2844c1216281fca4bb1b5be7b3241577715592'
E=Q.coords(Q.linear(*[(v,Q.z(*k)) for k,v in V.items()]),T)
assert E=={(b'z2^5', b'z5'): F(36313557368832, 29645), (b'z2^4', b'z7'): F(-53371643904, 1925), (b'z2^3', b'z9'): F(-2724877421568, 245), (b'z11', b'z2^2'): F(2955261687552, 77), (b'z13', b'z2'): F(476604533952, 11), (b'z15',): F(-53556191599536, 385), (b'z2^6', b'z3'): F(-255317999616, 455), (b'z2^3', b'z3^3'): F(-21917122560, 77), (b'z2^2', b'z3^2', b'z5'): F(1022699520, 11), (b'z2^2', b'z3', b'z5z3'): F(4757667840, 11), (b'z2^2', b'z5z3z3'): F(-3682713600, 11), (b'z2', b'z3^2', b'z7'): F(78680678400, 11), (b'z2', b'z3', b'z5^2'): F(26525491200, 11), (b'z2', b'z3', b'z7z3'): F(21946982400, 11), (b'z2', b'z5', b'z5z3'): F(-9667123200, 11), (b'z2', b'z7z3z3'): F(-1841356800, 11), (b'z2', b'z5z5z3'): F(2577899520, 11), (b'z3^2', b'z9'): F(-111429146880, 11), (b'z3', b'z5', b'z7'): F(74674897920, 11), (b'z3', b'z9z3'): F(-25502515200, 11), (b'z5^3',): F(-17077868928, 7), (b'z5', b'z7z3'): F(16536379392, 77), (b'z5z3', b'z7'): F(2272644864, 1), (b'z9z3z3',): F(125867520, 11), (b'z7z3z5',): F(-484382592, 77), (b'z3^5',): F(435456000, 11), (b'z3', b'z6z4z1z1'): F(-6394982400, 11), (b'z6z4z3z1z1',): F(-920678400, 11)}
H=[Q.coords(Q.z(*a),T) for a in Q.hoffman(15)]
D=[Q.coords(Q.P(a,b),T) for j in range(2,8) for a in Q.hoffman(j) for b in Q.hoffman(15-j)]
S=Q.coords(Q.z(15),T)
print('B201 ranks',len(H),R.rank(H),R.rank(D),R.rank(D+[S]),R.rank(D+[S,E]),R.rank(H+D+[S,E]),flush=True)

assert len(H)==R.rank(H)==R.rank(H+D+[S,E])==28
assert R.rank(D)==24 and R.rank(D+[S])==25 and R.rank(D+[S,E])==26
c,d=(b'z9z3z3',),(b'z6z4z3z1z1',)
assert all(c not in v and d not in v for v in D+[S])
assert F(1832,99)*E[d]+F(160,11)*E[c]

