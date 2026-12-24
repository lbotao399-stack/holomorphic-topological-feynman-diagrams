#!/usr/bin/env python3
"""Exact B21 ordinary branch-jump evaluation and arithmetic quotient."""
from fractions import Fraction as F
import hashlib,json
import period_external_hoffman_rank_replay as Q
import period_external_hoffman_indecomposable_replay as R
from period_universal_branch_jump_mellin import products,ordinary_vector
T=Q.load()
import bz2,re,subprocess
U='https://www.nikhef.nl/~form/datamine/mzv/complete/mzv14.prc.bz2'
raw=subprocess.check_output(['curl','-fsSL','--retry','2','--max-time','40','-r','0-171322',U])
assert len(raw)==171323 and hashlib.sha256(raw).hexdigest()=='20ccb929dd9f93953153f9da8af8a0c490d1877bc6ce641e6ba2a55393c1b6fd'
for row in re.finditer(rb'Fill mzv14\(([^)]*)\)\s*=([^;]*);',bz2.decompress(raw)):
 T[tuple(map(int,row[1].split(b',')))]=Q.parse(row[2].translate(None,b' \n\t\r'+bytes((92,))))
V=ordinary_vector(products(6,(1,0)))
digest=hashlib.sha256(json.dumps([(k,str(v)) for k,v in sorted(V.items())],separators=(',',':')).encode()).hexdigest()
assert len(V)==3302 and digest=='0ccbbffdc007c7b2e2112aa6a6d3d53506c60a5a994e14e9dc5ff3627565e103'
E=Q.coords(Q.linear(*[(v,Q.z(*k)) for k,v in V.items()]),T)
assert E=={(b'z2^3', b'z3', b'z5'): F(-5971968, 1), (b'z2^2', b'z3', b'z7'): F(62705664, 5), (b'z2', b'z3', b'z9'): F(470292480, 1), (b'z11', b'z3'): F(-819878436, 1), (b'z2^7',): F(109335829938176, 875875), (b'z2^3', b'z5z3'): F(15925248, 35), (b'z2', b'z5', b'z7'): F(79626240, 1), (b'z2', b'z9z3'): F(13271040, 1), (b'z3^3', b'z5'): F(8709120, 1), (b'z3', b'z5z3z3'): F(10450944, 1), (b'z5', b'z9'): F(-2301371808, 1), (b'z7^2',): F(-1753781794, 1), (b'z11z3',): F(-354162688, 1), (b'z9z5',): F(287731712, 3), (b'z5z3z3z3',): F(3981312, 1)}
H=[Q.coords(Q.z(*a),T) for a in Q.hoffman(14)]
D=[Q.coords(Q.P(a,b),T) for j in range(2,8) for a in Q.hoffman(j) for b in Q.hoffman(14-j)]
assert len(H)==R.rank(H)==R.rank(H+D+[E])==21
assert R.rank(D)==18 and R.rank(D+[E])==19
print('B21 exact ordinary coefficients and indecomposable rank:',E,flush=True)
