#!/usr/bin/env python3
"""Ordinary weight-twelve MZV descent via the rational MZV Data Mine table."""
import bz2,re,hashlib,subprocess,sys
from concurrent.futures import ThreadPoolExecutor
from itertools import chain
from collections import Counter
from period_even_dilog_radial_euler_word_replay import exact_bare_words
from period_six_star_logged_ordinary_mzv_replay import flatten,hvector,mzv,polynomial,coefficients
from fractions import Fraction as F
from functools import lru_cache

URL='https://www.nikhef.nl/~form/datamine/alternating/rational/depth4/alt12r4.prc.bz2'
SIZE=734741

def download():
    def piece(i):
        end=min(i+999999,SIZE-1)
        for _ in range(3):
            p=subprocess.run(['curl','-fsSL','--max-time','50','-r',f'{i}-{end}',URL],capture_output=True)
            if p.returncode==0 and len(p.stdout)==end-i+1:return p.stdout
        raise RuntimeError(f'Failed range {i}-{end}: {p.stderr!r}, got {len(p.stdout)}')
    with ThreadPoolExecutor(max_workers=8) as pool:
        return b''.join(pool.map(piece,range(0,SIZE,1000000)))

def load_table(raw):
    assert len(raw)==SIZE
    digest=hashlib.sha256(raw).hexdigest()
    assert digest=='891f4df3744d9cb6469ddcc9c10bafd0bb06bbb65e411294c1f870bfc503504a'
    print('alt12r4.prc.bz2 sha256:',digest,flush=True)
    src=bz2.decompress(raw)
    rows={}
    for m in re.finditer(rb'Fill alt12r4\(([^)]*)\)\s*=([^;]*);',src):
        w=tuple(map(int,m[1].split(b',')))
        rows[w]=None if m[2].strip()==b'0' else m[2].translate(None,b' \n\t\r'+bytes((92,)))
    assert len(rows)==2724
    print('Finite table rows:',len(rows),flush=True)
    return rows


R=exact_bare_words(4,4,24)
tab=load_table(open(sys.argv[1],'rb').read() if len(sys.argv)>1 else download())
assert coefficients([hvector(mzv(12),tab)],hvector(polynomial(mzv(2),mzv(10)),tab))==[F(2275,1382)]
W=hvector(flatten(R),tab)
B=[mzv(12),polynomial(mzv(2),mzv(3),mzv(7)),polynomial(mzv(2),mzv(5),mzv(5)),
   polynomial(mzv(2),mzv(7,3)),polynomial(mzv(4),mzv(3),mzv(5)),
   polynomial(mzv(4),mzv(5,3)),polynomial(mzv(6),mzv(3),mzv(3)),
   polynomial(mzv(3),mzv(9)),polynomial(mzv(3),mzv(3),mzv(3),mzv(3)),
   polynomial(mzv(5),mzv(7)),mzv(6,4,1,1),mzv(9,3)]
c=coefficients([hvector(v,tab) for v in B],W)
assert c==[F(8740548864,691),-4423680,-1548288,-1327104,221184,-663552,995328,1224096,-140544,-3818448,442368,1511424]
print('Ordinary quartic',c,flush=True)
