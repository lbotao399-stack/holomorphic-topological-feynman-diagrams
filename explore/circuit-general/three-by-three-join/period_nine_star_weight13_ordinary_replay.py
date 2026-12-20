#!/usr/bin/env python3
"""Ordinary weight-13 MZV descent via rational Euler depth-five table."""
import bz2,re,hashlib,subprocess,sys
from concurrent.futures import ThreadPoolExecutor
from itertools import chain
from collections import Counter
from period_arbitrary_universal_moment_euler_replay import words
from period_six_star_logged_ordinary_mzv_replay import flatten,hvector,mzv,polynomial,coefficients
from fractions import Fraction as F
from functools import lru_cache

URL='https://www.nikhef.nl/~form/datamine/alternating/rational/depth5/alt13r5.prc.bz2'
SIZE=20035057

def download():
    def piece(i):
        end=min(i+6999999,SIZE-1)
        for _ in range(3):
            p=subprocess.run(['curl','-fsSL','--max-time','50','-r',f'{i}-{end}',URL],capture_output=True)
            if p.returncode==0 and len(p.stdout)==end-i+1:return p.stdout
        raise RuntimeError(f'Failed range {i}-{end}: {p.stderr!r}, got {len(p.stdout)}')
    with ThreadPoolExecutor(max_workers=8) as pool:
        return b''.join(pool.map(piece,range(0,SIZE,7000000)))

def load_table(raw):
    assert len(raw)==SIZE
    digest=hashlib.sha256(raw).hexdigest()
    assert digest=='202d4c3159c3cf695ada0c4746218a56be112969d4a2d228f712a100d0963b44'
    print('alt13r5.prc.bz2 sha256:',digest,flush=True)
    src=bz2.decompress(raw)
    rows={}
    for m in re.finditer(rb'Fill alt13r5\(([^)]*)\)\s*=([^;]*);',src):
        w=tuple(map(int,m[1].split(b',')))
        rows[w]=None if m[2].strip()==b'0' else m[2].translate(None,b' \n\t\r'+bytes((92,)))
    assert len(rows)==16812
    print('Finite table rows:',len(rows),flush=True)
    return rows


Q={(5,0):2,(4,1):-5,(3,2):2,(2,3):2,(1,4):-5,(0,5):2}
R=words(4,Q,{(4,1):-6})
B=[polynomial(mzv(11),mzv(2)),mzv(13),polynomial(mzv(2),mzv(3),mzv(5,3)),polynomial(mzv(2),mzv(3),mzv(3),mzv(5)),polynomial(mzv(2),mzv(5,3,3)),
   polynomial(mzv(4),mzv(3),mzv(3),mzv(3)),polynomial(mzv(4),mzv(9)),polynomial(mzv(6),mzv(7)),polynomial(mzv(8),mzv(5)),polynomial(mzv(10),mzv(3)),
   polynomial(mzv(3),mzv(5),mzv(5)),polynomial(mzv(3),mzv(7,3)),polynomial(mzv(3),mzv(3),mzv(7)),polynomial(mzv(5),mzv(5,3)),mzv(5,5,3),mzv(7,3,3)]
raw=open(sys.argv[1],'rb').read() if len(sys.argv)>1 else download()
tab=load_table(raw)
target=hvector(flatten(R),tab)
print('target coordinates',len(target),flush=True)
out=coefficients([hvector(w,tab) for w in B],target)
assert out==[-1214183520,F(386724422412,175),0,0,0,0,F(-1227270528,7),F(141357312,7),F(-269402112,5),-65774592,10222848,7796736,54945216,F(-73944576,5),F(-237769344,175),F(-35339328,7)]
print('Exact weight13 ordinary:',out,flush=True)
