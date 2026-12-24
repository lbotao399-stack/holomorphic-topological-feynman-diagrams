#!/usr/bin/env python3
"""Exact support and positive arithmetic audit. --replay freshly evaluates all four blocks."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory
from time import monotonic

P=Path(__file__).parent
ALL='ht_mixed_K5_dominant_pair_allmode_endpoint_active_20261221.cpp'
PURE='ht_mixed_K5_mode0_shared_spare_correlated_active_block_20261221.cpp'
ARCH='ht_mixed_K5_archive_exact_spare_low_modes_correction_20261221.cpp'
TERM='ht_mixed_K5_terminal_stratified_opp_replay_20261221.py'
PINS={
 ALL:'de436a4237797e87f21b7aa1a8ed081c33431315011447a110bce62bf766fd77',
 PURE:'f49034f04525ac8bae69bf028f2eea772d9c063dc558be9cb4a2b53cbd6d6907',
 ARCH:'6d16c2e8dea6afe08972c36a8b5e608663392db8edab9c425aeffcd45a907577',
 TERM:'8ac7f93aeaace016ca957a0d933e33f5394a1fca43e6dca13f5f21cfaa3b8220',
}
cli=argparse.ArgumentParser()
cli.add_argument('--accepted',type=Path,default=P,
    help='directory containing byte-identical copies of the two separately published archived sources')
cli.add_argument('--replay',action='store_true',
    help='compile and cold run the four small matched suppliers sequentially')
a=cli.parse_args()
for p,h in PINS.items():
    path=(P if p in (ALL,PURE) else a.accepted)/p
    assert sha256(path.read_bytes()).hexdigest()==h,(p,'changed source')
O={(i,j,k) for i in (48,64) for j in (48,64) for k in (0,992)}|{(48,48,32)}
A={(i,j,k) for i,j in [(80,80),(80,64),(64,80)] for k in (0,992)}|{(64,64,32),(64,64,960),(48,48,960)}
E={(i,j,k) for i,j in [(48,64),(64,48)] for k in (32,960)}|{(i,j,k) for i,j in [(32,64),(64,32),(32,48),(48,32)] for k in (0,992)}
assert (len(O),len(A),len(E),len(O|A|E))==(9,9,12,30)
# Literal argv published for both retained archive complement and correction.
archive_argv=list(map(int,"48 64 32 48 64 960 64 48 32 64 48 960 32 64 0 32 64 992 64 32 0 64 32 992 32 48 0 32 48 992 48 32 0 48 32 992".split()))
assert len(archive_argv)==36
assert set(zip(archive_argv[0::3],archive_argv[1::3],archive_argv[2::3]))==E
# Independent accepted archive S is not the direct-competitor 8192 grid.
def accepted_axis(n):
    out=[(F(j,n),F(j+1,n)) for j in range(n-1)]
    out += [(1-F(2,n*2**j),1-F(1,n*2**j)) for j in range(1,8)]
    assert out[0][0]==0 and out[-1][-1]==1-F(1,128*n)
    assert all(u[1]==v[0] for u,v in zip(out,out[1:]))
    return len(out)
assert 4*accepted_axis(48)*accepted_axis(64)==15120
# Explicit macro predicate equality to the pinned archived code in i,j,k ranges.
for i in range(0,352,16):
    for j in range(0,352,16):
        for k in range(0,1024,32):
            xa,xb,xc=(i==z for z in (64,48,80))
            ya,yb,yc=(j==z for z in (64,48,80))
            o=((xa or xb) and (ya or yb) and (k<32 or k>=992)) or (xb and yb and 32<=k<64)
            p=(((xc and (yc or ya)) or (xa and yc)) and (k<32 or k>=992)) or (xa and ya and (32<=k<64 or 960<=k<992)) or (xb and yb and 960<=k<992)
            assert o==((i,j,k) in O) and p==((i,j,k) in A)
            e=(i,j,k) in E
            for kept in (False,True):
                assert sum((o,p,e,kept and not(o or p or e),not kept and not(o or p or e)))==1
                assert sum((o,kept and not o,not kept and not o))==1
jobs=[
 ('old9',(64,64,-31),ALL,[64,64,-31,4,128,64,64],'.004463696533623677','8.7255257352166732e-06'),
 ('pure9',(48,48,33),PURE,[4,128,64,64,48,48,33],'.003340164400589060','4.943991959341642e-06'),
 ('pure9',(80,64,-31),PURE,[4,128,64,64,80,64,-31],'.003304041382070273','5.5968775316831758e-06'),
 ('pure9',(80,64,1),PURE,[4,128,64,64,80,64,1],'.003310548013181746','5.5651233501771032e-06'),
]
changed=set()
for group,(i,j,d),src,args,hi,tail in jobs:
    reverse=sorted((-k)%1024 for k in range(d,d+32))
    assert reverse==list(range(reverse[0],reverse[0]+32))
    loc=(i,j,reverse[0])
    assert loc in (O if group=='old9' else A) and loc not in changed
    changed.add(loc)
    # Exhaust all actual fine Cartesian angle index pairs, not just offsets.
    direct={(aa,(aa+k)%1024) for k in range(d,d+32) for aa in range(1024)}
    archive={((bb+k)%1024,bb) for k in reverse for bb in range(1024)}
    assert len(direct)==len(archive)==32768 and direct==archive
    # The K=4 radial subdivision exhausts a 16×16 macro exactly.
    radial={(I,J) for x in range(i,i+16,4) for y in range(j,j+16,4)
                  for I in range(x,x+4) for J in range(y,y+4)}
    assert radial=={(I,J) for I in range(i,i+16) for J in range(j,j+16)}
assert changed=={(64,64,0),(48,48,960),(80,64,0),(80,64,992)}
# Both source's folded theta and psi arrays are the same G=8192, bins=64.
def kept_Fermi():
    e,d=8192//4,8192//4//64
    out=[(j*d,(j+1)*d) for j in range(64-1)]
    while d>1:
        out.append((e-d,e-d//2));d//=2
    bins=[i for l,h in out for i in range(l,h)]
    assert bins==list(range(2047)) # terminal last one-bin strips on each positive folded axis
    return len(out)
assert kept_Fermi()==68
assert 4*kept_Fermi()**2==18496
print('exact mask partition and all four fine initial-pair supports verified')
if a.replay:
    with TemporaryDirectory(prefix='k5-four-public-') as w:
        binaries={s:Path(w)/str(i) for i,s in enumerate((ALL,PURE))}
        for s,b in binaries.items():
            subprocess.run(['g++','-O3','-std=c++17','-fno-fast-math',str(P/s),'-o',str(b)],check=True)
        for group,(i,j,d),source,args,hi,tail in jobs:
            st=monotonic()
            out=subprocess.check_output([str(binaries[source]),*map(str,args)],text=True)
            if source==ALL:
                m=re.search(r'block i=(\d+) j=(\d+) k=(-?\d+).*?spareCells=(\d+) actual interior (\S+) conditional exterior (\S+) total (\S+)',out)
                assert m and tuple(map(int,m.groups()[:3]))==(i,j,d) and int(m[4])==18496
                rtail,val=m[6],m[7]
            else:
                m=re.search(r'mode0 block i=(\d+) j=(\d+) direct-k=(-?\d+)',out)
                n=re.search(r'matched candidate interior=(\S+) tail=(\S+) total=(\S+)',out)
                assert m and n and tuple(map(int,m.groups()))==(i,j,d)
                rtail,val=n[2],n[3]
            assert F(rtail)==F(tail) and F(0)<F(val)<F(hi)
            print(f'{group} {i} {j} {d} printed={val} cap={hi} tail={rtail} elapsed={monotonic()-st:.3f}',flush=True)
else:
    print('numerical charges use standalone cold receipts; use --replay for direct fresh evaluation')
# Public accepted eight unchanged old9 caps and six unchanged pure9 caps.
old8=list(map(F,['.004483937770262','.004402054713950','.004405783780120',
                 '.003908233129759','.003829625337744','.003829746326006',
                 '.003926134076120','.003593483429242']))
pure6=list(map(F,['.003294081729180266','.003272894458838411','.003281677355027417',
                  '.003263831492529670','.003111320764382175','.003129197076109760']))
Aold=sum(old8)+F(jobs[0][4]); Apure=sum(pure6)+sum(F(job[4]) for job in jobs[1:])
assert Aold==F('.036842695096826677') and Apure==F('.029307756671908778')
fixed=sum(map(F,['1.23926978416218','.02859991405618950','.03388437320351078','.00302209298225',
                 '.000117568017020512','.000861444198764','18.75209428870560']))
new=fixed+Aold+Apure
oldpub=fixed+F('.036867173661350')+F('.02940040403935940')
assert oldpub==F('20.124117043026224192')
assert new==F('20.123999917094250247')<F('20.123999917094251')
assert oldpub-new==F('.000117125931973945')
print('old9',Aold,'pure9',Apure,'exact new positive sum',new,'exact decrease',oldpub-new)
