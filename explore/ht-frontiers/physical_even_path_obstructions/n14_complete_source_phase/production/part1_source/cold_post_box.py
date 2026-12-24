"""Read-only cold box acceptance. Does not run any stage of production."""
from fractions import Fraction as F
from pathlib import Path
import hashlib,json,sys
grid=Path(sys.argv[1]); log=Path(sys.argv[2]); shared=Path(sys.argv[3])
here=Path(__file__).resolve().parent
if not __debug__:raise SystemExit('assertions required')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def check_manifest(file,expected):
 rows=[x.split() for x in file.read_text().splitlines()]
 assert len(rows)==len(expected) and {x[1] for x in rows}==set(expected)
 for h,n in rows:assert sha(grid/n)==h,n
 return sha(file)
raw=check_manifest(grid/'tiles.sha256',[f'tile_{i:04d}.jsonl' for i in range(0,10000,16)])
aligned=check_manifest(grid/'directed.sha256',[f'newtonR3C{k}{s}.json' for k in range(4) for s in ('','.json.envelope','.moments.90-95-95-110')])
lines=[]
for l in log.read_text().splitlines():
 if l.startswith('{"kind":"off-grid-passed"'):lines.append(json.loads(l))
assert sorted((z['prime'],z['channel']) for z in lines)==[(p,k) for p in (1000003,1000033) for k in range(4)]
receipt=json.loads((grid/'anchor_closure.log').read_text().splitlines()[-1])
assert receipt['count']==83521 and receipt['exact_zero'] is True
grid_files={f'newtonR3C{k}.json' for k in range(4)}
seen=set()
for n,h in receipt['pins'].items():
 p=Path(n)
 assert not p.is_absolute() and '..' not in p.parts,n
 if p.name in grid_files:
  assert p.name not in seen,n
  seen.add(p.name)
  f=grid/p.name
 else:
  f=shared/p
 assert sha(f)==h,n
assert seen==grid_files
C=[]
for k in range(4):
 name=f'newtonR3C{k}'
 d=json.loads((grid/(name+'.moments.90-95-95-110.json')).read_text())
 assert d['tensorSHA']==sha(grid/(name+'.json')) and d['k']==f'R3C{k}'
 assert d['orders']==[90,95,95,110]
 assert json.loads((grid/(name+'.json.envelope.json')).read_text())['inputSHA']==d['tensorSHA']
 assert d['nodeSHA']==sha(shared/'ht_even_definite_newton_20261221/nodes.json')
 assert d['momentSHA']==sha(shared/'ht_even_definite_newton_20261221/moments-90-95-95-110.npy')
 lo,hi=map(F,(d['lower'],d['upper'])); c=F(d['center']);e=sum(map(F,d['analytic']))+F(d['arithmetic'])
 assert (lo,hi)==(c-e,c+e)
 C.append([str(lo),str(hi)])
H=next(json.loads(l) for l in (here/'high_signs.log').read_text().splitlines() if l.startswith('{"coefficients"'))
for n,h in H['pins'].items():assert sha(shared/n)==h,n
C += [H['coefficients'][str(k)] for k in range(4,8)]
assert all(F(l)<F(h) for l,h in C)
print(json.dumps(dict(coefficients=C,t= '1/3',normalization='10^28 r^-7 Q(r,rz,0)',raw_manifestSHA=raw,directed_manifestSHA=aligned,anchorSHA=sha(grid/'anchor_closure.log'))))
