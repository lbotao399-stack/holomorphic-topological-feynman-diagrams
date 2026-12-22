from pathlib import Path
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise
import sys
first=Path(sys.argv[1]).read_bytes()
assert sha256(first).hexdigest()=='59c0622a5ecfde9f4a4749d03561c480ad02ef4d4d5d3d8a8bcd3decd47ceb41'
f=first.decode().splitlines()
assert f[-1]=='PASS: strict finite phase-18 source by one-axis Taylor/Bernstein contraction'
ff=F(f[-2].split()[-1]); assert ff>F(1,10**6)
z=[(F(26,25),F(209,200),ff)]
for file,phase,count in [(sys.argv[2],18,9),(sys.argv[3],12,2)]:
 lines=Path(file).read_text().splitlines()
 assert lines[-1]=='EXIT 0 TEE 0'
 assert lines[-2]==('PASS: all nine remaining finite phase-18 source leaves' if phase==18 else 'PASS: both remaining high phase-12 source leaves')
 out=[]
 for l in lines:
  r=l.split()
  if r[:3]==[f'phase{phase}','b','leaf']:
   assert r[5:8]==['normalized','source','lower']
   out.append((F(r[3]),F(r[4]),F(r[8])))
 assert len(out)==count and all(v>F(1,10**6) for a,b,v in out)
 if phase==18:assert max(b for a,b,v in out)==F(23,20)
 else:assert min(a for a,b,v in out)==F(23,20)
 z+=out
edges=list(map(F,['26/25','209/200','21/20','211/200','53/50','107/100','27/25','109/100','11/10','9/8','23/20','47/40','6/5']))
assert sorted((a,b) for a,b,v in z)==list(pairwise(edges))
assert F(17,50)/(1+F(17,50))<=F(7,27)
assert F(7,20)/(1+F(7,20))==F(7,27)
print('PASS: exact twelve closed finite source leaves through 7/20.')
