from pathlib import Path
from fractions import Fraction as F
from itertools import pairwise
from hashlib import sha256
pins={
 'phase18.log':'8d100308bc84f91e645e0d2e9a80d6dfa66de6d2a911e7941623caa411642c25',
 'phase12.log':'51ccd2106bd0509aa89c45955d9df97832540af68188258f224a8ca7e19f1673',
 'beta_guard.log':'f59003cbcec6bb9587557228b796bcf0aec3e3725caf5362c1d0f71e4e374440',
}
for name,want in pins.items(): assert sha256(Path(name).read_bytes()).hexdigest()==want
assert Path('beta_guard.log').read_text().splitlines()==['phase 18 exact error budget 50Err<1 passed; exact strict upper numerator 77 over 1000000','phase 12 exact error budget 50Err<1 passed; exact strict upper numerator 17 over 1000000','EXIT 0 TEE 0']
cover=[]
for ph,n,end in [(18,10,'PASS: all ten finite phase-18 source leaves'),(12,2,'PASS: both remaining high phase-12 source leaves')]:
 s=Path(f'phase{ph}.log').read_text().splitlines()
 assert s[-2:]==[end,'EXIT 0 TEE 0']
 p=[]
 for line in s:
  w=line.split()
  if w[:3]==[f'phase{ph}','b','leaf']:
   assert w[5:8]==['normalized','source','lower']
   p.append((F(w[3]),F(w[4]),F(w[8])))
 assert len(p)==n and all(v>F(1) for _,_,v in p)
 if ph==18:assert max(b for a,b,v in p)==F(23,20)
 else:assert min(a for a,b,v in p)==F(23,20)
 cover+=p
edges=list(map(F,['26/25','209/200','21/20','211/200','53/50','107/100',
                '27/25','109/100','11/10','9/8','23/20','47/40','6/5']))
assert sorted((a,b) for a,b,v in cover)==list(pairwise(edges))
assert min(v for a,b,v in cover)>1
assert (1+F(25,26))*F(21,71)==F(1071,1846)<F(59,100)
print('PASS exact finite source cover at 21/50: twelve closed leaves, both-phase beta guard, shared phase crossover.')
