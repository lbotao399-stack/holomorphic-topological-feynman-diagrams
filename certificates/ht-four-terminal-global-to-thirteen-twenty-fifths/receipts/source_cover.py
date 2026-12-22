from pathlib import Path
from fractions import Fraction as F
from itertools import pairwise
from hashlib import sha256
pins={
 'phase18.log':'142059e9d04d48ed2e8cd1c902238265a4830d28767a906ab688ac4f75951e7c',
 'phase12.log':'658db43141764c28511dd5d37a69987c04eb4d575a838747ac2c971a465dad0a',
 'beta_guard.log':'5a11a1113385d7eddeff7c6eb9cea7fb654d6ae4ff7deb8e7c2f162b7a7c0ad4',
}
for name,want in pins.items(): assert sha256(Path(name).read_bytes()).hexdigest()==want
assert Path('beta_guard.log').read_text().splitlines()==['phase 18 exact error budget 50Err<1 passed; exact strict upper numerator 16515 over 1000000','phase 12 exact error budget 50Err<1 passed; exact strict upper numerator 8144 over 1000000']
cover=[]
for ph,n,end in [(18,10,'PASS: all ten finite phase-18 source leaves'),(12,2,'PASS: both remaining high phase-12 source leaves')]:
 s=Path(f'phase{ph}.log').read_text().splitlines()
 assert s[-1]==end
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
assert (1+F(25,26))*F(13,38)==F(51,76)<F(84,125)
print('PASS exact finite source cover at 13/25: twelve closed leaves, both-phase beta guard, shared phase crossover.')
