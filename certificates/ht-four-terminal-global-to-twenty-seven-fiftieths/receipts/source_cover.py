from pathlib import Path
from fractions import Fraction as F
from itertools import pairwise
from hashlib import sha256
pins={
 'phase18.log':'a8dd5e805c253f8ec3a400e36c8083b78fc189b31b928c1f6e0a37df1631c8e4',
 'phase12.log':'beccf2e4399c4d569378543b79318ea366de8c17a9d5cd0db107bc94113c4d3c',
 'beta_guard.log':'9c307f7098c31b335f53ff9963da23b252b114b92e7630c4319a00b0f73fe390',
}
for name,want in pins.items(): assert sha256(Path(name).read_bytes()).hexdigest()==want
assert Path('beta_guard.log').read_text().splitlines()==['phase 18 exact error budget 50Err<1 passed; exact strict upper numerator 299303 over 1000000','phase 12 exact error budget 50Err<1 passed; exact strict upper numerator 147589 over 1000000']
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
assert (1+F(25,26))*F(27,77)==F(1377,2002)<F(86,125)
print('PASS exact finite source cover at 27/50: twelve closed leaves, both-phase beta guard, shared phase crossover.')
