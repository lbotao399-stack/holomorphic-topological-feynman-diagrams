from pathlib import Path
from fractions import Fraction as F
from itertools import pairwise
from hashlib import sha256
pins={
 'phase18.log':'207091099bf5186dea9ea4c42c5f15be286637d57386846503af82a27bb90787',
 'phase12.log':'2bc886d42689ffa8d0e2739172aa9b20e8e9e35e79e4440eaf8aa89ecead3d68',
 'beta_guard.log':'8fa5888a84c1646e58a2df407c268ac2ee8bb1e773c16424b413bd349e130de5',
}
for name,want in pins.items(): assert sha256(Path(name).read_bytes()).hexdigest()==want
assert Path('beta_guard.log').read_text().splitlines()==['phase 18 exact error budget 50Err<1 passed; exact strict upper numerator 599 over 1000000','phase 12 exact error budget 50Err<1 passed; exact strict upper numerator 132 over 1000000','EXIT 0 TEE 0']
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
assert (1+F(25,26))*F(11,36)==F(187,312)<F(3,5)
print('PASS exact finite source cover at 11/25: twelve closed leaves, both-phase beta guard, shared phase crossover.')
