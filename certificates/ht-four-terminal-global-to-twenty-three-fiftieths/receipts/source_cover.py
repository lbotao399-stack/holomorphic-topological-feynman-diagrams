from pathlib import Path
from fractions import Fraction as F
from itertools import pairwise
from hashlib import sha256
pins={
 'phase18.log':'e9d97314d6b93afc6b3c51e8fc877d08b53801bc29dc12517a2e0ffc4aa6fc5b',
 'phase12.log':'6c97e4d72e82f448cbd6880879888e43e2c5a256c14f1fcb4c6fa064f9e67860',
 'beta_guard.log':'c2dd3418c1944511185f8e2409b069f2475cea968a9125ae0ba2625dee715d5a',
}
for name,want in pins.items(): assert sha256(Path(name).read_bytes()).hexdigest()==want
assert Path('beta_guard.log').read_text().splitlines()==['phase 18 exact error budget 50Err<1 passed; exact strict upper numerator 33312 over 1000000','phase 12 exact error budget 50Err<1 passed; exact strict upper numerator 7301 over 1000000','EXIT 0 TEE 0']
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
assert (1+F(25,26))*F(23,73)==F(1173,1898)<F(31,50)
print('PASS exact finite source cover at 23/50: twelve closed leaves, both-phase beta guard, shared phase crossover.')
