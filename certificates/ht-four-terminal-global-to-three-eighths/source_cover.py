from pathlib import Path
from fractions import Fraction as F
from itertools import pairwise
from hashlib import sha256
pins={
 'phase18.log':'2756dda57e7a1d00be289dda3e02b457622b7c431e9e912ea640f6d1d72a4877',
 'phase12.log':'090c6432acaabd9b7a3525e44531acd5ab9363b90da45eba4fb5dc869bf6f9ab',
 'beta_guard.log':'a7796899d8b1017dfb1e5527f73e6834899ed31f7f50e2039afa860d89475f16',
}
for name,want in pins.items(): assert sha256(Path(name).read_bytes()).hexdigest()==want
assert Path('beta_guard.log').read_text().splitlines()==['phase 18 exact error budget passed','phase 12 exact error budget passed','EXIT 0']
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
 assert len(p)==n and all(v>F(1,10**6) for _,_,v in p)
 if ph==18:assert max(b for a,b,v in p)==F(23,20)
 else:assert min(a for a,b,v in p)==F(23,20)
 cover+=p
edges=list(map(F,['26/25','209/200','21/20','211/200','53/50','107/100',
                '27/25','109/100','11/10','9/8','23/20','47/40','6/5']))
assert sorted((a,b) for a,b,v in cover)==list(pairwise(edges))
assert min(v for a,b,v in cover)>8860
assert (1+F(25,26))*F(3,11)==F(153,286)<F(27,50)
print('PASS exact finite source cover at 3/8: twelve closed leaves, both-phase beta guard, shared phase crossover.')
