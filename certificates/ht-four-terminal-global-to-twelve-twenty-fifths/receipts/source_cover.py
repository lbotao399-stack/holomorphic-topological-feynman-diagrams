from pathlib import Path
from fractions import Fraction as F
from itertools import pairwise
from hashlib import sha256
pins={
 'phase18.log':'e35f7cae3330fe1d674b93884084c060a457e309bfb7691eb7fbbdc150628a26',
 'phase12.log':'b22f8da607e783e40b17d8fab25df6cdb07235f5884bb2ac2961660ade268990',
 'beta_guard.log':'c8254d621673c561c19556dcff76753673fc505931409d5665c12c4dce722ee4',
}
for name,want in pins.items(): assert sha256(Path(name).read_bytes()).hexdigest()==want
assert Path('beta_guard.log').read_text().splitlines()==['phase 18 exact error budget 50Err<1 passed; exact strict upper numerator 836570 over 1000000','phase 12 exact error budget 50Err<1 passed; exact strict upper numerator 183342 over 1000000','EXIT 0 TEE 0']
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
assert (1+F(25,26))*F(12,37)==F(306,481)<F(1273,2000)
print('PASS exact finite source cover at 12/25: twelve closed leaves, both-phase beta guard, shared phase crossover.')
