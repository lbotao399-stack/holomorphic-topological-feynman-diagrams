from pathlib import Path
from fractions import Fraction as F
from itertools import pairwise
from hashlib import sha256
pins={
 'phase18.log':'1a13317df9159c238f7a21efdebbddd0bb5f5601b07af0a0e5e0337f1d6c78a2',
 'phase12.log':'8e197bd8c887a47c33026280e1822a4952a691f2209623bbace4bc46d4804a8d',
 'beta_guard.log':'a9e35d32be3837e4f162073159374a0ec2dd97d13ed8eb05894bcaf8ad877d04',
}
for name,want in pins.items(): assert sha256(Path(name).read_bytes()).hexdigest()==want
assert Path('beta_guard.log').read_text().splitlines()==['phase 18 exact error budget 50Err<1 passed; exact strict upper numerator 229080 over 1000000','phase 12 exact error budget 50Err<1 passed; exact strict upper numerator 50205 over 1000000']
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
assert (1+F(25,26))*F(1,3)==F(17,26)<F(131,200)
print('PASS exact finite source cover at 1/2: twelve closed leaves, both-phase beta guard, shared phase crossover.')
