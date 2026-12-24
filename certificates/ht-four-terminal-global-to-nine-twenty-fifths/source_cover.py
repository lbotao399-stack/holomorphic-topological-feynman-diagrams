from pathlib import Path
from fractions import Fraction as F
from itertools import pairwise
from hashlib import sha256
pins={
 'first18.log':'38b76b41970d1acf65ff77bb2e6a3e7b5339767dedd8d98b8bf8e043b9502dbe',
 'remaining18.log':'39df8ae1cafb56715f5c0e7e0e96c2ac892f8dee3fcb1bf62afa8ee67c374d4b',
 'high12.log':'89f07e57aebfce16b7efde36abbb058025ef5ee708f316a89992a470b036acf2',
 'guard18.log':'5136e9b0aa5448c70e11423ae7f5e07d734aea303a7e030d94654391337fc818',
 'guard12.log':'25174910194c7b33e9d700ef85f4feb1b99f9874f3736a938352878bac17105d',
}
for name,want in pins.items(): assert sha256(Path(name).read_bytes()).hexdigest()==want
for ph in (18,12): assert Path(f'guard{ph}.log').read_text().splitlines()==[f'phase {ph} exact error budget passed','EXIT 0']
first=Path('first18.log').read_text().splitlines()
assert first[-2:]==['PASS: strict finite phase-18 source by one-axis Taylor/Bernstein contraction','EXIT 0']
v=F(first[-3].split()[-1]);assert v>1219052
cover=[(F(26,25),F(209,200),v)]
for ph,name,n,end in [(18,'remaining18.log',9,'PASS: all nine remaining finite phase-18 source leaves'),(12,'high12.log',2,'PASS: both remaining high phase-12 source leaves')]:
 s=Path(name).read_text().splitlines()
 assert s[-2:]==[end,'EXIT 0']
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
assert min(v for a,b,v in cover)>9946
assert (1+F(25,26))*F(9,34)==F(459,884)<F(13,25)
print('PASS exact finite source cover: twelve closed leaves, applicable beta guards, shared phase crossover.')
