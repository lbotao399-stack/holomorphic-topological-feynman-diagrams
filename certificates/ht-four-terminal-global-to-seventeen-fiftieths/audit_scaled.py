from pathlib import Path
from fractions import Fraction as F
from hashlib import sha256
d=Path('scaled_density.log').read_bytes()
assert sha256(d).hexdigest()=='e19d7aa13f9c0d921a5862eefd93fa284ac864b8bac743bf14e8ae8c84c49d7f'
s=d.decode().splitlines()
assert s[-2:]==['PASS: both remaining scaled density leaves to 17/50','EXIT 0 TEE 0']
edges=list(map(F,['7/400','1/40','1/26']))
TL,TH=F(1001,3000),F(17,50)
assert [tuple(map(F,l.split()[-4:])) for l in s if l.startswith('PASS: scaled density leaf ')]==[(a,b,TL,TH) for a,b in zip(edges,edges[1:])]
for k,sign in [('BC lower ',1),('AC+BC/2 lower ',1),('left slope signed lower ',1),('right slope signed lower ',1),('left height_upper ',-1),('right height_upper ',-1)]:
 a=[F(l[len(k):]) for l in s if l.startswith(k)]
 assert len(a)==2 and all(sign*v>0 for v in a)
p=[l.split() for l in s if l.startswith('P_upper ')]
r=[l.split() for l in s if l.startswith('R_lower ')]
assert len(p)==len(r)==2
for a,b,il,ir in zip(p,r,[211197,184029],[34186,32452]):
 P,L,G,R,H=map(F,(a[1],a[3],a[5],b[1],b[3]))
 assert L-P==G>F(il,10**6) and R-P==H>F(ir,10**6)
l,h=F(33,34),F(393,400)
assert (1+h)*TH/(1+TH)==F(13481,26800)
assert (1+l)*TH/(1+TH)==F(1,2)
assert F(4,7)*(1-l)==F(2,119)
assert 2*TH/(1-TH)-1==F(1,33)
row=Path('scaled_source.log').read_text().splitlines()
assert row[-1]=='PASS: strict moving positive witness on one cell'
a=row[-2].split()
assert a[:4]==['source_Q_bounds','1/2','13481/26800','corner_lower']
c,e,m=map(F,(a[4],a[6],a[8]))
assert c-e==m==F(866527157068806636731,112537718823040000000)>7
print('PASS: exact scaled density leaf ledger and missing positive-source panel.')
