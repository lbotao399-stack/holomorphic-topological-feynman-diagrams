from pathlib import Path
from fractions import Fraction as F
from hashlib import sha256
d=Path('scaled_density.log').read_bytes()
assert sha256(d).hexdigest()=='441b7b561ec4d095196af1f557654c3f17519b2b64ba99da5171586da29d1e19'
s=d.decode().splitlines()
assert s[-2:]==['PASS: both remaining scaled density leaves to 9/25','EXIT 0 TEE 0']
edges=list(map(F,['7/400','1/40','1/26']))
TL,TH=F(7,20),F(9,25)
assert [tuple(map(F,l.split()[-4:])) for l in s if l.startswith('PASS: scaled density leaf ')]==[(a,b,TL,TH) for a,b in zip(edges,edges[1:])]
for k,sign in [('BC lower ',1),('AC+BC/2 lower ',1),('left slope signed lower ',1),('right slope signed lower ',1),('left height_upper ',-1),('right height_upper ',-1)]:
 a=[F(l[len(k):]) for l in s if l.startswith(k)]
 assert len(a)==2 and all(sign*v>0 for v in a)
p=[l.split() for l in s if l.startswith('P_upper ')]
r=[l.split() for l in s if l.startswith('R_lower ')]
assert len(p)==len(r)==2
for a,b,il,ir in zip(p,r,[201329,174572],[32452,30608]):
 P,L,G,R,H=map(F,(a[1],a[3],a[5],b[1],b[3]))
 assert L-P==G>F(il,10**6) and R-P==H>F(ir,10**6)
l,h=F(25,26),F(393,400)
assert (1+h)*TH/(1+TH)==F(7137,13600)
assert (1+l)*TL/(1+TL)==F(119,234)
assert F(4,7)*(1-l)==F(2,91)
for de,c in [(F(7,400),F(7137,6463)),(F(1,40),F(711,649))]:
 assert (2-de)*TH/(1-(1-de)*TH)==c and 1<c<=F(9,8)
row=Path('scaled_source.log').read_text().splitlines()
assert row[-2:]==['PASS: strict moving positive witness on one cell','EXIT 0']
a=row[-3].split()
assert a[:4]==['source_Q_bounds','119/234','7137/13600','corner_lower']
c,e,m=map(F,(a[4],a[6],a[8]))
assert c-e==m==F(1625305549184203482373,366619619778048000000)>4
print('PASS: exact scaled density leaf ledger and missing positive-source panel.')
