from fractions import Fraction as F
from pathlib import Path
import sys
s=Path(sys.argv[1]).read_text().splitlines()
assert len(s)==6
assert s[-1]=='PASS: strict finite phase-18 source by one-axis Taylor/Bernstein contraction'
z=[r.split() for r in s[:4]]
for n,row in enumerate(z):
 assert row[:4]==['Taylor','order',str(n),'lower'] and row[5]=='upper'
 assert F(row[4])<=F(row[6])
p=s[-2].split()
assert p[:3]==['Taylor','remainder','upper'] and p[4:7]==['finite','source','lower']
rem,low=F(p[3]),F(p[7])
assert F(191,10**6)<rem<F(192,10**6)
dk=F(1001,4001)-F(1,4)
assert low==F(z[0][4])+sum(min(F(0),F(r[4]))*dk**n for n,r in enumerate(z) if n)-rem
assert 1453274<low<1453275
print('PASS exact retained polynomial lower >1453274; remainder <192/10^6.')
