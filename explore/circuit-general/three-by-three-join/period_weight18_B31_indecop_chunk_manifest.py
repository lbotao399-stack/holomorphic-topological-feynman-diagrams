#!/usr/bin/env python3
"""Coverage/digest/assembly for exact B(8,I2) commutator. Individual rows are independently replayable."""
import hashlib,json
from period_diagonal_modular_oneside_replay import four_term_sectors
P=2147483647
S=sorted(four_term_sectors(8,True).items(),key=lambda t:sum(t[0][0])+sum(t[0][1]))
H=hashlib.sha256(json.dumps([(w,str(c)) for w,c in S],separators=(',',':')).encode()).hexdigest()
assert len(S)==525 and H=='fc312cc32aba9377fb88f94a4a0ffd542350660500687ef8bfaba9ecd40390f6'
chunks=[[0,40,1252700555],[40,60,717890466],[60,80,903326465],[80,100,823297763],[100,120,822037020],[120,140,1474360579],[140,160,1338103287],[160,180,2072534190],[180,200,123050536],[200,220,1916920776],[220,280,1734007619],[280,340,1833287658],[340,400,216238261],[400,460,814419533],[460,525,236474429]]
# Method switch is at 220: two-sided before, one-sided from 220 to 525.
at=0
for lo,hi,c in chunks:
 assert lo==at and lo<hi and 0<=c<P
 at=hi
assert at==len(S)
v=sum(c for _,_,c in chunks)%P
assert v==1246263608
print(H,'exact final modular residue',v)
