#!/usr/bin/env python3
"""Exact sector digest and assembly for the W20 first-cut-3 minus first-cut-17 certificate."""
from hashlib import sha256
import json
from period_diagonal_modular_oneside_replay import four_term_sectors
P=2147483647
S=sorted(four_term_sectors(10,False).items(),key=lambda t:sum(t[0][0])+sum(t[0][1]))
H=sha256(json.dumps([(w,str(c)) for w,c in S],separators=(',',':')).encode()).hexdigest()
assert len(S)==220 and H=='1e997c8d2b6374130daa24e9f4f40e2370b21a1564da109b6d6b94e384886af2'
chunks=[(0,20,1994154291),(20,60,1177462530),(60,100,275110807),
        (100,140,754789469),(140,180,419590445),(180,220,1079824558)]
at=0
for lo,hi,c in chunks:
 assert lo==at and lo<hi and 0<=c<P
 at=hi
assert at==220
assert (706652357+1287501934)%P==chunks[0][2]
ann=sum(c for _,_,c in chunks)%P
assert ann==1405964806 and (-ann)%P==741518841
print(H,'first weight 3 then 17 minus reverse, exact nonzero residue',ann)
