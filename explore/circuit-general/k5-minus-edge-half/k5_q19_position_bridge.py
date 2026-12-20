#!/usr/bin/env python3
"""Small strict position witness crossing from the first pockets into (1,1,2,7,8)."""
from hashlib import sha256
from pathlib import Path
from k5_q19_first_positive_ten_rows import pos, d, orbit, converges
import sys
body=Path(sys.argv[1]).read_bytes()
assert sha256(body).hexdigest()=="596f14997449cbd3cee8cbd86a25e16d8ab33635eb3c1ebd64204e0991fb1d62"
source,known,target=map(lambda x:tuple(map(int,x)),("1288766667","2288666667","2288756667"))
assert all(orbit(x)==x and converges(x,19) for x in (source,known,target))
assert min(d(source,19))==0
assert tuple(sorted(d(target,19)))==(1,1,2,7,8)
assert b"2288666667" in body.splitlines() and b"2288756667" not in body.splitlines()
assert pos(source,1,0)==((known,1),(target,2))
print("Strict original position row: 2288666667 + 2 * 2288756667 = 0 mod period span")

from collections import Counter
from k5_q19_first_positive_ten_rows import N,POS
v,j=1,0
e=POS[(0,1)]
K=tuple((POS[tuple(sorted((v,k)))],POS[tuple(sorted((j,k)))]) for k in range(5) if k not in (j,v))
full=Counter({source:-3*N+4*source[e]+2*sum(source[r] for r,t in K)})
for r,t in K:
    for u,sgn in ((e,-1),(t,1)):
        b=list(source);b[r]-=1;b[u]+=1;assert converges(b,N)
        full[orbit(tuple(b))]+=sgn*(N-2*source[u]-2)
physical={''.join(map(str,b)):c for b,c in full.items() if c}
assert physical=={'1288766667':-15,'1289765667':2,'1388666667':13,'2288666667':-15,'2288756667':-30}
print("Unprojected strict bridge",sorted(physical.items()))
