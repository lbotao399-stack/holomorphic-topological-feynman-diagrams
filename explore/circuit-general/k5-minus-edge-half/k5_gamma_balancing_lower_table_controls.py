
import csv
from pathlib import Path
from fractions import Fraction as F
from hashlib import sha256
from k5_q15_geometry import orbit,converges

import sys
paths={m:sys.argv[m-2] for m in (3,4,5,6)}
pins={
3:"847dc4e1ef3f6b959a8b6a29bb73195794c9c3883b71c259ec1cc08d21eff8ff",
4:"2367f16b8057524f878c690514f3cbe2567d443163158098a9b28d54e25cf530",
5:"c1374e033e27ff2e6d49e8f94f2791fdbcf83b970dc57e18cb02cad7c48fd53d",
6:"ffc34add543436fc24d13a867d0da60cd75f91aaa2114b6208ac57943f9be450"
}
passed=failed_asym=0
for m,path in paths.items():
 data=Path(path).read_bytes();assert sha256(data).hexdigest()==pins[m]
 T={z[0]:tuple(map(F,z[-2:])) for row in data.decode().splitlines()[1:] for z in (row.split('\t'),)}
 r=F(m-1,m-2);n=2*m+1
 for family,params in (("symmetric",range(1,m//2+1)),("asymmetric",range(2,m))):
  for p in params:
   if family=="symmetric":a=(2,2,m-1,m-1,m-1,p,m+1-p,m-p,p+1,m)
   else:a=(1,3,m-1,m-1,m-1,p,m+2-p,m-p,p,m)
   b=list(a);b[2]+=1;b[3]-=1;b=tuple(b)
   if not (converges(a,n) and converges(b,n)):
    assert family=="asymmetric"
    continue
   u,v=("".join(map(str,orbit(z))) for z in (a,b));A,B=T[u],T[v]
   D=tuple(y-r*x for x,y in zip(A,B))
   if family=="symmetric":assert D==(F(0),F(0));passed+=1
   else:assert D!=(F(0),F(0));failed_asym+=1
   print(family,n,p,u,v,A,B,D,flush=True)
assert (passed,failed_asym)==(8,10)
