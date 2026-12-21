from itertools import product,combinations_with_replacement
from collections import Counter
from hashlib import sha256
from base64 import b64encode
from zlib import compress
from k5_q15_geometry import E,INC,orbit,converges
n=19;m=9
def tri(s):
 for a,b in product(range(1,10),repeat=2):
  c=s-a-b
  if 1<=c<=9:yield (a,b,c)
def set_of(k,z):
 U=set()
 for a in range(1,min(9,8-k-z)+1):
  s=19-k-a;t=19-z-a;u=19+k+z+a
  for X in combinations_with_replacement(range(1,10),3):
   if sum(X)!=s:continue
   for Y in tri(t):
    for Z in tri(u):
     # Vertices 0,1 are the two nonpositive vertices, the other three are positive.
     q=(a,)+X+Y+Z
     if not converges(q,n):continue
     ds=tuple(sum(q[j] for j in I)-n for I in INC)
     assert ds[:2]==(-k,-z)
     if min(ds[2:])>0:U.add(orbit(q))
 return U
seeds={}
for k,z in ((1,0),(2,0),(2,1)):
 U=set_of(k,z)
 assert len(U)=={(1,0):14185,(2,0):7937,(2,1):4152}[k,z]
 d=''.join(''.join(map(str,a))+'\n' for a in sorted(U))
 seeds[k,z]=U
 print("ALTERNATE",k,z,len(U),sha256(d.encode()).hexdigest(),flush=True)
for z,U in ((0,seeds[1,0]|seeds[2,0]),(1,seeds[2,1])):
 d=''.join(''.join(map(str,a))+'\n' for a in sorted(U))
 s=b64encode(compress(d.encode(),9)).decode();print("BEGIN_ALT",z,len(s),len(U),sha256(d.encode()).hexdigest(),flush=True)
 for j in range(0,len(s),16000):print("ALT",z,j//16000,s[j:j+16000],flush=True)
