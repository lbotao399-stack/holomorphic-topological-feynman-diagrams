from fractions import Fraction as F
from hashlib import sha256
from math import comb,lcm
from pathlib import Path
import json,sys
P=Path(sys.argv[1]).read_bytes()
assert sha256(P).hexdigest()=='641b1a32b77f2b9779ba59f94c914f49e13aa329f712cfdc89d74818aa2e46e9'
data=json.loads(P)
del P
assert data['phase']==18 and data['degree']==[125,125]
A={tuple(ij):int(c) for ij,c in data['terms']}
assert len(A)==len(data['terms'])==8373 and all(A.values())
S=int(data['scale'])
assert S>0
nx,nk=data['degree']
zl,zh=F(200,209),F(25,26)
k0,k1=F(1,4),F(7,27)
delta=k1-k0
assert delta==F(1,108) and (1+zh)*k1==F(119,234)<F(51,100)

def bounds(a,lo,hi,cscale):
 n=len(a)-1
 den=lcm(lo.denominator,hi.denominator)
 A,B=int(lo*den),int((hi-lo)*den)
 assert A>=0 and B>0
 al=[A**i for i in range(n+1)]
 bl=[B**i for i in range(n+1)]
 dl=[den**i for i in range(n+1)]
 # Ordinary coefficients after z=(A+B*u)/den, scaled by den**n.
 v=[bl[j]*sum(a[i]*comb(i,j)*al[i-j]*dl[n-i] for i in range(j,n+1)) for j in range(n+1)]
 k=[comb(n,j) for j in range(n+1)]
 H=lcm(*k)
 w=[sum(v[j]*(H//k[j])*comb(r,j) for j in range(r+1)) for r in range(n+1)]
 d=cscale*dl[n]*H
 return F(min(w),d),F(max(w),d)

# Unit and displaced interval sanity checks of direct Bernstein conversion.
assert bounds([1,2,3],F(0),F(1),1)==(F(1),F(6))
assert bounds([0,1],F(2,3),F(3,4),1)==(F(2,3),F(3,4))
order=4
kscale=4**nk
powers4=[4**i for i in range(nk+1)]
norms=[0]*(nk+1)
rows=[[0]*(nx+1) for _ in range(order)]
kmul=[[comb(j,r)*powers4[nk-j+r] if j>=r else 0 for j in range(nk+1)] for r in range(order)]
for (i,j),a in A.items():
 norms[j]+=abs(a)
 for r in range(order):
  rows[r][i]+=a*kmul[r][j]
lo=[]
for r,row in enumerate(rows):
 m,M=bounds(row,zl,zh,kscale*S)
 lo.append(m)
 print('Taylor order',r,'lower',m,'upper',M,flush=True)

# If theta=k-k0, bound the 4th-order Taylor remainder by the sum
# of absolute power coefficients times k1**(j-4), with 0<=z<=1.
kn,kd=k1.numerator,k1.denominator
remcoef=F(sum(norms[j]*comb(j,order)*kn**(j-order)*kd**(nk-j)
              for j in range(order,nk+1)),S*kd**(nk-order))
rem=remcoef*delta**order
low=lo[0]+sum(min(F(0),v)*delta**r for r,v in enumerate(lo) if r)-rem
print('Taylor remainder upper',rem,'finite source lower',low,flush=True)
assert low>F(1,10**6)
print('PASS: strict finite phase-18 source by one-axis Taylor/Bernstein contraction',flush=True)
