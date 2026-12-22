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
k0,k1=F(14,39),F(29,79)
delta=k1-k0
assert delta==F(25,3081) and (1+zh)*k1==F(1479,2054)<F(721,1000)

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
a0,d0=k0.numerator,k0.denominator
kscale=d0**nk
pa=[a0**i for i in range(nk+1)]
pd=[d0**i for i in range(nk+1)]
norms=[0]*(nk+1)
rows=[[0]*(nx+1) for _ in range(order)]
kmul=[[comb(j,r)*pa[j-r]*pd[nk-j+r] if j>=r else 0 for j in range(nk+1)] for r in range(order)]
assert F(kmul[0][2],kscale)==k0**2 and F(kmul[1][2],kscale)==2*k0
for (i,j),a in A.items():
 norms[j]+=abs(a)
 for r in range(order):
  rows[r][i]+=a*kmul[r][j]
# Common finite density/source partition, excluding the first certified b leaf.
from itertools import pairwise
bs=list(map(F,['26/25','209/200','21/20','211/200','53/50','107/100','27/25','109/100',
               '11/10','9/8','23/20','47/40','6/5']))
assert len(bs)==13 and bs[0]==F(26,25) and bs[-1]==F(6,5)
assert all(a<b for a,b in pairwise(bs))
assert F(5,6)<=1/bs[-1]<=1/bs[0]<=F(25,26)
assert (1+1/bs[0])*k1<F(721,1000)
# The derivative remainder is a uniform absolute bound on 0<=z<=1.
kn,kd=k1.numerator,k1.denominator
remcoef=F(sum(norms[j]*comb(j,order)*kn**(j-order)*kd**(nk-j)
              for j in range(order,nk+1)),S*kd**(nk-order))
rem=remcoef*delta**order
print('common Taylor remainder upper',rem,flush=True)
order_plan=[('26/25','209/200'),('9/8', '23/20'), ('209/200', '21/20'), ('21/20', '211/200'), ('211/200', '53/50'), ('53/50', '107/100'), ('107/100', '27/25'), ('11/10', '9/8'), ('27/25', '109/100'), ('109/100', '11/10')]
ordered=[(F(a),F(b)) for a,b in order_plan]
selected=list(pairwise(bs))[:10]
assert len(selected)==10 and selected[0][0]==F(26,25) and selected[-1][1]==F(23,20)
assert len(ordered)==len(set(ordered))==10 and sorted(ordered)==selected
for a,b in ordered:
 zlo,zhi=1/b,1/a
 lo=[bounds(row,zlo,zhi,kscale*S)[0] for row in rows]
 low=lo[0]+sum(min(F(0),v)*delta**r for r,v in enumerate(lo) if r)-rem
 print('phase18 b leaf',a,b,'normalized source lower',low,flush=True)
 assert low>F(1),(a,b,'inconclusive source enclosure')
print('PASS: all ten finite phase-18 source leaves',flush=True)
