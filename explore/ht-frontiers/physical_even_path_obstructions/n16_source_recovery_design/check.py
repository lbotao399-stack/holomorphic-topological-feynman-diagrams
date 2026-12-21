from fractions import Fraction as F
T=F(1,4)
xs=(F(1),F(1,2),F(1,3))
W={
 7:(F(1),),
 6:(F(1),F(1,4)),
 5:(F(15,16),F(3,16),F(1,16)),
 4:(F(21,32),F(3,32),-F(1,32),F(3,8)),
 3:(F(15,64),F(3,128),F(1,256),-F(3,16),F(243,256))}
for k,w in W.items():
 for j in range(8-k):
  values=(F(j==0),F(j==1),*(x**j for x in xs))
  assert sum(a*b for a,b in zip(w,values))==T**j
# X is sum of eight independent U[0,1] divided by four.
mean=8*F(1,2)/4
var=8*F(1,12)/16
m=1000*T+mean
assert (mean,var,m)==(1,F(1,24),251)
# Null basis (z-m), ((z-m)^2-var) in coefficient order c0,c1,c2.
assert -m+m==0
assert (m*m-var)-2*m*m+(m*m+var)==0
# 2x2 projection from null-space to c1,c2 is triangular with unit determinant.
assert 1*1-0*(-2*m)==1
r=4
terms=[2**l for l in range(5)]
for l in range(1,5): terms[l]*=__import__('math').prod(range(r-l+1,r+1))
assert terms==[1,8,48,192,384]
import json
from pathlib import Path
src=Path(__file__).with_name('candidate_unlaunched.cjs').read_text()
mat=json.loads(next(v for v in src.splitlines() if v.startswith('const input=')).split('=',1)[1].rstrip(';'))['C']
def det(M):
 if len(M)==1:return M[0][0]
 return sum((-1)**k*a*det([r[:k]+r[k+1:] for r in M[1:]]) for k,a in enumerate(M[0]) if a)
assert det([[r[j] for j in (1,4,5,6,8,9,10,11)] for r in mat])==1
print("PASS: residual Gram minor +1; every Hermite weight, heat functional/null basis, and new r=4 grouped factors")
