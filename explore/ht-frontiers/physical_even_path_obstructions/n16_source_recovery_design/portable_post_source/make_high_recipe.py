"""Exact interpolation recipe in unscaled c and raw pure Q units. No tensors read."""
from fractions import Fraction as F
import json

W={
7:(F(1),),
6:(F(1),F(1,4)),
5:(F(15,16),F(3,16),F(1,16)),
4:(F(21,32),F(3,32),-F(1,32),F(3,8)),
3:(F(15,64),F(3,128),F(1,256),-F(3,16),F(243,256))}
def exactrecipe():
 out={}
 for k,weights in W.items():
    r,s,*finite=(*weights,*([F(0)]*(max(0,2-len(weights)))))
    for j in range(8-k):
      probes=(F(j==0),F(j==1),*(F(1,n)**j for n in range(1,4)))
      assert sum(a*b for a,b in zip(weights,probes))==F(1,4)**j
    # Normalized pure c_k(t) = 10^28 · t^(7-k) Q_{1/t,k}.
    # R,B below have the shared 10^28 stripped, so R + S + finite
    # are all coefficients in r^-7 Q(r,rz,0) before raw Q4 conversion.
    scale=4**(7-k)
    entry={'R':scale*(r-s*F(k*(k-1),12)), 'B':scale*s}
    entry.update({f'Q{j}':scale*w*F(1,j)**(7-k) for j,w in enumerate(finite,1)})
    out[str(k)]={tag:str(v) for tag,v in entry.items() if v}
 return out

def moments(k):
    from math import comb
    mu=[F(1)]+[F(0)]*k
    for _ in range(8):
      mu=[sum(comb(j,l)*mu[j-l]*F(1,l+1) for l in range(j+1)) for j in range(k+1)]
    return [sum(comb(j,l)*1000**(j-l)*mu[l] for l in range(j+1)) for j in range(k+1)]

if __name__=='__main__':
 print(json.dumps({'raw_Q4':exactrecipe(), 'raw_Q4_anchor_weights':list(map(str,moments(7)))},
                  sort_keys=True,indent=2))
