#!/usr/bin/env python3
"""Exact algebraic fixture, not an integration of the actual graph."""
from math import comb,factorial,isqrt
from sympy import Rational as Q, Matrix, zeros
import json

def moment(m,l,a,b,L):
 # v=j+t; expand (v-m/2)^l and integrate t^(m-1+s).
 out=0
 for j in range(m+1):
  A=max(a-j,0); B=max(b-j,0)
  if B==A:continue
  t=sum(comb(l,s)*(j-Q(m,2))**(l-s)*(B**(m+s)-A**(m+s))/Q(m+s) for s in range(l+1))
  out+=(-1)**j*comb(m,j)*t
 return out/(factorial(m-1)*L**l)

y=Q(2,3)
H=Matrix([2,-5,7,-11,0,13,-17,19]) # ascending powers in Z
receipt={}
for m in (4,6):
 L=isqrt(m-1)+1
 x=[Q(j*m,8) for j in range(9)]
 M=Matrix(8,8,lambda j,l:moment(m,l,x[j],x[j+1],L))
 assert M.det()!=0
 bands=M*H
 assert any(a>0 for a in bands) and any(a<0 for a in bands)
 assert M.inv()*bands==H
 mu=[sum(M[:,l]) for l in range(8)]
 assert mu[0]==1 and mu[2]==Q(m,12*L**2) and all(mu[l]==0 for l in (1,3,5,7))
 J=Matrix(8,8,lambda k,l:0 if l<k else Q(factorial(l),factorial(l-k))*mu[l-k]/(y*L)**k)
 W=J*M.inv()
 assert W*M==J and W*bands==J*H
 norms=[sum(abs(v) for v in W[k,:]) for k in range(8)]
 print('m',m,'ceil_sqrt_m',L,'bin_internal_v',','.join(map(str,x[1:-1])))
 print('exact l1 directed gain, k=0…7:', ', '.join(map(str,norms)))
 receipt[str(m)]={'scale':L,'y':str(y),'internal_v_bins':list(map(str,x[1:-1])),
   'moment_matrix':[[str(v) for v in M[j,:]] for j in range(8)],
   'synthetic_band_labels':list(map(str,bands)), 'same_data_derivatives':list(map(str,J*H)),
   'derivative_weights':[[str(v) for v in W[k,:]] for k in range(8)],
   'l1_gains':list(map(str,norms))}
with open('fixture_receipt.json','w') as f:json.dump(receipt,f,indent=2);f.write('\n')
