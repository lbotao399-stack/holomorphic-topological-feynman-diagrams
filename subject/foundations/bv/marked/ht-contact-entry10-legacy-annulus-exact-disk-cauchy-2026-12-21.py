#!/usr/bin/env python3
"""Exact annular Taylor omission improvement using physical determinant bounds."""
from fractions import Fraction as F
from math import isqrt
Q=2**42
def root(x,up=False):
 assert x>=0
 return F(isqrt(int(x*Q*Q))+up,Q)
def mm(a,b,c,d):
 z=(a*c,a*d,b*c,b*d);return min(z),max(z)
def ablo(l,h):
 return min(abs(l),abs(h)) if l*h>0 else F(0)
def stars(r,M=48):
 umax=vmax=F(0)
 for i in range(M):
  c,C=F(2*i,M)-1,F(2*(i+1),M)-1
  B=2*root(1-ablo(c,C)**2,True)
  Z=root(2+2*C,True)
  for j in range(M):
   x,X=F(2*j,M)-1,F(2*(j+1),M)-1
   d=(1+r*r)*x-2*r*C;D=(1+r*r)*X-2*r*c
   qlo=ablo(d,D)**2 + (1-r*r)**2*(1-max(x*x,X*X))
   b=max(1-r,root(root(qlo)))
   re2=1-2*r*mm(c,C,x,X)[1]+r*r*(2*ablo(x,X)**2-1)
   bre=max(1-r,root(max(F(0),(root(qlo)+re2)/2)))
   P=1+r*x+bre
   assert b>0 and P>0
   f=1/(b*P);ip=1/P;jj=Z*ip
   BV=B*(f+1/b**2)
   AV=BV+B*(1+ip)
   c1=4*min(1+r*ip,(2+r)*ip)+r*B*(jj*f+(1+jj)*ip)
   c2=r*(r*B*jj*f+4*ip)
   c3=r*B*ip
   U=(c1*(4+r*BV*B)+c2*(4+AV*B)+c3*(8+4*AV+4*r*BV))*f**2
   V=(4*Z+8*B)/(b*P**2)+r*Z*B**2*(2/(b**2*P**3)+1/(b**3*P**2))
   umax=max(umax,U);vmax=max(vmax,V)
 return umax,vmax
# Avoid logs by upper bounding the integral of (1+lambda)/lambda in small rational pieces.
def tail(r,N,B=12,M=48):
 fullU,fullV=stars(r,M)
 ans=F(0)
 for i in range(B):
  a=F(1,8)+F(7*i,8*B);b=F(1,8)+F(7*(i+1),8*B)
  U,V=stars(r*b,M)
  ans+=(b-a)*(1+1/a)*(U*fullV+V*fullU)
 q=1/(8*r)
 return ans*q**(N+1)/(32*64*(N+3)*(1-q))
if __name__=="__main__":
 for r in [F(1,2),F(9,16),F(5,8),F(11,16),F(3,4)]:
  e=tail(r,10,8,24)
  print(r,'annular same-degree-10 omission upper',int(e*10**20)+1,'over 10^20',flush=True)

