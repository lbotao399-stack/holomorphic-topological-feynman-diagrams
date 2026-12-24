#!/usr/bin/env python3
"""Exact chord-based refinement of the existing same-focus absolute budget.
Usage: python -B THIS.py EXISTING-ABSOLUTE-BUDGET.py p 8 16 (or 0 8 16).
Do not pass the signed finite-prefix script; the patch targets normtable.
"""
import sys
source_path=sys.argv.pop(1)

def patch(source):
 before=source.index('   for poly,ep in [(p,(9,10,10))')
 after=source.index('   out.append',before)
 block="""   for poly,ep in [(p,(9,10,10)) for p in PU]+[(p,(5,12,6) if focus=="p" else (11,6,6)) for p in PV]:
    G=ichart(poly,X,B)*JAC
    moments=[prim(G*f,Ny) for f in (Y.one,x,y,x*y)]
    corner=[]
    for k in range(Ny+1):
     A0=a+(A-a)*k/Ny
     corner.append([])
     for j in range(Ny+1):
      B0=1-A0+2*A0*QQ(j,Ny)
      corner[-1].append(QQ(1)/(A0**ep[0]*B0**ep[1]*(1+A0+B0)**ep[2]))
    z=QQ(0)
    for k in range(Ny):
     for j in range(Ny):
      I,Ix,Iy,Ixy=(QQ(M[k+1][j+1]-M[k][j+1]-M[k+1][j]+M[k][j],dd) for M,dd in moments)
      qx=Ny*Ix-k*I
      qy=Ny*Iy-j*I
      qxy=Ny**2*Ixy-Ny*j*Ix-Ny*k*Iy+k*j*I
      weights=(I-qx-qy+qxy,qx-qxy,qy-qxy,qxy)
      assert min(weights)>=0
      z+=sum(w*corner[kk][jj] for w,(kk,jj) in zip(weights,((k,j),(k+1,j),(k,j+1),(k+1,j+1))))
    norm.append(z)
"""
 return source[:before]+block+source[after:]+"""
upper=sum(x*y for x,y in zip(u,v))/32
print('rational outward numerator at 10^20 scale',int(upper*10**20)+1,flush=True)
"""

exec(compile(patch(open(source_path).read()),source_path,'exec'))
