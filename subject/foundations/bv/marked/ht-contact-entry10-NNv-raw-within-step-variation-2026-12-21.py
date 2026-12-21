#!/usr/bin/env python3
"""Exact NN angular-tail chord refinement.
Usage: python -B THIS.py EXISTING-NN-RANK-WEIGHTED-TAIL.py 4 12.
Each reported bound is the integer outward numerator over 10**20.
"""
import sys
source_path=sys.argv.pop(1)

def patch(source):
 before=source.index('   for poly,ep in')
 after=source.index('   out.append',before)
 head=source[before:source.index('\n',before)]
 block=head+"""
    G=ichart(poly,X,B)*JAC
    moments=[prim(G*f,Ny) for f in (Y.one,x,y,x*y)]
    corner=[]
    for k in range(Ny+1):
     A0=a+(A-a)*k/Ny
     corner.append([])
     for j in range(Ny+1):
      b0=1-A0 if A<=QQ(1,2) else A0-1 if a>=QQ(3,2) else QQ(1,2)
      B0=b0+(1+A0-b0)*QQ(j,Ny)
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
 return (source[:before]+block+source[after:]).replace("G=ichart(poly,X,B)*JAC","G=ichart(poly,X,B)*JAC*X**4").replace("const=A**2*C**2/(32*(2*N+3)*R0)","const=QQ(1)/(32*(2*N+3)*R0)").replace("[-1,6,8,10,12,16,24]","[10,12]").replace("math.nextafter(float(err),math.inf)","int(err*10**20)+1")

source=patch(open(source_path).read())
source=source.replace("[(2,1),(2,0),(1,1),(1,0)]","[(2,0),(1,0)]").replace("[(0,0),(0,1),(1,0),(1,1)]","[(0,0),(1,0)]").replace("norm[:4],norm[4:]","norm[:2],norm[2:]")
source=source.replace("hs=[QQ(i,8) for i in [4,5,6,7,8,9,10,11,12,14,16]]","hs=[QQ(i,16) for i in range(8,33)]")
source=source[:source.index("def bound(N,table):")]+"""
T=normtable(int(sys.argv[1]),int(sys.argv[2]))
ends=[QQ(i) for i in ('1/2','21/16','23/16','3/2','25/16','13/8','27/16','7/4','29/16','15/8','31/16','2')]
out=[]
for lo,hi in zip(ends,ends[1:]):
 z=QQ(0)
 for j,(c,C,nu,nv) in enumerate(T):
  if not(lo<=c and C<=hi):continue
  for a,A,u,v in T[:j+1]:
   z+=sum(up_sqrt((A-a)*(C-c)*xx*yy) for xx,yy in zip(u,nv))/32
 out.append(z)
 print('TV cell',lo,hi,int(z*10**20)+1,flush=True)
raw=sum(out)
lip=sum(v*(b-a)/2 for v,(a,b) in zip(out,zip(ends,ends[1:])))
print('total raw, lip weighted',int(raw*10**20)+1,int(lip*10**20)+1)
"""
exec(compile(source,source_path,'exec'))
