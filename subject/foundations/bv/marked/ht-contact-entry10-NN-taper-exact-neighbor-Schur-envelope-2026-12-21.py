#!/usr/bin/env python3
"""Independent NN tapered harmonic tail; args BASE_NN_RANK_WEIGHTED_TAIL.py 4 12."""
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


def tapered(source):
 source=patch(source)
 source=source.replace("[(2,1),(2,0),(1,1),(1,0)]","[(2,0),(1,0)]").replace("[(0,0),(0,1),(1,0),(1,1)]","[(0,0),(1,0)]").replace("norm[:4],norm[4:]","norm[:2],norm[2:]")
 s=source.index("def bound(N,table):")
 return source[:s]+"""def bound(m,W,table):
 grid=512
 def taper(l):return min(QQ(1),max(QQ(0),QQ(l-m,W)))
 def beta(lo,hi):
  plus=minus=QQ(0)
  for l in range(m,m+W+1):
   x,y=taper(l),taper(l+1)
   delta=y-x;z=QQ(2*l+1,2*l+3)
   w=QQ(2*m+1,2*l+1)*hi**(l-m)
   plus=max(plus,w*hi*abs(-delta+(1-z)*y))
   minus=max(minus,w*max(abs(z*t*t*y-x) for t in (lo,hi)))
  return plus+minus
 def phi(t):return t**(m+1)/(m+1)+t**(m-1)/(m-1)
 def ceil(x):return QQ(int(x*10**24)+1,10**24)
 BS=[ceil(beta(QQ(i,grid),QQ(i+1,grid))) for i in range(grid)]
 PR=[QQ(0)]
 for i,b in enumerate(BS): PR.append(PR[-1]+b*(phi(QQ(i+1,grid))-phi(QQ(i,grid))))
 def cum(x):
  if x==1:return PR[-1]
  i=int(x*grid)
  return PR[i]+BS[i]*(phi(x)-phi(QQ(i,grid)))
 z=QQ(0)
 for a,A,u,v in table:
  for c,C,up0,vp0 in table:
   lam=min(QQ(1),A/c,C/a)
   lamlo=min(a/C,c/A)
   qmax=lam**m*beta(lamlo,lam)
   h=cum(lam)-cum(lamlo)
   mass0=min((C-c)*qmax,A*h)
   mass1=min((A-a)*qmax,C*h)
   const=QQ(1)/(32*(2*m+1))
   z+=const*sum(up_sqrt(uu*vv*mass0*mass1) for uu,vv in zip(u,vp0))
 return z
T=normtable(int(sys.argv[1]),int(sys.argv[2]))
for m,W in [(16,8),(20,10)]:
 err=bound(m,W,T)
 print('optimized taper interval tail m,W',m,W,'outward 10^20 numerator',int(err*10**20)+1,flush=True)
"""

exec(compile(tapered(open(source_path).read()),source_path,'exec'))

