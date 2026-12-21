#!/usr/bin/env python3
"""New tapered NN finite prefix with exact Bernstein–Walsh guard; args BASE.py u|v."""
import sys
base,lab,*limit=sys.argv[1:]
assert lab in ('u','v')
source=open(base).read()
taper_m=16;taper_w=8;max_l=taper_m+taper_w-1
target="]+=c*f"
assert source.count(target)==1
source=source.replace(target,"]+=c*f*(1 if l<=%d else QQ(%d-l,%d))"%(taper_m,taper_m+taper_w,taper_w))
a="return (r-x,r+x,b0,B+eb,p0,P+ep,abs(X)+ex,abs(Y)+ey,j+ej)"
b="""# Exact ellipse containing the X disc around the real center.
 q=2**48;ev=QQ(math.isqrt(int(ex*q*q))+1,q);rm=1+2*(ex+ev)
 level=abs(X-1)+abs(X+1)+2*ex
 rho0=rm if level<=rm+1/rm else level
 assert rho0>=1 and rho0+1/rho0>=level
 return (r-x,r+x,b0,B+eb,p0,P+ep,abs(X)+ex,abs(Y)+ey,j+ej,rho0)"""
assert source.count(a)==1
source=source.replace(a,b)
source=source.replace("r,R,b0,b1,p0,p1,z,Y,j=cb","r,R,b0,b1,p0,p1,z,Y,j,rho0=cb")
a="D=QQ(math.factorial(l+m),2**m*math.factorial(m)*math.factorial(l-m)) if regular else bounds_for(l,m,z)"
b="""Dreal=QQ(math.factorial(l+m),2**m*math.factorial(m)*math.factorial(l-m))
  D=Dreal if regular else min(bounds_for(l,m,z),Dreal*rho0**(l-m))"""
assert source.count(a)==1
source=source.replace(a,b)
a="regular=(r,R,B0,R+1,1+r+B0,2*R+2,QQ(1),QQ(1),QQ(1))"
assert source.count(a)==1
source=source.replace(a,a[:-1]+",QQ(1))")
a="XX={'NxN':[QQ(k,8) for k in range(4,17)]}"
assert source.count(a)==1
source=source.replace(a,"XX={'NxN':[QQ(k,32) for k in range(16,21)]+[QQ(k,16) for k in range(11,33)]}")
a="""  C1=centre_bound(tag,c,dc,3*h,dh)
  assert C1 is not None, (I,dc,tag)"""
b="""  C1=[(QQ(k),centre_bound(tag,c,dc,(k+1)*h,dh)) for k in range(2,8)]
  C1=[(k,v) for k,v in C1 if v is not None]
  assert C1, (I,dc,tag)"""
assert source.count(a)==1
source=source.replace(a,b)
a="re=CE*QQ(1,2)**G*sum(w*norm(e,cb) for w,cb in rad)"
b="re=CE*sum(w*min(k**(-G)*norm(e,cb) for k,cb in options) for w,options in rad)"
assert source.count(a)==1
source=source.replace(a,b)
a="for i,I in enumerate(DMS):\n if i<start:continue"
assert source.count(a)==1
assert len(limit)==2
source=source.replace(a,a+"\n if I[0]<QQ("+repr(limit[0])+"):continue\n if I[1]>QQ("+repr(limit[1])+"):break")
sys.argv=[base,str(max_l),"24",lab,"20","NxN","0"]
exec(compile(source,base,'exec'))

