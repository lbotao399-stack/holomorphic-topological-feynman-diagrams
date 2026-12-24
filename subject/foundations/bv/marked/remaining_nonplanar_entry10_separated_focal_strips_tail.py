from fractions import Fraction as F
import math
def exact_bound(ma,Ma):
 a,A=ma;b,B=Ma
 P=1+a+b;PP=1+A+B
 k=2; j=F(2)/P; wb=1/(b*P)+1/b**2
 SS=2*(1+A/P+A*A*wb);QQq=2*A*wb
 gl=2*A*A*j/(b*P)+2/P+4*(1-1/PP)
 gq=2*A*j/(b*P)+4/P;ge=2/P
 U=(gl*(4+2*QQq)+gq*(4+2*SS)+ge*(8+4*SS+4*QQq))/(a*b*b*P*P)
 VL=(j*(4+2*QQq)+2*gq+4*ge)/(a*a*b*P)
 VV=((1+A*j)*(4+4*A+2*SS+2*A*QQq)+A*(2*gl+2*A*gq+4*(1+A)*ge))/(a*b**4*P)
 return U,VL,VV
def abs_M(a,b,mode):
 a0,a1=a;b0,b1=b
 cases=[]
 if a0<=b1:
  U,V0,VP=exact_bound(a,b)
  cases.append(U if mode[0]=='v' else VP if mode[1]=='p' else V0)
 if b0<=a1:
  U,V0,VP=exact_bound(b,a)
  cases.append(U if mode[0]=='v' else V0 if mode[1]=='p' else VP)
 d=max(cases)
 ori=b0 if mode[1]=='p' else a0
 if ori>=2:d=min(d,F(2650 if mode[0]=='v' else 143)/ori**5)
 if mode=='u0':return 8352*a1*d
 if mode=='v0':return 504*a1*a1*d
 if mode=='up':return 8352*(F(5,2)+a1)*d
 return 3456*b1*(F(5,2)+a1)*d
def tail(mode,N,M=16):
 sf=(mode[1]=='p');rad=1 if sf else 2 if mode[0]=='u' else 0
 ends=list(map(F,['1/8','1/4','1/2','7/8','1','9/8','3/2','2','3','5','9','17','33','63' if sf else '64']))
 if sf:ends.append(F(65))
 ans=F(0)
 # For pointwise bounds the normalized analytic prefactor is ab/64 after sphere measures;
 # M includes the analytic normal ratio and remaining source.
 for ax,bx in zip(ends,ends[1:]):
  def lo(x):
   if bx<=F(7,8):return 1-x
   if ax>=F(9,8):return x-1
   return F(1,8)
  def hi(x):return F(64) if sf and ax>=63 else 1+x
  for i in range(M):
   a,A=ax+(bx-ax)*i/M,ax+(bx-ax)*(i+1)/M
   maxjac=(bx-ax)*max(hi(a)-lo(a),hi(A)-lo(A))/M**2
   for j in range(M):
    vals=[lo(x)+(hi(x)-lo(x))*F(y,M) for x in [a,A] for y in [j,j+1]]
    b,B=min(vals),max(vals)
    m=abs_M((a,A),(b,B),mode)
    T=min(F(1,8),A/8)
    ans+=maxjac*A*B*m*T**(rad+1)/64
 return ans*F(1,4)**(N+1)/(N+rad+2)/F(3,4)
if __name__=='__main__':
 import sys
 n=int(sys.argv[1]);m=int(sys.argv[2])
 for k in ('u0','v0','up','vp'):
  print(k,n,m,math.nextafter(float(tail(k,n,m)),math.inf),flush=True)
