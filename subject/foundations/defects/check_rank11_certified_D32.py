from fractions import Fraction as Q
from math import factorial
import numpy as np, sys, time
assert np.finfo(np.float64).nmant==52 and sys.float_info.rounds==1
def art(x,n=40):
 a=sum(((-1)**i*x**(2*i+1)/Q(2*i+1) for i in range(n)),Q())
 z=x**(2*n+1)/Q(2*n+1)
 return a,a+z
a,A=art(Q(1,5));b,B=art(Q(1,239));pi0,pi1=16*a-4*B,16*A-4*b
def cp(x,n=24):
 a=sum(((-1)**j*x**(2*j)/factorial(2*j) for j in range(n)),Q())
 return a,a+x**(2*n)/factorial(2*n)
def ac(i,n):
 if i==0:return 0,0
 if i==n:return 1,1
 lo=(1-cp(pi0*i/n)[1])/2;hi=(1-cp(pi1*i/n)[0])/2
 return int(lo*2**40)/2**40,(-int(-hi*2**40)+1)/2**40
def calc(n):
 al=np.array([ac(i,n)[0] for i in range(n)]) ; ah=np.array([ac(i+1,n)[1] for i in range(n)])
 a0=al[:,None];a1=ah[:,None];b0=al[None,:];b1=ah[None,:]
 vl=np.arange(n)[:,None,None]/n;vh=vl+1/n
 # convex mixture takes extrema at one v endpoint.
 p0=np.minimum(vl/a1+(1-vl)/b1,vh/a1+(1-vh)/b1)
 q0=np.minimum(vl/(1-a0)+(1-vl)/(1-b0),vh/(1-a0)+(1-vh)/(1-b0))
 # avoid 0*inf by forcing the 0-boundary angle cells' lower G to zero manually.
 za=np.where(a0==0,1,a0);zb=np.where(b0==0,1,b0)
 p1=np.maximum(vl/za+(1-vl)/zb,vh/za+(1-vh)/zb)
 za=np.where(a1==1,0,a1);zb=np.where(b1==1,0,b1)
 q1=np.maximum(vl/(1-za)+(1-vl)/(1-zb),vh/(1-za)+(1-vh)/(1-zb))
 good=(a0>0)&(b0>0)&(a1<1)&(b1<1)
 S0=p0+q0;D0=p0*q0;S1=p1+q1;D1=p1*q1
 wy=np.array([2*(n-j)-1 for j in range(n)],np.int64)
 def acf(t,w):return ((1-w)*(1/w+(1-t)/t)/4,(1-t)*(1-w)**2/(4*w*t))
 def CDF(i):return 10*i**3*n**2-15*i**4*n+6*i**5
 lo=hi=mlo=mhi=0;L=2**23;eps=2**-40
 wlo=np.arange(1,n)[:,None,None,None]/n; whi=np.arange(1,n+1)[:,None,None,None]/n
 for i in range(n):
  t0=i/n;t1=(i+1)/n;WT=CDF(i+1)-CDF(i)
  a,b=acf(t1,whi); y=1/np.sqrt(1+a*S0+b*D0)
  hi+=WT*int(np.dot(wy,np.ceil((1+eps)*L*y).astype(np.int64).sum(axis=(1,2,3))))
  snum=(1-t1)*(1-whi); theta=snum/(t1+snum)
  hm=1/np.sqrt(2*(1+theta))
  mhi+=WT*int(np.dot(wy,np.ceil((1+eps)*L*y*hm).astype(np.int64).sum(axis=(1,2,3))))
  if i:
   a,b=acf(t0,wlo); y=1/np.sqrt(1+a*S1+b*D1)*good
   lo+=WT*int(np.dot(wy[1:],np.floor((1-eps)*L*y).astype(np.int64).sum(axis=(1,2,3))))
   sl=snum[1:]; g=sl/(2*sl+1.25*t1)
   hl=g*np.sqrt(g)/4
   mlo+=WT*int(np.dot(wy[1:],np.floor((1-eps)*L*y*hl).astype(np.int64).sum(axis=(1,2,3))))
 den=n**10*L
 return Q(lo,den),Q(hi,den),Q(mlo,den),Q(mhi,den)
for n in (32,):
 t=time.time();a,b,c,d=calc(n);print(n,a,b,c,d, *map(float,(a/20,b/20,c/b,d/a,(a+2*c)/6480,(b+2*d)/6480)),time.time()-t,flush=True)

assert (a,b,c,d)==(Q(120549532733590594701,590295810358705651712),Q(333677212094715038509,1180591620717411303424),Q(345706461806179835,73786976294838206464),Q(52028981248465748155,295147905179352825856))
assert Q('0.01021094260014')<a/Q(20)<b/Q(20)<Q('0.01413177961961')
assert c/b>Q('0.0165768')
assert Q('0.00003296130315')<(a+2*c)/6480<(b+2*d)/6480<Q('0.00009802433381')
print('Exact D32 integer certificates verified.')
