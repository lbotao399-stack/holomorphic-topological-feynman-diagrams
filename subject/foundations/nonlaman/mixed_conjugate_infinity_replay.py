import numpy as np
from scipy.special import roots_jacobi
def q(n,a,b):
 x,w=roots_jacobi(n,a,b)
 return (1+x)/2,w/2**(a+b+1)
def f(k):
 e=np.exp(k);g=np.expm1(k)/k
 gp=(e-g)/k; gpp=(e-2*gp)/k
 j=g+2*k*gp; jp=3*gp+2*k*gpp
 return g,gp,j,jp
th,wt=q(32,-.5,.5);s,w=q(32,.5,1)
T=(.5+.5*th[:,None]);V=(4-th[:,None]);v=s/T
z=v*V;D=2*v+v*v;k=1+v;k1=k*(z-D)
G,Gp,J,Jp=f(k);I=wt[:,None]*w/T**2/2**.5
ints=lambda E:np.sum(E*I)
C1=-2*ints(G)
C2=-2*ints((1.5*z-2.5*D)*G+k1*Gp)
K2=ints(J)
K3=ints((-.5*z-1.5*D)*J+k1*Jp)
T1=-C1/3+2*K2/3
T2=C2-C1+2*K3/3-4*K2/3
print('T',C1,C2,K2,K3,T1,T2,T2/T1)
p,pw=q(32,1,.5);q_,qw=q(32,-.5,.5);p=p[:,None];Q=(1-p)*q_;S=1-p-Q
M=p+2*Q+3*S; B=p+4*Q+9*S;V=B-M*M
G,Gp,J,Jp=f(M);I=pw[:,None]*qw
C1=ints(G);C2=ints((2.5*M*M-1.5*B)*G-M*V*Gp)
K2=ints(J)/2;K3=ints((.5*B+1.5*M*M)*J-M*V*Jp)/2
S1=C1/3+2*K2/3;S2=C2-2*K3/3
print('S',C1,C2,K2,K3,S1,S2,S2/S1)


assert abs(T1-2*S1)<1e-10 and abs(T2-2*S2)<1e-10
