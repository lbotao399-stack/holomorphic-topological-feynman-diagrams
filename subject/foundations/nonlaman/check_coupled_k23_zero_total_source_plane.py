from fractions import Fraction as Q
from math import comb,prod,factorial
def rf(a,n):
    return prod((a+i for i in range(n)),start=Q(1))
def telescoped(a,r,b,s):
    # sum (k+b)_s/(k+a)_r excluding any polynomial part (s<=r-2)
    assert s<=r-2
    residue=[]
    for j in range(r):
        residue.append(rf(b-a-j,s)/prod((Q(i-j) for i in range(r) if i!=j),start=Q(1)))
    assert sum(residue)==0
    return -sum(v*sum((1/(a+i) for i in range(j)),start=Q(0)) for j,v in enumerate(residue))
def moments(m):
    assert m>=1
    I=K=Q(0)
    a=Q(2*m+1,2);r=m+3
    for j in range(m):
        cj=Q(4*(-1)**j*comb(m-1,j),(2*j+1)*(2*j+3))
        b=Q(m+j+3)
        pref=cj*rf(Q(1,2),j+2)/2
        I+=pref*telescoped(a,r,b,m-j)
        K+=pref*telescoped(a,r,b,m-j-1)/2
    J=I/2-(2*m+2)*K
    assert I>0 and K>0 and J>0
    return I,K,J
assert moments(1)==(Q(19,315),Q(2,315),Q(1,210))

assert moments(2)==(Q(79,3465), Q(16,10395), Q(1,462))
assert moments(3)==(Q(8027,675675),Q(398,675675),Q(79,64350))
I2,_,J2=moments(2)
assert (-4*I2/192,5*I2/192,J2/1920)==(-Q(79,166320),Q(79,133056),Q(1,887040))
from math import sqrt,pi,exp,hypot
import numpy as np
from numpy.polynomial.legendre import leggauss
def rule(n): x,w=leggauss(n);return (x+1)/2,w/2
z,u,alpha,beta=.9,.7,.4,.75
R=hypot(u,abs(z));eta=abs(z)**2/R**2
g3=sqrt(pi)/2;g5=3*sqrt(pi)/4
def coeff(m):
    if not m:
        return pi**1.5*u*z.conjugate()/(4*R**3)*(5/6-pi*pi/16+eta*(3*pi*pi/64-11/24))
    I,_,J=moments(m)
    return pi**1.5*u*z**(2*m-1)/(8*R*factorial(2*m))*float((((2*m+1)*eta-2*m)*I+eta**2*J/(2*(2*m+1))))
def finite_series(N):
    return sum(coeff(m)*((beta+alpha/2)**(2*m+2)-(beta-alpha/2)**(2*m+2))/(2*m+2) for m in range(N))
def bound(N):
    I,_,J=moments(1);L=abs(beta)+abs(alpha)/2;X=abs(z)*L
    return pi**1.5*abs(u)*abs(alpha)*L/(8*R*abs(z))*exp(X)*X**(2*N)*(float(I)/factorial(2*N-1)+float(J)/2/factorial(2*N))
def compact_direct(n):
    x,w=rule(n); r,wr=rule(12);theta=pi*x
    s=(1+np.cos(theta))/2
    ws=pi*w*np.sin(theta)/2
    si=s[:,None];sj=s[None,:];d=si-sj
    A=si*(1-si);B=sj*(1-sj); WW=ws[:,None]*ws[None,:]*np.sqrt(A*B)
    bvec=beta+(r-.5)*alpha
    total=0.; c5=0.
    for y,wy in zip(x,w):
        h=y*y;L=1-h;Delta=L*d
        # Angular/projective factor e^{z Delta C}; evaluate uniform original r measure.
        er=np.exp((z*Delta)[:,:,None]*bvec)
        e0=er@wr; e1=er@(wr*bvec); e2=er@(wr*bvec**2)
        for om,wo in zip(x,w):
            O=om*(1-om)
            Q0=om*A+(1-om)*B+h*O*d*d
            a0=g5*u*z.conjugate()**2*Delta*h*O/(2*R**5*Q0**2.5)
            a1=g3*u*z.conjugate()*L*L/(R**3*Q0**1.5)
            a2=-g3*u**3*Delta*L*L/(R**3*Q0**1.5)
            WW2=WW*(2*wy*wo/8)
            total+=alpha*np.sum(WW2*(a0*e0+a1*e1+a2*e2))
            c5+=np.sum(WW2*(a0*(z*Delta)**5/120+a1*(z*Delta)**4/24+a2*(z*Delta)**3/6))
    return total,c5
s=finite_series(9)
for n in [16,32,48,96]:
    direct,c5=compact_direct(n)
    print(n,'finite source',direct,'series',s,'signed error',direct-s,
            'sextic',c5,'exact',coeff(2),'signed error',c5-coeff(2),flush=True)
print('true exact-series tail bound',bound(9),flush=True)
assert abs(direct-s)<2e-6 and abs(c5-coeff(2))<3e-8
z,u,alpha,beta=.7+.4j,.5,.3-.2j,.6+.15j
R=hypot(u,abs(z));eta=abs(z)**2/R**2
s=finite_series(9)
direct,c5=compact_direct(48)
print('complex finite source',direct,'series',s,'error magnitude',abs(direct-s),
      'sextic error magnitude',abs(c5-coeff(2)),'rigorous series tail only',bound(9),flush=True)
assert abs(direct-s)<1e-5 and abs(c5-coeff(2))<1e-7

