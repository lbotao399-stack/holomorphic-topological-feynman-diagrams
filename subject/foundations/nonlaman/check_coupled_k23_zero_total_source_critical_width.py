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

def atan_box(x,n):
    z=sum((Q((-1)**j,2*j+1)*x**(2*j+1) for j in range(n)),start=Q(0))
    w=z+Q((-1)**n,2*n+1)*x**(2*n+1)
    return min(z,w),max(z,w)
def posmul(a,b):return a[0]*b[0],a[1]*b[1]
lo,hi=atan_box(Q(1,5),24);L,H=atan_box(Q(1,239),24)
p0,p1=16*lo-4*H,16*hi-4*L
p2=(p0*p0,p1*p1)
eta=Q(81,130)
cmin=2*eta*(Q(5,6)-Q(11,24)*eta+(Q(3,64)*eta-Q(1,16))*p2[1])
cmax=2*eta*(Q(5,6)-Q(11,24)*eta+(Q(3,64)*eta-Q(1,16))*p2[0])
N=18
coeffs=[]
for m in range(1,N):
 I,_,J=moments(m)
 B=(((2*m+1)*eta-2*m)*I+eta*eta*J/(2*(2*m+1)))/factorial(2*m)
 coeffs.append(B)
I,_,J=moments(1)
def eval_phi(w):
    pol=sum(cc*w**(2*m+1) for m,cc in enumerate(coeffs,1))
    e=Q(11,4)**(-(-w.numerator//w.denominator))
    err=e*w**(2*N+1)*(I/factorial(2*N-1)+J/(2*factorial(2*N)))
    return cmin*w+pol-err,cmax*w+pol+err
a,b=Q(1,10),Q(5)
assert eval_phi(a)[0]>0 and eval_phi(b)[1]<0
for _ in range(31):
    x=(a+b)/2
    p=eval_phi(x)
    if p[0]>0:a=x
    elif p[1]<0:b=x
    else:raise AssertionError('increase exact coefficient cutoff')
print('w* exact bracket',str(a),str(b),'rounded',float(a),float(b))
print('critical real alpha exact bracket',str(20*a/9),str(20*b/9),
      'rounded',float(20*a/9),float(20*b/9))
