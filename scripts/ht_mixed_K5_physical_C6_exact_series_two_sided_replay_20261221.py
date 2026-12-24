from fractions import Fraction as Q

def atan_bracket(inv,n):
    s=sum((Q((-1)**k,(2*k+1)*inv**(2*k+1)) for k in range(n)),Q())
    nx=Q((-1)**n,(2*n+1)*inv**(2*n+1))
    return min(s,s+nx),max(s,s+nx)

def log2_bracket(n):
    s=2*sum((Q(1,(2*k+1)*3**(2*k+1)) for k in range(n)),Q())
    nx=Q(2,(2*n+1)*3**(2*n+1))
    return s,s+nx*Q(9,8)

a,aa=atan_bracket(5,24)
b,bb=atan_bracket(239,12)
pi_lo,pi_hi=16*a-4*bb,16*aa-4*b
l_lo,l_hi=log2_bracket(30)
N=256
c,total=Q(1),Q()
for k in range(N+1):
    total+=c*(Q(1,2*k+2)+Q(1,2*k+3))
    if k<N:
        c*=Q((2*k-1)**2,4*(k+1)**2)
s_lo,s_hi=total+c/3*Q(2*N-1,2*N+5)**3,total+c/3
u=Q(37,36)-Q(3,8)*l_hi+Q(2,3)*s_lo
v=Q(37,36)-Q(3,8)*l_lo+Q(2,3)*s_hi
assert u>0
lo,hi=pi_lo*pi_lo*u,pi_hi*pi_hi*v
scale=10**12
L=(scale*lo.numerator)//lo.denominator
U=-((-scale*hi.numerator)//hi.denominator)
def fmt(n): return f"{n//scale}.{n%scale:012d}"
print("N =",N,"decimal enclosure:",fmt(L),fmt(U))
assert Q(L,scale)<=lo<=hi<=Q(U,scale)

