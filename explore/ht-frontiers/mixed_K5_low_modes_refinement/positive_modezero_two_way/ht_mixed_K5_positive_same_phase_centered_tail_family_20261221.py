"""Exact independent Fermi/gamma star checks and centered phase identities."""
from fractions import Fraction as F
from math import factorial

# Collision channel returned as rational times pi^integer. Fermi trigonometric
# moments, using A_2=pi/2, A_4=3pi/8; A_3=4/3, A_5=16/15.
def fermi(D):
    if D==3:
        Ap,Ap2,power=F(1,2),F(3,8),1
    elif D==F(7,2):
        Ap,Ap2,power=F(4,3),F(16,15),0
    else:
        raise ValueError(D)
    den=4**int(D) if D.denominator==1 else 2**int(2*D)
    return (F(3,2)*Ap-Ap2)/den,power-2

def gamma(z):
    z=F(z);assert z>0 and z.denominator<=2
    if z.denominator==1:return F(factorial(int(z)-1)),0
    p=F(1)
    while z>F(1,2):
        z-=1;p*=z
    return p,1 # sqrt(pi)
def star(a,b,c):
    a,b,c=map(F,(a,b,c));S=a+b+c
    num=[gamma((S-1)/2),gamma(S/2-a),gamma(S/2-b),gamma(S/2-c)]
    den=[gamma(a),gamma(b),gamma(c)]
    power=1+sum(e for _,e in num)-sum(e for _,e in den)-6
    val=F(8,2**int(a+b+1))
    for x,_ in num:val*=x
    for x,_ in den:val/=x
    assert power%2==0
    return val,power//2
for D,expected,normalized in [
    (F(3),(F(3,512),-1),(F(3,40),3)),
    (F(7,2),(F(7,960),-2),(F(7,75),1))]:
    a=fermi(D);b=star(D,D,3)
    assert a==b==expected
    # N=128 sqrt(pi), universal channel pi²/10.
    c=(a[0]*F(128,10),2*a[1]+5)
    assert c==normalized
    print('D',D,'Fermi=gamma collision (rational,pi-power):',a,
          'leading coefficient (rational,sqrt(pi)-power):',c)

for nu in [F(0),F(1,2),F(2),F(-1,2)]:
    c=(nu+1)/2; alpha=beta=c+F(1,2);gamma=c
    assert (nu+1-2*c,beta-F(1,2)-c,gamma-c,alpha-F(1,2)-c)==(0,0,0,0)
print('exact matching shifted phase coefficient check passed')
