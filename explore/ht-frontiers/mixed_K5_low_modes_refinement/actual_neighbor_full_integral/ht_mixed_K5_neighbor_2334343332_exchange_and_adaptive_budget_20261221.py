from fractions import Fraction as F
from math import isqrt
P=(1,2,4);Q=(1,4,2);R=(3,1,3)
assert tuple(F(a,4)+F(b,4)+F(c,2) for a,b,c in zip(P,Q,R))==(2,2,3)
assert tuple(F(a+b,2) for a,b in zip(P,Q))==(1,3,3)
U=sum(map(F,[
'1.19222125016237','.02859991405618950','.03388437320351078',
'.00302209298225','.000117568017020512','.036842695096826677',
'.029307756671908778','.000811315116367944']))
assert U==F('1.324806965306444191')
assert U+F('18.75209428870560')==F('20.076901254012044191')
D=10**55;p=F('3.14159265358979323846264338327950289')
S=F(isqrt(p.numerator*D*D//p.denominator)+1,D)
orig=U*4*p*S/3
def ceil(x):
    N=10**18;k=-((-x.numerator*N)//x.denominator)
    return f'{k//N}.{k%N:018d}'
print('conformal mode-sum strict J/4 upper',ceil(U),'original I upper',ceil(orig))
C=F('.165429026084514829214496')
def tail(K):
    return C/16*sum(((K+F(1,2)-sg*F(13,4)-1)**-4-
                     (K+F(1,2)-sg*F(13,4)+1)**-4 for sg in (-1,1)),F(0))
for n,exp in [(3,7),(4,8),(5,11),(6,16),(7,23)]:
    K=4
    while tail(K)>F(1,3*10**n): K+=1
    assert K==exp
    print('target 1e-'+str(n),'k>=',K,'tail upper',ceil(tail(K)))
