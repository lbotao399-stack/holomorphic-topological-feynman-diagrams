"""Full moving-pole computation of a fixed quadrant without a rotation shortcut."""
from math import comb
from collections import Counter
from sympy import QQ

F = QQ.frac_field('eta')
eta, = F.gens


def terms(m):
    """Rational remainder after integrating the two moving poles in y and
    the logarithmic coefficient by parts in w. Strip i times the sign."""
    for a,sgn in ((eta,1),(1/eta,-1)):
        for d in range(1,m+1):
            coeff = -sgn*m*comb(2*m-d,m-d)*F(a-1)**d/(4*d)
            # ((1-1/a)/(1-w/a))**d = (1-a)**d/(w-a)**d
            yield coeff*(-1)**d,m-1,2*m-d,d,a
        for k in range(m):
            # Primitive L of m/4 binom(2m,m) w^(m-1)/(1+w)^(2m), L(0)=0.
            h = m+k
            yield F(-sgn*m*comb(2*m,m)*(-1)**k*comb(m-1,k))/(4*h),h,h,1,a


def quadrant(m):
    result = Counter()
    count = 0
    for coeff,l,r,s,a in terms(m):
        count += 1
        assert l < r+s
        for x,n,y,h in ((-F.one,r,a,s),(a,s,-F.one,r)):
            for k in range(n):
                result[x,n-k] += coeff*sum(
                    comb(l,i)*x**(l-i)*(-1)**(k-i)*comb(h+k-i-1,k-i)
                    /(x-y)**(h+k-i) for i in range(min(k,l)+1))
    simple = {x:v for (x,k),v in result.items() if v and k==1}
    assert simple=={eta:-F.one/4,1/eta:F.one/4}
    rational = sum(v*((1-x)**(1-k)-(-x)**(1-k))/(1-k)
                   for (x,k),v in result.items() if k>1)
    assert not rational
    assert sum(QQ(m*comb(2*m,m)*(-1)**k*comb(m-1,k),4*(m+k)*2**(m+k))
               for k in range(m))==QQ(1,4)
    return count


if __name__=='__main__':
    for m in range(1,9):
        print(m,quadrant(m))
