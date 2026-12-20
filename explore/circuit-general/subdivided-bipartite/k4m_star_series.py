"""Exact positive Dirichlet coefficients of the regular-tetrahedron four-star."""
from argparse import ArgumentParser
from fractions import Fraction as F
from decimal import Decimal,localcontext,ROUND_FLOOR,ROUND_CEILING

def local_series(N):
    b=(F(1,2),F(0),F(0),F(0),F(0),F(0))
    for n in range(N+1):
        nxt=[F(0)]+[((n+j)*b[j]-(4-j)*b[j+1]+F(3*j,16)*b[j-1])/(j*(n+3)) for j in range(1,5)]+[F(0)]
        nxt[0]=4*nxt[1]/(n+1)
        q=-b[0]/8-3*b[1]/2-6*b[2]-8*b[3]+4*(n+3)*(nxt[1]/2+2*nxt[2])
        c=q/(4*(2*n+3))
        assert c>0
        yield c
        b=nxt

def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('N',nargs='?',type=int,default=64)
    a=p.parse_args()
    assert a.N>=4
    terms=list(local_series(a.N))
    assert terms[:5]==list(map(F,('1/96','1/128','149/28672','169/49152','13467/5767168')))
    partial=sum(terms)
    with localcontext() as ctx:
        ctx.prec=30
        ctx.rounding=ROUND_FLOOR
        value=Decimal(partial.numerator)/Decimal(partial.denominator)
        print('regular-tetrahedron normalized positive series lower approximation',a.N,value)
        n=a.N
    bound=F(3,8*n)+F(1,4*n*n)+F(n+4,8)*F(3,4)**(n+1)
    upper=partial+bound
    with localcontext() as ctx:
        ctx.prec=30
        ctx.rounding=ROUND_CEILING
        print('normalized series strict rational upper approximation',Decimal(upper.numerator)/Decimal(upper.denominator))
    print('raw local coefficient multiplies by -sqrt(2)*pi^(5/2)')
if __name__=='__main__':
    main()
