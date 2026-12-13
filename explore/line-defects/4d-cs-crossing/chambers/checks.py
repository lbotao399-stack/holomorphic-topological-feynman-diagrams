"""Finite integration and orientation checks for chamber.py."""
from fractions import Fraction as Q
import json

from chamber import Graph,finite_box


def exchange():
    # JA=4, JB=1. At fixed angle stripped answer is 240 pi/sin(theta).
    g = Graph([0],[0],[],[4,1])
    def angle(q,n):
        return sum(Q((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(n))
    pi_lo = 16*angle(5,8)-4*angle(239,5)
    pi_hi = 16*angle(5,9)-4*angle(239,4)
    assert Q(103993,33102)<pi_lo<pi_hi<Q(355,113)
    controls = []
    for c,s in [(Q(0),Q(1)),(Q(3,5),Q(4,5))]:
        lo,hi = g.enclose(c,90,8)
        assert isinstance(lo,Q) and isinstance(hi,Q)
        # Bounds 103993/33102 < pi < 355/113.
        assert lo < 240*Q(103993,33102)/s < 240*Q(355,113)/s < hi
        assert 0<lo<hi<2*lo
        controls.append(dict(cosine=str(c),depth=90,degree=8,
                             lower_times_million=lo*10**6//1,
                             upper_times_million=-(-hi*10**6//1)))
    return controls


def compare():
    # Evaluate two-vertex spectral moments and the complete exterior numerator
    # against a separate rank-two matrix inverse and a six-product determinant.
    record = {}
    for same in [True,False]:
        for jets in [(0,0,0,0),(2,0,0,0),(1,0,0,2)]:
            g = Graph((0,1),(2,3) if same else (3,2),((0,2,4),(1,3,4)),jets)
            assert (len(g.T),len(g.U),len(g.wedge))==(8,8,6)
            from chamber import evaluate
            t = (2,3,5,7,11)
            A,B,C,D,k = t
            d = (A+C+k)*(B+D+k)-k*k
            u = Q(A*(B+D+k)+k*B,d)
            v = Q(k*A+B*(A+C+k),d)
            m = (1-u,1-v,-u,-v,u-v)
            assert d==evaluate(g.U,t+(0,)*8)
            assert d*(A*(1-u)+B*(1-v))==evaluate(g.T,t+(0,)*8)
            assert [d*x for x in m]==[evaluate(f,t+(0,)*8) for f in g.M]
            x,y = (0,4,-1,5,1),(4,2,-1,5,3)
            gaps = (1,3,5,7,2,4,6,8)
            theta = Q(-5,13)
            coords = [(-4,0),(12,0),(0,-4),(0,14),(-3,-6),(5,6)]
            point = t+gaps
            n,U,T,H0,H1 = g.polynomials(x,y,theta)
            real = 0
            from math import prod
            for idx,(a,b) in enumerate(g.edges):
                X,Y = (coords[a][i]-coords[b][i] for i in range(2))
                real += t[idx]*(X*X+Y*Y+2*theta*X*Y)
            assert evaluate(H0,point)+evaluate(H1,point)==real
            # Each leaf's attachment columns and the central difference.
            p1,p2,u1,v1 = -6,6,u,v
            q1,q2 = -3,5
            # With this edge orientation the exterior raw polynomial is
            # independent of endpoint translations on either line.
            exterior = (-1 if same else 1)*(p1*(1-v1)-p2*(1-u1))*(q1*v1-q2*u1)
            expected = (d**(3+sum(jets))*prod(t)*exterior
                        *prod((z*w)**j for z,w,j in zip(t,m,g.j)))
            assert evaluate(n,point)==expected, (evaluate(n,point),expected)
            record[str((same,jets))] = str(expected)
    return record


def replay():
    # Test an exactly vanishing graph and a positive direct five-exchange chamber.
    assert Graph([0,1],[2],[(0,1,2)]).zero
    repeated = Graph([0,1],[2,3],[(0,1,4),(2,3,4)])
    assert repeated.zero
    five = Graph(range(5),(2,4,3,0,1),[])
    total = Q(0)
    count = 0
    for polynomials in five.charts(Q(3,5)):
        lo,hi = finite_box(polynomials,five.powers,Q(3,5),(0,)*(five.size-2),0)
        lo,hi = sorted([five.scale*lo, five.scale*hi])
        assert 0<lo<=hi
        total += lo
        count += 1
    assert count==1800
    return dict(compare=compare(),fifth_order_exchange=dict(
        lower_bound=str(total),angle_cosine='3/5',charts=count,
        removed='(2/(5*pi))^5 z^(-5)',orders=[[0,1,2,3,4],[2,4,3,0,1]]),
        single_exchange=exchange())


if __name__=='__main__':
    print(json.dumps(replay(),indent=2))
