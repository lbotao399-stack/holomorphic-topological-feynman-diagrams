"""Exact independent diagonal expansions of integer-index triangles."""
from functools import cache
from itertools import product
import json
from pathlib import Path
import sys

from flint import fmpq

BASE = Path(__file__).resolve().parents[2]/'explore/circuit-general/three-stars'
sys.path.insert(0,str(BASE))
from star import A, B, D, U, V, T, ctx, star


@cache
def chart(length):
    # Reuse A and B as independent variables b and tau. The actual separation
    # is z-b = b(b-1) tau. U and V here denote independent integration constants.
    b, tau = A, B
    z = b*(1+(b-1)*tau)
    x, y = z*b, (z-1)*(b-1)
    assert (1-x-y)**2-4*x*y == (b*(b-1)*tau)**2
    u, v = [U], [V]
    for i in range(1,length):
        u.append(fmpq((-1)**(i+1),i)*(b-1)**i)
        v.append(fmpq((-1)**(i+1),i)*b**i)
    # Integrate dF/dtau and divide by tau. The zero integration constant
    # is exactly the value of F on the real diagonal.
    f = ctx.constant(0)
    for m in range(length):
        derivative = sum((-1)**(m-k)*(b**(m-k+1)*u[k]-(b-1)**(m-k+1)*v[k])
                         for k in range(m+1))
        f += fmpq(1,m+1)*derivative*tau**m
    return (x, y, sum(c*tau**i for i,c in enumerate(u)),
            sum(c*tau**i for i,c in enumerate(v)), f)


def check(max_q):
    results = []
    for q in range(2,max_q+1):
        count = rational = with_f = order = checked = degree = 0
        for u,v,w in product(range(1,q),repeat=3):
            if u+v+w <= q:
                continue
            p,a,b,d = star(q,u,v,w)
            assert all(i+j+k <= 1 for (_,_,i,j,k),c in p.terms())
            count += 1
            t = 2*q-u-v-w
            pt = p.derivative(4)
            if pt:
                with_f += 1
                assert t > 0 and d <= q-2
                # H = P F / (z-b)^(2q-3) + terms independent of F.
                numerator,remainder = divmod(pt*D**(q-2-d), A**a*B**b)
                assert not remainder
                assert int(numerator.total_degree()) <= q+t-3
                degree = max(degree,int(numerator.total_degree()))
            else:
                rational += 1
                assert t <= 0
                assert not p.derivative(2) and not p.derivative(3)
            if d:
                x,y,logx,logy,ft = chart(2*d)
                zero = ctx.constant(0)
                # b(b-1) times the whole numerator in Q[b,tau,U,V].
                value = A*(A-1)*p.compose(x,y,logx,logy,zero)
                value += ft*pt.compose(x,y,zero,zero,zero)
                assert all(int(k) >= 2*d for (_,k,_,_,_),c in value.terms()), (q,u,v,w)
                checked += 2*d
                order = max(order,2*d)
        results.append(dict(q=q, triangles=count, rational=rational,
                            dilogarithmic=with_f, highest_polynomial_degree=degree,
                            largest_laurent_order=order, negative_coefficients=checked))
        star.cache_clear()
    return results


if __name__ == '__main__':
    print(json.dumps(check(int(sys.argv[1]) if len(sys.argv)>1 else 12),indent=2))
