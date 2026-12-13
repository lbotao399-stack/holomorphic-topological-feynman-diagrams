"""All-angle four-jet chambers on the two-vertex graph. Uses exact arithmetic."""
from functools import cache
from math import factorial
import json

import sympy as s

t, c, y, a, b, l, m = s.symbols("theta c y a b lambda mu")
pi = s.pi
p0 = (s.S(1)/3+1/pi**2+(3*t**2-6*pi*t+2*pi**2)/(pi*y)**2
      +3*(pi-t)*c/(pi**2*y)-t*(pi-t)*(2*pi-t)*c/(pi**2*y**3))
H = (c/y**3*(t*(pi-t)-y**2-(pi-2*t)*y*c)-(pi/2-t))/pi
S = (s.S(1)/6-t/pi+(t**2-1)/pi**2+(-pi**2/3+2*pi*t-2*t**2)/(pi*y)**2
     +t*(pi-t)*(pi-2*t)*c/(3*pi**2*y**3)-(pi-2*t)*c/(pi**2*y))
F = ((pi-t)**2+pi**2/18+s.S(2)/3-2*pi**2*p0/3)/4
boundary = 1/y**2+c*(pi-t)/y**3-1


def dc(expr):
    return s.expand(s.diff(expr,c)-s.diff(expr,t)/y-c*s.diff(expr,y)/y)


def at(expr, theta):
    return s.factor(expr.xreplace({c:s.cos(theta),y:s.sin(theta),t:theta}))


def beta(i,j):
    return s.Rational(factorial(i+1)*factorial(j+1),factorial(i+j+3))


@cache
def moment(i,j,w):
    """Mellin integral at a half-integer w>=-1/2."""
    if i:
        return ((i+w)*moment(i-1,j,w)-beta(i-1,j))/(i+1)
    if j:
        return moment(j,0,w)
    w = s.Rational(w)
    start = s.Rational(1,2) if w.q==2 else s.S(1)
    zeta = pi**2/2 if w.q==2 else pi**2/6
    for h in range(int(1+w-start)):
        zeta -= 1/(start+h)**2
    return s.Rational(1,2)-w+w**2*zeta


@cache
def angular(i,j,k):
    """The F''-1 term, multiplied by r^k."""
    if i:
        row = angular(i-1,j,k)
        return s.expand(((i+k)*row+c*dc(row)/2-beta(i-1,j)*boundary)/(i+1))
    if j:
        return angular(j,0,k)
    if k==1:
        return s.expand(dc(dc(F))-moment(0,0,1))
    if k==0:
        return s.expand(c*dc(F)+c**2*dc(dc(F)))
    assert k==-1
    return s.expand(2*pi**2*(H+S)+2*angular(0,0,0)-angular(0,0,1)
                    +moment(0,0,0)-moment(0,0,1))


@cache
def kernel(i,j):
    return s.expand(angular(i,j,-1)-2*angular(i,j,0)+angular(i,j,1)
                    +moment(i,j,1)-moment(i,j,0))


@cache
def weights(jets):
    A, B = l+a*(m-l), m+b*(l-m)
    p = s.Poly(s.prod(u**k for u,k in zip((A,1-A,B,1-B),jets,strict=True)),a,b,l,m)
    out = {}
    for (i,j,k,h),value in p.terms():
        out[i,j] = out.get((i,j),0)+value/((1+k)*(1+h))
    return {ij:v for ij,v in out.items() if v}


def value(jets, same=True):
    """Return z^(3+total jet degree) times the ordered scalar. Substitute c=cos(t),y=sin(t)."""
    prefactor = (-1)**sum(jets[:2])*factorial(sum(jets)+2)/(16*pi**2)
    expr = prefactor*sum(v*kernel(i,j) for (i,j),v in weights(jets).items())
    return expr if same else -expr.xreplace({t:pi-t,c:-c})


@cache
def right(i,j):
    if i:
        return right(i-1,j)-s.Rational(factorial(i-1)*factorial(j),
                                      (i+1)*factorial(i+j+1))
    if j:
        return right(j,0)
    return 2-pi**2/6


def replay():
    # Mellin coefficients of the original triangle vs the elementary recurrence.
    # First check all base derivatives by symbolic Taylor values at c=0, then all
    # shifted moments by Mellin integration by parts.
    size = 10
    f = [pi**2/8, pi/2, s.S(1)/2]
    for k in range(1,size+1):
        f.append(k*k*f[k]/((k+1)*(k+2)))
    n = 0
    for shift in [-1,0,1]:
        expr = angular(0,0,shift)
        for k in range(size+1):
            exact = k*k*f[k]*moment(0,0,shift+s.Rational(k,2)) if k else 0
            assert s.expand(at(expr,pi/2)/factorial(k)-exact)==0
            expr = dc(expr)
            n += 1
    values = {}
    for total in range(6):
        for i in range(total+1):
            j = total-i
            assert s.expand(at(kernel(i,j),pi/2)+right(i,j)) == 0
            for h in range(3):
                w = s.Rational(h-1,2)
                assert s.expand((j+2)*moment(i,j+1,w)-(j+1+w)*moment(i,j,w)+beta(i,j))==0
    for i in range(3):
        for j in range(3-i):
            for k in range(3-i-j):
                jets = (i,j,k,2-i-j-k)
                vals = []
                for same in (True,False):
                    expr = value(jets,same)
                    vals.append([str(at(expr,theta)) for theta in [pi/2,pi/3]])
                values[''.join(map(str,jets))] = dict(same=vals[0],opposite=vals[1])
    # Distribute each of two ordinary derivatives independently over the two slots.
    for same in (True, False):
        base = value((0,0,0,0),same)
        for i in range(3):
            v = sum(s.binomial(i,j)*s.binomial(2-i,k)*value((j,i-j,k,2-i-k),same)
                    for j in range(i+1) for k in range(3-i))
            assert s.expand(v-(-1)**i*12*base)==0
    return dict(taylor_terms=n, triangle_monomials=21, endpoint_order=['AU','AV','BU','BV'],
                angles=['pi/2','pi/3'], derivative_degree_two=values)


if __name__=='__main__':
    print(json.dumps(replay(),indent=2))
