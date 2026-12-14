"""Individual three-exchange integrals at every angle and endpoint order.

All answers are polynomials for pi^2 times the scalar, in cot(theta),
phi=pi/2-theta, pi. The power of z, hbar, and colour are stripped.
"""
from functools import cache
from math import factorial, prod, comb
from flint import fmpq as Q, fmpq_poly as Poly, fmpq_mpoly_ctx

t, f, p = fmpq_mpoly_ctx.get(('t','phi','pi')).gens()
s = Poly([0,1])
one = Poly([1])
zero = Poly([])
H = Q(1,2)


def exact(P,D):
    quotient, remainder = divmod(P,D)
    assert not remainder
    return quotient


@cache
def transform(a,b,c):
    """E_m[rho^(2s)] = R(s) E_111[rho^(2s)] + L(s)."""
    N = a+b+c
    K = Q(factorial(a+c-1)*factorial(a+b-1),
          factorial(a-1)*factorial(b-1)*factorial(c-1))
    poles = tuple(range(b,N))+tuple(range(c,N))
    double, simple, correction = zero,zero,zero
    for v in sorted(set(poles)):
        denominator = prod(h-v for h in poles if h != v)
        num = prod((h-v-s for h in range(1,N)),start=one)*Q(K)/denominator
        if poles.count(v)==2:
            r = num
            q = -num.derivative()-num*sum(Q(1,h-v) for h in poles if h!=v)
        else:
            r = zero
            q = num
        double += r
        simple += q
        for k in range(1,v):
            correction -= exact(r+q*(s+k),(s+k)**2)
    assert not simple
    R = exact(double,2*s*s)
    L = correction+(2*s-1)*R
    assert R.degree()==N-3 and L.degree() <= N-2
    assert (-1)**(a-1)*R[N-3]>0 and R[0]+L[0]==1
    return R,L


def euler(poly):
    return t*((1+t*t)*poly.derivative(0)+poly.derivative(1))*H


def apply(r,poly):
    ans = t*0
    for a in reversed(r.coeffs()):
        ans = euler(ans)+a*poly
    return ans


bare1 = (p*p/4-f*f)*t*(1+t*t)-t-f*(1+2*t*t)
bare2 = ((p*p/6-2*f*f)*(1+t*t) + (p*p*f/6-2*f**3/3)*t*(1+t*t)
         - p*p/6-2*f*t+f*f)


@cache
def angle_power(j,k,degree):
    y = Poly([0,1])
    minus_atan = sum((Q((-1)**(h+1),2*h+1)*y**(2*h+1)
                    for h in range((degree+1)//2)),zero)
    return comb(j,k)*H**k*minus_atan**(j-k)


def endpoint(poly):
    """theta -> 0 via 1/t=y and phi=pi/2-arctan y."""
    terms = {}
    for (i,j,l), coeff in poly.to_dict().items():
        for k in range(j+1):
            series = angle_power(j,k,i)
            for n in range(i+1):
                key = n-i,l+k
                terms[key] = terms.get(key,Q(0))+coeff*series[n]
    assert all(e==0 or not v for (e,l),v in terms.items())
    return sum((v*p**l for (e,l),v in terms.items() if e==0),t*0)


@cache
def gap(a,b,c):
    """2*pi times the mean excess over theta, and pi times the mean angle."""
    R,L = transform(a,b,c)
    F1 = apply(R,bare1)+apply(L,f)
    F2 = apply(R,bare2)+apply(L,f*f)
    end1,end2 = endpoint(F1),endpoint(F2)
    excess = (p/2+f)**2 - p*(end1+F1) + end2-F2
    return excess, p*p/2-p*end1


def reflect(poly):
    return poly.compose(-t,-f,p)


def probability(m,left,right):
    """pi^2 times the normalized chamber probability."""
    assert len(m)==3 and all(isinstance(k,int) and k>=1 for k in m)
    assert sorted(left)==sorted(right)==[0,1,2]
    left,right = tuple(left),tuple(right)
    a,b,c = left
    def values(i):
        other = sorted(m[k] for k in range(3) if k!=i)
        return gap(m[i],*other)
    if right == left:
        ans = values(b)[0]/4
    elif right == (b,a,c) or right == (a,c,b):
        u,v,w = b,right[1],(c if right[0]==b else a)
        left_u,mean_u = values(u)
        left_v,mean_v = values(v)
        opposite,_ = values(w)
        ans = (2*(mean_u+mean_v-p*(p/2-f))-left_u-left_v+reflect(opposite))/8
    else:
        ans = reflect(probability(m,left,right[::-1]))
    assert ans.degrees()[0] == 2*sum(m)-3
    assert all(j+k<=3 for i,j,k in ans.to_dict())
    return ans


def chamber(A,B,left,right):
    """pi^2 times the scalar including factorials and derivative signs."""
    assert len(A)==len(B)==3 and all(isinstance(i,int) and i>=0 for i in A+B)
    m = tuple(1+a+b for a,b in zip(A,B))
    return (-1)**sum(A)*prod(factorial(k-1) for k in m)*probability(m,left,right)


if __name__=='__main__':
    print(chamber((0,1,0),(0,0,0),(0,1,2),(0,1,2)))
