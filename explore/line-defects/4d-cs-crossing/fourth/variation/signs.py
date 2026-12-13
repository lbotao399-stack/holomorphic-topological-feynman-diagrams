"""Independent flag, differential-form and angular line-residue checks."""
from itertools import permutations
import json

import sympy as S


def equal(lhs, rhs):
    assert S.cancel(lhs-rhs) == 0


def parity(word):
    return (-1)**sum(first > second for j,first in enumerate(word) for second in word[j+1:])


def sign(start, end):
    assert sorted(start) == sorted(end)
    assert len(set(start)) == len(start)
    return parity([end.index(letter) for letter in start])


def forms(*args):
    # Row covectors, evaluated in the displayed differential order.
    return S.Matrix(args).det()


def sew():
    # Canonical inner and outer permutations can be arbitrary. Relabel
    # the slots in separate vertex order and use inner pairs first.
    count = 0
    for k,f in [(1,0),(2,0),(1,2),(2,2),(2,3)]:
        for n in range(8):
            for m in range(1,9-n):
                e = (m+3*n-k)
                if e < 0 or e % 2:
                    continue
                for N in range(9-n-m):
                    for M in range(9-n-m-N):
                        if M+3*N+k < f or (M+3*N+k-f)%2:
                            continue
                        for L in range(M+1):
                            inner = list(range(m+3*n))
                            source = inner[:e]
                            rest = list(range(m+3*n,m+3*n+M+3*N))
                            outer = rest[:L]+inner[e:]+rest[L:]
                            target = rest[:L]+inner[:m]+rest[L:M]+inner[m:]+rest[M:]
                            flags = sign(source+outer,target)
                            bulk = (-1)**(n*N)
                            radial = (-1)**((4*n+m-1)*(L+2-int(f==3)))
                            expected = (-1)**(n if k==1 else L+int(f==3))
                            assert flags*bulk*radial == expected
                            count += 1
    return count


def rotating():
    x,y,z,b = S.symbols('x y z b')
    p = [[x,y,2*b],[x-1,y,2*b]]
    alpha = [[-2*b*(x-j),-2*b*y,(x-j)**2+y*y] for j in (0,1)]
    three = sum(S.Matrix(alpha[j]).dot(S.Matrix(p[1-j])) for j in (0,1))
    equal(three, 2*b)
    eps = sign("CcDdg","CDcdg")
    assert eps == -1
    # dż dz = 2i dRe z dIm z. The one-input angular sign is minus.
    scalar = (-eps)*three*z*2*S.I*S.I/(2*S.pi)**3
    equal(scalar, -4*z*b/(2*S.pi)**3)
    # After the two four-dimensional Gaussian integrals and radial scaling.
    a,h,q,u = S.symbols('a h q u',positive=True)
    C = q*u*(1-u)
    radial = S.pi**2*a*h*S.exp(-a*h/(a+h))/(a+h)**3
    equal(q*radial.subs({a:q*u,h:q*(1-u)}),
          S.pi**2*u*(1-u)*S.exp(-C))
    equal(-S.diff(S.exp(-C),q),u*(1-u)*S.exp(-C))
    return S.simplify(scalar*S.pi**2/(z*b))


def outer():
    # Bare P(0-U) z_U dz_U P(U-V), in basis dx_U dy_U dż_U dz_U db_V.
    X,Y,B,Z,x,y,b,u = S.symbols('X Y B Z x y b u')
    I = list(S.eye(5).tolist())
    def summands(point,diffs):
        return [(point[j]*(1 if j!=2 else 2),diffs[(j+1)%3],diffs[(j+2)%3])
                for j in range(3)]
    outcome = []
    for slot in range(3):
        first = summands([-X,-Y,-B],[[-r for r in i] for i in I[:3]])
        second = summands([X-x,Y-y,B-b],[[i-S.Integer(k==slot)*j for i,j in zip(I[k],I[4])]
                                          for k in range(3)])
        value = sum(a*Z*c*forms(p,q,I[3],r,s)
                    for a,p,q in first for c,r,s in second)
        # Gaussian mean second heat parameter u, total heat one.
        mean = value.subs({X:u*x,Y:u*y,B:u*b,Z:u*S.Symbol('z')})
        outcome.append(S.expand((mean+value.diff(Z,B))*2*S.I/4))
    assert outcome == [S.I*y,-S.I*x,0], outcome
    return list(map(str,outcome))


def chain():
    p,a,x,y,z,b = S.symbols('p a x y z b')
    # Basis dp dx dy dż dz.
    coeff = forms([0,-y,x,0,0],[1,0,0,0,0],[0,0,2*b,-y,0],
                  [0,0,0,0,1],[0,-y,x-a,0,0])
    equal(2*S.I*coeff,2*S.I*a*y**2)
    for w in permutations('CDE'):
        eps = sign('CcDdEelLrRab',''.join(w)+'aclLdrbeR')
        assert eps*sign('CDE',w) == -1
        # Bulk prefactor -, five propagators -, reverse final edge -.
        for orient in [-1,1]:
            radial = -orient*sign('CDE',w)
            scalar = (-eps)*2*S.I*S.I**3*coeff.subs(a,orient)*radial/(S.I**2*(2*S.pi)**4)
            equal(scalar, y**2/(8*S.pi**4))
    for endpoints in [(0,p,1),(0,p,-1)]:
        for i,j,k in permutations(range(3)):
            t = [endpoints[o] for o in (i,j,k)]
            span = t[2]-t[0]
            middle = (t[1]-t[0])/span
            equal(S.diff(middle,p)**2,1/span**4)
    N = S.symbols('N')
    gamma = N**2/144+N**2/(48*S.pi**2)+S.Rational(1,24)
    mid = S.Rational(1,36)+1/(12*S.pi**2)
    end = S.Rational(1,36)-1/(24*S.pi**2)
    equal((N**2+2)*mid/2+2*end,2*gamma)
    return S.expand(2*gamma)


def colors():
    result = {}
    for n in (2,3,4):
        E = [S.eye(n)[:,i]*S.eye(n)[j,:] for i in range(n) for j in range(n)]
        B = [e-e.trace()*S.eye(n)/n for e in E]
        for X in B:
            out = S.zeros(n)
            for a in E:
                for b in E:
                    out += S.trace((a*b-b*a)*X)*a.T*b.T
            assert out == -n*X
        result[n] = len(B)
    return result


def tree():
    assert sign('Ccab','Ccab') == 1
    assert sign('ab','ab') == 1 and sign('ab','ba') == -1
    # dz wedge P gives 2i times the radial volume.
    equal(S.I*2*S.I*2*S.pi**2/(2*S.pi)**2,-1)
    u = S.symbols('u')
    for j in range(5):
        equal(S.factorial(j+1)*S.integrate(u**j,(u,0,1)),S.factorial(j))
    return 5


if __name__ == '__main__':
    print(json.dumps(dict(sewing_cases=sew(),tree_links=tree(),
                          rotating_scalar=str(rotating()),color_tests=colors(),
                          outer=outer(),chain_commutator=str(chain())),indent=2))
