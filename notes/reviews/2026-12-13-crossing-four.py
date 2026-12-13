"""Independent four-exchange and ring review. Read receipts only, use no source solver."""
import json
from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import permutations, product
from math import comb, prod
from pathlib import Path

import sympy as S

BASE = Path(__file__).resolve().parents[2]/'explore/line-defects/4d-cs-crossing/fourth'
N,g,h,theta = S.symbols('N g h theta')
pi = S.pi


def parse(text):
    return S.sympify(text,locals={'N':N})


def zero(x):
    assert S.cancel(x) == 0, x


def rational_integral(poly, u, t):
    """Integrate P(u)/(1-t^2 u^2)^4 from 0 to 1 by the eight pole coefficients."""
    basis = [(a,n) for a in (1,-1) for n in range(1,5)]
    M = S.Matrix([[((1+a*u)**(4-n)*(1-a*u)**4).expand().coeff(u,k)
                   for a,n in basis] for k in range(8)])
    p = S.Poly(poly.subs(u,u/t),u)
    assert p.degree()<8
    coeffs = M.inv()*S.Matrix([p.nth(k) for k in range(8)])
    integral = 0
    for c,(a,n) in zip(coeffs,basis):
        term = S.log(1+a*t) if n==1 else ((1+a*t)**(1-n)-1)/(1-n)
        integral += c*term/(a*t)
    return integral


def gaussian_angles():
    t,u,b,j = S.symbols('t u b j',positive=True)
    J = (S.log(1+t)-S.log(1-t))/2
    W = 3*t-2/t+3/t**3-3*(t-1/t)**3*t/(t*t-1)*(t*t+1)/t**2*J
    zero(W-rational_integral(48*t*(1-t*t)**2*u**2*(1-u**2),u,t))
    zero(2*t-rational_integral(24*t*(1-t*t)*u**2*(1-u)*(1-u*t*t),u,t))
    primitive = S.log(b)*(1+t*t)-b*b/2+t*t/(2*b*b)
    zero(S.diff(primitive,b)-(1-b*b)*(1-t*t/b**2)/b)
    K = -24*t*(primitive.subs(b,1)-primitive.subs(b,t))/(1-t*t)**3
    F = t*t-t**(-2)-(t-1/t)**3*J
    L = 12*t*t*S.log(t)/(1-t*t)**2+6/(1-t*t)
    zero(S.diff(F,t)-W)
    zero(S.diff(L,t)-K)
    assert [S.limit(F,t,z,dir=d) for z,d in ((0,'+'),(1,'-'))] == [-S.Rational(8,3),0]
    assert [S.limit(L,t,z,dir=d) for z,d in ((0,'+'),(1,'-'))] == [6,3]
    R = 3*t*S.log(t)**2/(1-t*t)**2
    zero(S.diff(R,t)-3*S.log(t)**2/(1-t*t)**2-L*S.log(t)/(1-t*t))
    assert S.limit(R,t,1,dir='-')==S.Rational(3,4)
    zero(1/(j-2)-2/j+1/(j+2)-8/(j*(j*j-4)))
    zero(8/(j**3*(j*j-4))+2/j**3+1/(2*j)-1/(4*(j-2))-1/(4*(j+2)))
    zeta3 = h/g
    iw = S.Rational(8,3)+2*(7*zeta3/8-1)-S.Rational(1,4)*(1-S.Rational(1,3))
    ik = 3/(8*g)+S.Rational(3,4)-3*(1/(8*g)+7*zeta3/8)
    same = g*(8*(1/(8*g)+S.Rational(1,4)-1/(24*g))/3-2/(8*g))
    common = g*(iw-1-1/(8*g))
    cross = g*(iw+ik)
    mixed = S.Rational(1,12)-common-cross
    unique = S.Rational(1,12)-2*mixed
    other = (S.Rational(1,12)-same)/2
    return tuple(map(S.expand,(same,other,common,cross,mixed,unique)))


def exchanges(log):
    same,other,common,cross,mixed,unique = gaussian_angles()
    def pair(a,b):
        if set(a)==set(b):
            return same if a[1]==b[1] else other
        if a[1]==b[1]:
            return common
        return (unique,mixed,cross)[int(a[1] in b)+int(b[1] in a)]
    labels = tuple(range(4))
    expected = {p:parse(c) for c,perms in log['perpendicular'].items() for p in perms}
    out = {}
    for order in permutations(labels):
        arcs = sum(pair(labels[i:i+3], order[j:j+3]) for i,j in product((0,1),repeat=2))
        scalar = S.expand(arcs/16-S.Rational(1,192))
        zero(scalar-expected[''.join(str(i+1) for i in order)])
        out[order] = scalar
    zero(sum(out.values())-S.Rational(1,24))
    return out


@cache
def trace_reduce(words):
    """Close and eliminate one trace-dual pair at a time, all edges traceless."""
    if not words:
        return S.Integer(1)
    if not words[0]:
        return N*trace_reduce(words[1:])
    x = words[0][0]
    left = words[0][1:]
    rest = words[1:]
    if x in left:
        j = left.index(x)
        a,b = left[:j],left[j+1:]
        return trace_reduce((a,b)+rest)-trace_reduce((a+b,)+rest)/N
    i = next(i for i,w in enumerate(rest) if x in w)
    word = rest[i]
    j = word.index(x)
    right = word[j+1:]+word[:j]
    rest = rest[:i]+rest[i+1:]
    return trace_reduce((left+right,)+rest)-trace_reduce((left,right)+rest)/N


def colors(a,b,v):
    def contract(lines):
        total = 0
        for signs in product((1,-1),repeat=len(v)):
            orders = tuple(word[::sgn] for word,sgn in zip(v,signs))
            total += prod(signs)*trace_reduce(lines+orders)
        return S.expand(total)
    sep = contract((a,b))
    joined = contract((a+b,))
    return tuple(S.cancel(z/(N*(N*N-1))) for z in (N*joined-sep,N*sep-joined))


def color_and_line(chambers,log):
    census = json.loads((BASE/'four_census.json').read_text())
    total = [0,0]
    ring = []
    for row in census['rows']:
        a,b = tuple(row['first']),tuple(row['second'])
        v = tuple(map(tuple,row['vertices']))
        result = colors(a,b,v)
        for expression,k in zip(result,('P','I')):
            zero(expression-parse(row[k]))
        if not v:
            total = [t+chambers[b]*u for t,u in zip(total,result)]
        if len(v)==4:
            ring.append(result)
    assert len(census['rows'])==57 and len(ring)==3
    for c,f in zip(total,log['swap_identity']):
        zero(c-parse(f))
    # Densities after differentiating either end of a labelled edge.
    z,b,u = S.symbols('z b u',positive=True)
    zero(S.diff(b/(u+z*b)**2,z,2)-6*b**3/(u+z*b)**4)
    zero(S.integrate(6*b**3/(u+z*b)**4,(u,0,S.oo))-2/z**3)
    a = (0,1)
    gamma = N*N/144+g*N*N/48+S.Rational(1,24)
    for j,(same,diff) in enumerate(zip(colors(a,a,()),colors(a,a[::-1],()))):
        result = 4*gamma*((1-theta/pi)*same+theta/pi*diff)
        zero(result-parse(log['correction'][j]))
    return dict(census=len(census['rows']),ring_colors=[[str(x) for x in c] for c in ring],
                perpendicular=[str(S.expand(t)) for t in total],quantum_line=True)


# Nonnegative index k means cos(kx). Negative index means sin(-kx).
@cache
def trig_product(a,b):
    if min(a,b)>=0:
        return ((abs(a-b),1),(a+b,1))
    if max(a,b)<0:
        return ((abs(a-b),1),(-a-b,-1))
    n,m = -min(a,b),max(a,b)
    return ((-n-m,1),(-abs(n-m),int(n>m)-int(n<m)))


@cache
def multiplier(j,k):
    terms = {0:Q(1)}
    for x in [-1]*(k+2)+[1]*(2*j-k):
        row = defaultdict(Q)
        for a,v in terms.items():
            for z,b in trig_product(a,x):
                row[z] += v*b/2
        terms = {a:v for a,v in row.items() if v}
    return terms


@cache
def integral(n,a):
    if not a:
        return {(n+1,0):Q(1,n+1)}
    out = {(n,-a):Q(1,a)}
    if n:
        for k,v in integral(n-1,-a).items():
            out[k] = -n*v/a
    elif a<0:
        out[0,0] = Q(-1,a)
    return out


@cache
def word_integral(word):
    if not word:
        return {(0,0):Q(1)}
    out = defaultdict(Q)
    for (n,a),v in word_integral(word[:-1]).items():
        for b,w in multiplier(*word[-1]).items():
            for k,s in trig_product(a,b):
                for h,c in integral(n,k).items():
                    out[h] += v*w*c*s/2
    return {k:v for k,v in out.items() if v}


def real_harmonics(log):
    c,r = S.symbols('c r')
    cases = []
    for item in log['truncated']:
        K = item['K']
        terms = [(j,k) for j in range(K+1)
                 for k in range(1 if item['perpendicular'] else 2*j+1)]
        checks = {}
        for n in (1,4):
            total = defaultdict(Q)
            for word in product(terms,repeat=n):
                values = defaultdict(Q)
                for (degree,k), v in word_integral(word).items():
                    if k>=0:
                        values[degree] += v*(-1)**k
                weight = prod((j+1)*comb(2*j,k) for j,k in word)
                for i,a in values.items():
                    for j,b in values.items():
                        total[sum(k for _,k in word),i+j] += weight*a*b
            checks[n] = sum(v*c**i*r**j for (i,j),v in total.items())
        zero(checks[1]-parse(item['one']))
        zero(checks[4]-parse(item['same']))
        zero(checks[4].subs(c,-c)-parse(item['reversed']))
        cases.append((K,len(terms)**4))
    return cases


def wedge_matrix(points,A,B):
    """One determinant, using each cycle edge as the wedge of two divided rows."""
    rows = []
    scale = 1
    for i in range(4):
        j = (i+1)%4
        a,b,c = [x-y for x,y in zip(points[i],points[j])]
        c *= 2
        scale *= c
        for u in ((c,0,-a),(0,c,-b)):
            rows.append([s*(int(v==i)-int(v==j)) for v in range(4) for s in u])
    for i,(p,q,u) in enumerate(points):
        y = (2*u,0,-p) if i in A else (0,2*(u-1),-q)
        rows.append([s*int(j==i) for j in range(4) for s in y])
    return S.Matrix(rows).det(method='domain-ge')/scale


def exterior():
    seen = 0
    for points in [((1,2,3),(2,3,5),(3,7,11),(13,17,19)),
                   ((-1,2,8),(3,2,9),(2,4,-1),(1,0,-4))]:
        p,q,z = zip(*points)
        for order in permutations(range(4)):
            i,j,k,l = order
            d = S.Matrix([(1,*points[t]) for t in order]).det()
            left = p[i]*z[j]-p[j]*z[i]
            right = q[k]*(1-z[l])-q[l]*(1-z[k])
            assert wedge_matrix(points,(i,j),(k,l)) == -16*d*left*right
            seen += 1
        for n in (0,1,3,4):
            assert not wedge_matrix(points,range(n),range(n,4))
    return seen


def wick():
    """Check the transformed six linear statistics instead of expanding a spacetime determinant."""
    C,X,Y,f,A,B,d = S.symbols('C X Y f A B d')
    # Statistics m_p, l_q, l_p, m_q, a_p, b_q in the notation of the note.
    mean = [Y,X,0,0,2*f*A*Y,2*f*B*X]
    cross = {(0,1):C*d,(2,3):C*d,(0,4):0,(1,5):0,(0,5):C*B,(1,4):C*A,
             (2,4):A,(3,5):B,(2,5):0,(3,4):0,(4,5):2*C*f*A*B}
    def product4(rows):
        ans = prod(mean[j] for j in rows)
        for p in range(4):
            for q in range(p+1,4):
                rest = [rows[j] for j in range(4) if j not in (p,q)]
                ans += cross[rows[p],rows[q]] * (prod(mean[t] for t in rest)
                                                +cross[tuple(rest)]/S.Integer(2))
        return ans
    zero(product4([0,1,4,5])-product4([2,3,4,5])
         -A*B*(4*f**2*X**2*Y**2+6*C*f*X*Y+C**2-1))
    return True


def oriented():
    """Oriented gauge trace and both ghost cycles in vector notation."""
    count = 0
    for pts in (((1,2,3),(2,3,5),(3,7,11),(13,17,19)),
                ((-1,2,8),(3,2,9),(2,4,-1),(1,0,-4))):
        P = [S.Matrix([p,q,2*b]) for p,q,b in pts]
        r = [P[i]-P[(i+1)%4] for i in range(4)]
        for bits in product([0,1],repeat=4):
            w = [S.Matrix([0,2*(b-1),-q] if bit else [2*b,0,-p])
                 for bit,(p,q,b) in zip(bits,pts)]
            trace = S.eye(3)
            for a,b in zip(r,w):
                trace *= a*b.T-S.eye(3)*b.dot(a)
            ghosts = [prod(w[i].dot(r[i-shift]) for i in range(4)) for shift in (0,1)]
            A,B = ([i for i,j in enumerate(bits) if j==k] for k in (0,1))
            assert trace.trace()-sum(ghosts)==-wedge_matrix(pts,A,B)
            count += 1
    return count


def terminals():
    """Ground the eighth vertex in the full network and inject physical currents."""
    e = [S.eye(8)[:,i] for i in range(8)]
    q = [S.eye(4)[:,i] for i in range(4)]
    count = 0
    for lengths,pins in [([2,3,1,5],[2,1,3,4]),([1,1,1,1],[1,1,1,1]),
                         ([13,11,7,2],[3,4,11,2])]:
        t = [S.Rational(u,sum(lengths)) for u in lengths]
        lap = S.zeros(8)
        for i in range(4):
            a,b = e[i]-e[(i+1)%4],e[i]-e[i+4]
            lap += a*a.T/t[i]+b*b.T/pins[i]
        grounded = lap[:-1,:-1]
        R0 = grounded.inv()
        M,D = lap[:4,:4],lap[4:,4:]
        H = M.inv()*D
        Sigma = D.inv()*M*D.inv()/2
        K = D-D*H
        assert grounded.det()*prod(t)*prod(pins) == 1
        for i,j,k,l in permutations(range(4)):
            A,B = [i,j],[k,l]
            h = H*(q[k]+q[l])
            z = S.ones(4,1)-h
            g = ((q[i]+q[j]).T*D*h)[0]
            a,b,f = (K.extract(x,y).det()/g for x,y in [(A,A),(B,B),(A,B)])
            # Difference columns have unit jump and K-orthogonality to both common modes.
            pv = (q[i]*D[j,j]*h[j]-q[j]*D[i,i]*h[i])/g
            qv = (q[k]*D[l,l]*z[l]-q[l]*D[k,k]*z[k])/g
            transform = S.Matrix.hstack(q[i]+q[j],q[k]+q[l],pv,qv)
            assert transform.T*K*transform == S.Matrix([[g,-g,0,0],[-g,g,0,0],
                                                       [0,0,a,-f],[0,0,-f,b]])
            assert abs(transform.det()) == 1
            jump = S.Matrix.hstack(e[i+4]-e[j+4],e[k+4]-e[l+4])[:-1,:]
            R = jump.T*R0*jump
            assert R.inv()==S.Matrix([[a,-f],[-f,b]])
            assert R.det()==g*M.det()*prod(t)*prod(pins)
            def arc(i,j):
                return {m for m in range(4) if (m-i)%4 < (j-i)%4}
            I,J = arc(i,j),arc(k,l)
            x,y,u = [sum(t[v] for v in w) for w in [I,J,I&J]]
            assert R == S.Matrix([[x*(1-x)+pins[i]+pins[j],u-x*y],
                                  [u-x*y,y*(1-y)+pins[k]+pins[l]]])
            alpha,beta = H.T*(h[j]*q[i]-h[i]*q[j]),H.T*(z[l]*q[k]-z[k]*q[l])
            A0,B0 = g/(2*D[i,i]*D[j,j]),g/(2*D[k,k]*D[l,l])
            assert alpha[k]==-alpha[l]==2*f*A0 and beta[i]==-beta[j]==2*f*B0
            assert (alpha.T*Sigma*beta)[0]==2*f*A0*B0
            assert S.Matrix.hstack(q[i]-q[j],q[k]-q[l]).T*Sigma*S.Matrix.hstack(
                  alpha,beta)==S.diag(A0,B0)
            count += 1
    return count


def ring_moments():
    u,q,i,k,U,W,V = S.symbols('u q i k U W V',positive=True)
    # Adjacent logits and alternating signed covariance pushforwards.
    zero(S.diff(u/(1+q*u+u*u),u)-(1-u*u)/(1+q*u+u*u)**2)
    zero(S.diff(S.log((q+u)/(1+u*q))/(1-u*u),q)-1/((q+u)*(1+u*q)))
    prim = (S.log((q+u*u)/(1+q))/(1-u*u)**2 + 1/((1-u*u)*(1+q)))
    zero(S.diff(prim,q)-1/((1+q)**2*(q+u*u)))
    zero(1+2*u**2*prim.subs(q,0)-1-2*u*S.diff(u*u*S.log(u)/(1-u*u),u))
    assert S.limit(u*u*S.log(u)/(1-u*u),u,1)==-S.Rational(1,2)
    # Sum the two unweighted and two U_i-weighted rational partial fractions.
    zero(1/i**2/(i+2)-1/(2*i**2)+(1/i-1/(i+2))/4)
    zero(1/i**2/(i+2)**2-(1/i**2+1/(i+2)**2-1/i+1/(i+2))/4)
    UU = (U**2+V)/2
    shift1 = -U/k+U/2-1/(4*k)
    shift2 = UU-U/k**2+U/2-1/(4*k)-1/(4*k**2)
    zero(16*(2-4*(i-1)*U)/i**2/(i+2)**2
         -8*(1/(i+2)+1/(i+2)**2-1/i+1/i**2)
         -U*(32/(i+2)+48/(i+2)**2-32/i+16/i**2))
    zero(16*(-2-2/i+4*i*U)/i**2/(i+2)**2
         -(-2/(i+2)-4/(i+2)**2+2/i-8/i**3)-U*(-16/(i+2)-32/(i+2)**2+16/i))
    A = 8*(-1/k+2*U-1/k**2)+32*shift1+48*shift2+16*UU
    B = 2/k-4*(U-1/k**2)-8*W-16*shift1-32*shift2
    # The coefficient of m at fixed r is f_m times this polynomial.
    r,m = S.symbols('r m')
    zero(1+3*m-(m+1)**2*r**2+m*(m-1)-(m+1)**2*(1-r**2))
    def terms(m):
        j = 1+m
        parity = 1+m%2
        sums = {k:j}
        for v,n in [(U,2),(W,3),(V,4)]:
            mult = 1-S.Rational(1,2**n) if parity==1 else S.Rational(1,2**n)
            sums[v] = mult*S.zeta(n)-sum(S.Rational(1,x**n) for x in range(parity,j,2))
        fm = 2**m*S.gamma(S.Rational(j,2))**2/(pi*S.factorial(m))
        pref = -3*j**2*fm/(128*pi**2)
        a,b = A.subs(sums),B.subs(sums)
        return [S.expand(pref*t) for t in ((-a,a,0) if m%2 else (a,a,b))]
    return terms


def ring(line):
    log = json.loads((BASE/'ring.json').read_text())
    terms = ring_moments()
    for i,row in enumerate(log['series_after_sine']):
        for a,b in zip(terms(i),row):
            zero(a-parse(b))
    channels = []
    for colors,v in zip(zip(*line['ring_colors']),log['perpendicular_colored_P_I']):
        c = sum(parse(x)*y for x,y in zip(colors,terms(0)))
        zero(c-parse(v))
        channels.append(str(S.expand(c)))
    return dict(exterior=exterior(),oriented=oriented(),wick=wick(),terminals=terminals(),
                series_terms=3*len(log['series_after_sine']),colored=channels)


def path_signs():
    p,q,u = (S.symbols(f'{v}0:3') for v in 'pqu')
    C = S.symbols('C')
    A = [S.Matrix([2*u[i],0,-p[i]]) for i in range(3)]
    B = [S.Matrix([0,2*(u[i]-C),-q[i]]) for i in range(3)]
    def leaf(i):
        r = S.Matrix([p[i]-p[0],q[i]-q[0],2*(u[i]-u[0])])
        return A[i]*B[i].dot(r)-B[i]*A[i].dot(r)
    expected = (16*C*(p[0]*u[1]-p[1]*u[0])*(p[0]*u[2]-p[2]*u[0])
                *(q[1]*(u[2]-C)-q[2]*(u[1]-C)))
    zero(S.Matrix.hstack(A[0],leaf(1),leaf(2)).det()-expected)
    rows = json.loads((BASE/'four_census.json').read_text())['rows']
    cases = set()
    for row in rows:
        if len(row['vertices'])!=3:
            continue
        a,b = tuple(row['first']), tuple(row['second'])
        side = len(a)==3
        if not side:
            a,b = b,a
        assert row['vertices']==[[0,3,5],[1,5,6],[2,4,6]]
        assert sorted(a)==[0,1,2] and sorted(b)==[3,4]
        for X,Y in [(a,b),(tuple(2-i for i in a),b[::-1])]:
            assert (side,X,Y) not in cases
            cases.add((side,X,Y))
    assert len(cases)==24
    return len(cases)//2


def main():
    log = json.loads((BASE/'exchanges.json').read_text())
    chambers = exchanges(log)
    line = color_and_line(chambers,log)
    print(json.dumps(dict(
        exchange_by_order={''.join(str(k+1) for k in p):str(c) for p,c in chambers.items()},
        words_checked=real_harmonics(log),colors_and_line=line,ring=ring(line),
        signed_path_classes=path_signs()),indent=2))


if __name__=='__main__':
    main()
