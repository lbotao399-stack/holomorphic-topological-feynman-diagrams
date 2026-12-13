"""Review the path and paired integrals using only graphic cycle matrices."""
import json
from collections import Counter
from itertools import combinations, permutations, product
from math import prod
from pathlib import Path

import sympy as s


BASE = Path(__file__).resolve().parents[2]/'explore/line-defects/4d-cs-crossing/fourth'
PATH = [(0,3),(1,3),(2,3),(1,4),(2,4),(0,1),(0,2)]
PAIR = [(0,2),(1,2),(0,3),(1,3),(0,1),(2,3)]


def network(edges):
    path = edges==PATH
    m = len(edges)
    e = s.symbols(f'e0:{m}')
    n = max(max(p) for p in edges)+1
    u = s.eye(n)
    b = s.Matrix.hstack(*(u[:,i]-u[:,j] for i,j in edges))
    C = s.Matrix.hstack(*b.nullspace())
    assert C.cols==3
    def mon(subset):
        return prod(e[i] for i in range(m) if i not in subset)
    T = 0
    for I in combinations(range(m),3):
        det = C[list(I),:].det()
        assert abs(det)<=1
        T += det**2*mon(I)
    P = s.zeros(m)
    for i,j in combinations(range(m),2):
        z = C*C[i,:].cross(C[j,:]).T
        assert max(map(abs,z))<=1
        P += z*z.T*mon({i,j})
    inv = s.diag(*(1/x for x in e))
    J = (T*inv-inv*P*inv).applyfunc(s.expand)
    col = s.eye(m)
    I = (0,1,2) if path else (0,1)
    K = (3,4) if path else (2,3)
    U,V = col[:,list(I)],col[:,list(K)]
    if not path:
        U,V = U.row_join(-col[:,5]),V.row_join(col[:,5])
    A,B,F = [(x.T*P*y).applyfunc(s.expand) for x,y in [(U,U),(V,V),(U,V)]]
    chi = col[:,I[-1]]-col[:,K[-1]]
    drop = J*chi
    D = chi.dot(drop)
    G = T if path else T.subs(e[5],0)
    first,second = (X*col for X in (U.T,V.T))
    w,v = first*drop,-second*drop
    assert (A*s.ones(U.cols,1)).applyfunc(s.expand)==s.zeros(U.cols,1)
    assert (B*s.ones(V.cols,1)).applyfunc(s.expand)==s.zeros(V.cols,1)
    assert (F*s.ones(V.cols,1)).applyfunc(s.expand)==s.zeros(U.cols,1)
    assert (F.T*s.ones(U.cols,1)).applyfunc(s.expand)==s.zeros(V.cols,1)
    l1 = w[1]*col[:,I[0]]-w[0]*col[:,I[1]]
    l3 = -v[1]*col[:,K[0]]+v[0]*col[:,K[1]]
    assert all(s.expand(w[i]+v[j]-D)==0 for i,j in zip(I[-2:],range(2)))
    p = -inv*P*V
    q = inv*P*U
    def check(x):
        assert all(s.expand(t)==0 for t in x)
    if path:
        a,b,c,d,f,k,l = e
        l2 = w[2]*col[:,0]-w[0]*col[:,2]
        check(l1.T*p-T*d*f*l*s.Matrix([[-1,1]]))
        check(l2.T*p+T*d*f*k*s.Matrix([[-1,1]]))
        check(d*f*l3.T*q-T*F[:,1].T)
        check(l1.T*J*l2-s.Matrix([[T*D*d*f]]))
        check((l*l2-k*l1).T*J*l3+s.Matrix([[2*k*l*T*G]]))
    else:
        a,b,c,d,k,h = e
        delta = s.Matrix([[-1,1,0]])
        check(l1.T*p+T*c*d*delta)
        check(l3.T*q+T*a*b*delta)
        check(l1.T*J*l3+s.Matrix([[T*G]]))
    return e,s.expand(D),G,T,A,B,F


def faces(rows,path):
    e,D,G,T,A,B,F = rows
    def terms(p,positive=True):
        out=[]
        for mon,c in s.Poly(p,*e).terms():
            assert c==1 or (not positive and c==-1)
            assert max(mon)==1
            out.append(sum(x<<j for j,x in enumerate(mon)))
        return set(out)
    def low(p):
        return [min((word&mask).bit_count() for word in terms(p,False))
                for mask in range(1,2**len(e)-1)]
    for M in [A,B]:
        for i,j in combinations(range(M.rows),2):
            assert terms(-M[i,j])<=terms(M[i,i])&terms(M[j,j])
    for i,j in product(range(F.rows),range(F.cols)):
        assert terms(F[i,j],False)<=terms(A[i,i])&terms(B[j,j])
    def diagonal(M):
        return [low(M[i,i]) for i in range(M.rows)]
    aa,bb = map(diagonal,(A,B))
    dd,gg,tt = map(low,(D,G,T))
    log = json.loads((BASE/('path.json' if path else 'paired.json')).read_text())['convergence']
    n = 0
    if path:
        assert [len(terms(P)) for P in [D,G,B[1,1],*A.diagonal()]]==log['tree_terms']
        for row in log['faces']:
            i,j = row['extremes']
            f = low(F[i,1])
            d1,d2 = Counter(),Counter()
            for u in range(len(dd)):
                m = 4*(u+1).bit_count()-aa[i][u]-aa[j][u]-4*tt[u]
                d1[m+2*(dd[u]+f[u]-tt[u])-aa[i][u]-bb[1][u]]+=1
                d2[m+2*((u+1)&120).bit_count()-2*bb[1][u]]+=1
            for x,name in [(d1,'linear'),(d2,'cubic')]:
                assert min(x)>0 and dict(x)==dict(row[name])
                n += sum(x.values())
    else:
        assert [len(terms(P)) for P in [D,G,T,*A.diagonal(),*B.diagonal()]]==log['trees']
        for row in log['faces']:
            x,y = row['first'],row['second']
            d = Counter()
            for u in range(len(dd)):
                m = 4*(u+1).bit_count()+2*dd[u]-4*tt[u]
                m -= sum(aa[i][u] for i in x)+sum(bb[i][u] for i in y)
                d[m+2*gg[u]-2*tt[u]]+=1
                for i,j in product(set(x)-{2},set(y)-{2}):
                    d[m+2*((u+1)&15).bit_count()-aa[i][u]-bb[j][u]]+=1
            assert min(d)>0 and dict(d)==dict(row['slacks'])
            n += sum(d.values())
    return n


def resistance(rows):
    e,D,G,_,A,B,F = rows
    X,Y,Z,W,U,V,T = R = s.symbols('X Y Z W U V T')
    def invert(polynomial):
        return s.expand(prod(R)*polynomial.subs(dict(zip(e,[1/t for t in R]))))
    def check(x):
        assert s.cancel(x)==0
    D,G,K = map(invert,(D,G,B[1,1]))
    A,F = A.applyfunc(invert),F[:,1].applyfunc(invert)
    M = Y*(V*(X+Z+T)+X*T)
    N = Z*(T*(X+Y+V)+X*V)
    total = W+U+V+T
    check(K-(X+Y+V)*(X+Z+T)+X**2)
    check(G-(W+U)*K-M-N)
    check(D*K-X*Y*Z*G-(W*K+M)*(U*K+N))
    check(A[2,2]-(X+Y+V)*total+V**2)
    check(A[0,0]-(Y+Z+V+T)*total+(V+T)**2)
    log = json.loads((BASE/'path_right.json').read_text())
    for i,j in permutations(range(3),2):
        c,d = map(s.sympify,log['rationalized'][str((i,j))])
        check(A[i,i]*A[j,j]-A[i,j]**2-total*G)
        check(c*G+F[i]*A[j,j]-F[j]*A[i,j])
        check(d*G-F[j]*A[i,i]+F[i]*A[i,j])
    a = X+Y+V
    r = (Y+V)/a
    b = Z+T+a*r*(1-r)
    check(K-a*b)
    check(M/K-V*Y/a-X*Y*(V*X/a+T)/K)
    check(N/K-Z*T/b-Z*X*V/K)
    check((G/K).subs(U,1-W-T-V)-1+V**2/a+(T+(1-r)*V)**2/b)
    w = V+T
    a = Y+Z+w
    r = (Y+V)/a
    b = X+a*r*(1-r)
    check(K-a*b)
    check((G/K).subs(U,1-W-T-V)-1+w**2/a+(V-r*w)**2/b)
    return len(log['rationalized'])


def bounds():
    from fractions import Fraction as Q
    from math import isqrt
    # Jensen on rectangular cells with measure 2 r b^2 dr db dV.
    cuts = [1-Q(8-i,8)**2 for i in range(9)]
    powers = [[(b**k-a**k)/k for k in range(1,8)] for a,b in zip(cuts,cuts[1:])]
    lower = 0
    for R,B,V in product(powers,repeat=3):
        def E(i,j,k):
            return 2*R[i+1]*B[2+2*j]*V[k]
        mass = E(0,0,0)
        integral = (E(0,1,0)-E(0,1,1)+E(0,0,1)-E(1,0,1)
                    -E(1,2,1)+E(1,2,2)-E(1,1,2)+E(2,1,2))
        assert integral>0
        lower += isqrt(10**12*mass**3//integral)
    assert lower > 644000
    # Improvement of the 1/6 split upper bound.
    d,y,z = s.symbols('d y z',positive=True)
    f = ((d*y)**2+2*d*y*(1-y)*s.Rational(2,5)+(1-y)**2*s.Rational(8,35))
    P = s.integrate((1-d)*f/5,(d,0,1))
    assert s.expand(P-s.Rational(32,2025)-s.Rational(9,700)*(y-s.Rational(20,27))**2)==0
    primitive = (z+1)/(z*z+1)+s.log(z+1)-s.log(1+z*z)/2+2*s.atan(z)
    assert s.cancel(s.diff(primitive,z)-4/((1+z)*(1+z*z)**2))==0
    J = Q(2,9)*(2-Q(161,250)-Q(64,2025))
    assert J==Q(26819,91125)<Q(59,200)
    L = Q(8,9)*sum(2*prod(Q(2*j,2*j+1) for j in range(1,k+3))
                     *(1+Q(2,2*k+7))/((k+2)*(k+3)) for k in range(4))
    assert L==Q(2152064,6081075)>Q(757,2160)
    return dict(jensen_cells=8**3,millionths=lower,J_upper=str(J),L_lower=str(L))


def leading(rows):
    """Evaluate the depth and angular zero pieces by explicit ordered cones."""
    from functools import cache
    e,D,G,T,A,B,F = rows
    path = len(e)==7
    def masks(p):
        out = []
        for i in p[:-1]:
            out.append((out[-1] if out else 0)+(1<<i))
        return out
    orders = [masks(p) for p in permutations(range(len(e)))]
    n = 1<<len(e)
    @cache
    def powers(polynomial):
        return [(c,[sum(m[j] for j in range(len(e)) if mask>>j&1) for mask in range(n)])
                for m,c in s.Poly(polynomial,*e).terms()]
    @cache
    def val(p):
        return list(map(min,zip(*(d for _,d in powers(p)))))
    @cache
    def cone(numerator,den):
        base = [4*u.bit_count()-sum(b*val(q)[u] for q,b in den) for u in range(n)]
        count = Counter()
        for coeff,d in powers(numerator):
            exps = [i+2*j for i,j in zip(base,d)]
            assert not exps[-1] and min(exps[1:-1])>0
            for order in orders:
                count[prod(exps[i] for i in order)] += int(coeff)
        measure = prod(s.Integer(len(powers(q)))**(-s.Rational(b,2)) for q,b in den)
        return measure*sum(s.Rational(c*2**(len(e)-1),k) for k,c in count.items())
    pi = s.pi
    if path:
        def path_constant(i,j):
            v = 0
            for a,b,sign in [(i,j,-1),(j,i,1)]:
                pair = ((A[a,a],2),(A[b,b],1))
                v += sign*(cone(D*F[a,1],pair+((G,6),(B[1,1],1)))
                         -cone(prod(e[3:])*F[a,1],pair+((G,4),(B[1,1],3))))
            return s.expand(3*v/(128*pi**2))
        values = {}
        for i,j in [(1,2),(1,0),(0,2)]:
            values[i,j] = path_constant(i,j)
            values[j,i] = -values[i,j]
        return values
    delta = (-1,1,0)
    def pair_constant(i,j,r,t):
        den = ((A[i,i],1),(A[j,j],1),(B[r,r],1),(B[t,t],1))
        con = cone(D*G,den+((T,6),))
        linear = 0
        for a,sgn in [(i,-1),(j,1)]:
            for b,sign in [(r,-1),(t,1)]:
                if delta[a] and delta[b]:
                    linear += (sgn*delta[a]*sign*delta[b]
                               *cone(D*prod(e[:4]),den+((A[a,a],1),(B[b,b],1),(T,4))))
        return (3*con/(16*pi**3),-3*linear/(128*pi**2))
    return {(i,j,r,t):pair_constant(i,j,r,t) for i,j in ((0,1),(0,2),(2,1))
            for r,t in permutations(range(3),2)}


def fusion(N,x):
    # Product over the N auxiliary lines, retaining the common angle shift.
    j = s.Symbol('j',integer=True)
    alpha = N*x/2
    logs = [0]
    coeff = [1]
    for n in range(1,5):
        target = (-1)**(n-1)*((N-1-alpha)**n-(N-alpha)**n)/n
        for k in range(1,n):
            target -= logs[k]*s.binomial(-k,n-k)*s.summation(j**(n-k),(j,0,N-1))
        logs.append(s.cancel(target/N))
        coeff.append(s.expand(sum(k*logs[k]*coeff[n-k] for k in range(1,n+1))/n))
    return s.Matrix([sum(alpha**(3-i)*coeff[i] for i in range(4)),coeff[4]])


def matrix(path,pair):
    log = json.loads((BASE/'assembly.json').read_text())
    census = json.loads((BASE/'four_census.json').read_text())['rows']
    separate = json.loads(Path(__file__).with_name('2026-12-13-crossing-four.json').read_text())
    pi = s.pi
    N,x = s.symbols('N x')
    A,B,C,D,J,L = s.symbols('A B C D J L')
    loc = {str(v):v for v in (N,x,A,B,C,D,J,L)}
    def read(u):
        return s.sympify(u,locals=loc)
    def vector(row):
        return s.Matrix(list(map(read,row)))
    def check(a,b):
        assert all(s.expand(t)==0 for t in a-b)
    cosine,sine = s.Rational(3,5),s.Rational(4,5)
    w0 = (sine**3/pi)**4*((pi/2)**4/24)**2
    ordinary = {k:s.zeros(2,1) for k in log['sectors']}
    leading = {k:s.zeros(2,1) for k in ordinary}
    ring = json.loads((BASE/'ring.json').read_text())
    shell = json.loads((BASE/'series.json').read_text())['shells']
    for ij,v in zip([(1,2),(1,0),(0,2)],shell['path_zero']):
        assert s.expand(path[ij]-read(v))==0
    for i,j,k,l,v in shell['paired_zero']:
        assert s.expand(pair[i,j,k,l][1]-read(v))==0
    paired = s.Matrix([[A,B,C],[B,D,B],[C,B,A]])
    cases = []
    for row in census:
        u,v = row['first'],row['second']
        color = vector([row['P'],row['I']])
        n = len(row['vertices'])
        if not n:
            sector = 'exchange'
            f = read(separate['exchange_by_order'][''.join(str(i+1) for i in v)])
            f = f.subs({s.Symbol('g'):pi**(-2),s.Symbol('h'):s.zeta(3)*pi**(-2)})
            t = w0
        if n==2:
            sector = 'paired'
            idx = tuple([0,1,5].index(t) for t in (u[0],u[-1]))+tuple(
                [2,3,5].index(t) for t in (v[0],v[-1]))
            a,b = pair[idx]
            t = sine*(cosine*a+sine**2*b)
            rev = v.index(2)>v.index(3)
            j = v.index(5)
            f = paired[u.index(5),2-j] if rev else -paired[u.index(5),j]
            assert (b>0)==bool(rev)
            cases.append((idx,rev))
        if n==3:
            sector = 'path'
            order = u if len(u)==3 else v
            f = 3*(-2*J if order[1]==1 else J-L)/(64*pi**2)
            t = sine*path[tuple([1,0,2][i] for i in (order[0],order[-1]))]
        if n==4:
            sector = 'ring'
            f = read(ring['perpendicular'][2 if u==[0,2] else 0])
            t = f*sine
        ordinary[sector] += f*color
        leading[sector] += t*color
    for label in ordinary:
        check(ordinary[label],vector(log['perpendicular'][label]))
        check(leading[label],vector(log['leading_shell_cosine_three_fifths'][label]))
    for row in json.loads((BASE/'paired.json').read_text())['perpendicular']:
        assert (tuple(row['first']+row['second']),row['sign']==1) in cases
    full = sum(ordinary.values(),s.zeros(2,1))
    def swap(w):
        return (23/(96*pi**2)-7*s.zeta(3)/(64*pi**2)-s.Rational(5,576)
                +s.Rational(9,128)+9/(8*pi**2)-5*pi**2/256
                +3*J/(16*pi**2)-2*A+1/(24*w**4))
    assert s.cancel(full[0]-N*(N**2-4)*swap(N))==0
    assert full[0].subs(N,2).expand()==0
    compare = fusion(N,x)
    check(compare,vector(log['comparison']))
    ward = vector(log['perpendicular']['ward'])
    gamma = N**2/144+N**2/(48*pi**2)+s.Rational(1,24)
    check(ward,8*gamma*s.Matrix([N/4-1/N,s.Rational(1,4)+1/(2*N**2)]))
    u,v = (read(log['perpendicular_residual'][k]) for k in 'uv')
    check(full+ward-compare.subs(x,s.Rational(1,2)),
          s.Matrix([N*(N**2-4)*u,3*u+(N**2-1)*v]))
    # Strict rational upper bound for the swap channel at all N >= 3.
    R = s.Rational
    mach = 16*sum((-1)**j*R(1,(2*j+1)*5**(2*j+1)) for j in range(4))-R(4,239)
    assert mach > R(333,106)
    assert sum(R(1,k**3) for k in range(1,17)) > R(6,5)
    bound = swap(s.Integer(3)).subs({A:0,J:R(59,200),s.zeta(3):R(6,5),pi:R(333,106)})
    assert bound < R(-1,30000)
    # Remaining ordinary channel, and both corrected channels for N >= 3.
    g = 1/pi**2
    h = g*s.zeta(3)
    K = -15*pi**2/128+R(157,576)+91*g/12+7*h/16
    C0 = 15*pi**2/256-R(149,1152)-335*g/96-49*h/64
    assert s.cancel(full[1]-N**2*(K+9*J*g/16)-C0-1/(8*N**2)-1/(24*N**4)
                    +6*A-(N**2-1)*(4*B-2*C-D-3*L*g/8))==0
    p,q = R(333,106),R(22,7)
    assert 16*sum((-1)**j*R(1,(2*j+1)*5**(2*j+1)) for j in range(3)) \
        -4*(R(1,239)-R(1,3*239**3)) < q
    assert sum(R(1,k**3) for k in range(1,17))+R(1,512) < R(121,100)
    T = 1/(4*p**2)-R(1,48)
    K1 = K.subs({pi:p,s.zeta(3):R(121,100)})
    C1 = C0.subs({pi:q,s.zeta(3):R(6,5)})
    assert C1>0
    def identity(n):
        return K1+9*R(59,200)/(16*p**2)+T+C1/n**2+R(1,8*n**4)+R(1,24*n**6)
    iq = identity(3)+(2+R(4,9))*(R(1,144)+1/(48*p**2)+R(1,216))
    pq = ((R(23,96)-7*R(121,100)/64+R(9,8))/q**2-R(5,576)+R(9,128)
          -5*q**2/256-T+R(1,72)+1/(24*q**2))
    assert identity(2) < -R(1,32) and iq < -R(1,200) and pq > R(7,1000)
    return dict(census=len(census),pair_signs=len(cases),perpendicular=True,
                identity_upper=str(identity(2)),corrected_identity_upper=str(iq),
                corrected_swap_lower=str(pq),
                leading_shell=True,comparison=True,swap_upper=str(bound))


def main():
    path,pair = map(network,(PATH,PAIR))
    print(json.dumps(dict(path_slacks=faces(path,True),paired_slacks=faces(pair,False),
                          orders=resistance(path),bounds=bounds(),
                          assembly=matrix(leading(path),leading(pair))),indent=2))


if __name__=='__main__':
    main()
