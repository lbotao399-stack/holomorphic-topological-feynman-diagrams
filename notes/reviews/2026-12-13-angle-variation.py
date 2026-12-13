"""Original rotating one-input graphs and an independent eigenchannel check."""
from itertools import combinations, permutations, product
from math import factorial
import json

import sympy as S


def equal(left, right):
    assert S.cancel(left-right) == 0


def angular_graphs():
    # Connected links. No self-contractions, parallel pairs or triangles.
    result = set()
    counts = {}
    for n in range(1,7):
        m = 7-n
        edges = (3*n-m-1)//2
        if edges < n-1 or edges > (3*(n-1)-1)//2:
            continue
        for graph in combinations(combinations(range(n),2),edges):
            if any(2*sum(i in sub and j in sub for i,j in graph)>=3*(size-1)
                   for size in range(2,n+1) for sub in combinations(range(n),size)):
                continue
            deg = [sum(i in edge for edge in graph) for i in range(n)]
            if min(deg)==0 or max(deg)>3:
                continue
            for test in range(n):
                slots = [3-d-int(i==test) for i,d in enumerate(deg)]
                if min(slots)<0 or sum(max(0,a-1) for a in slots)>1:
                    continue
                tag = (n,tuple(sorted(deg)),deg[test],tuple(sorted(slots)))
                result.add(tag)
                counts[n] = counts.get(n,0)+1
    assert result == {(3,(1,1,2),1,(1,1,2)),(4,(2,2,2,2),2,(0,1,1,1))}
    return counts


def add(a,b):
    out = dict(a)
    for k,v in b.items():
        out[k] = out.get(k,0)+v
    return {k:w for k,v in out.items() if (w:=S.expand(v))}


def scale(c,d):
    return {k:c*v for k,v in d.items()}


def wedge(a,b):
    out = {}
    for i,p in a.items():
        for j,q in b.items():
            if i&j:
                continue
            exponent = sum((j>>k).bit_count() for k in range(12) if i>>k&1)
            out[i|j] = out.get(i|j,0)+(-1)**exponent*p*q
    return {k:t for k,v in out.items() if (t:=S.expand(v))}


def chain():
    coords = [S.symbols(f'x{i} y{i} b{i}') for i in range(3)]
    coords += [(j,0,0) for j in (0,1,*S.symbols("p t"))]
    dirs = [[{1<<(3*i+j):1} for j in range(3)] for i in range(3)]
    dirs += [[{}]*3,[{}]*3,[{1<<9:1},{},{}],[{1<<10:1},{},{}]]

    def edge(i,j):
        x,y,b = [u-v for u,v in zip(coords[i],coords[j])]
        dx,dy,db = [add(u,scale(-1,v)) for u,v in zip(dirs[i],dirs[j])]
        dx,dy = add(dx,{1<<11:-y}),add(dy,{1<<11:x})
        return add(scale(x,wedge(dy,db)),
                   add(scale(y,wedge(db,dx)),scale(2*b,wedge(dx,dy))))

    value = {0:S.S.One}
    for i,j in [(3,0),(4,0),(5,1),(6,2),(0,1),(1,2)]:
        value = wedge(value,edge(i,j))
    assert set(value)=={4095}
    y0,y1,y2 = y = [coords[i][1] for i in range(3)]
    b0,b1,b2 = b = [coords[i][2] for i in range(3)]
    num = value[4095]
    equal(num, 8*b0*(b1*y0-b0*y1)*(b2*y1-b1*y2))
    a,d,g,k,l = S.symbols('a d g k l')
    C = S.Matrix([[a,-k,0],[-k,d,-l],[0,-l,g]]).inv()
    equal(C[0,2]*C[1,1],C[0,1]*C[1,2])
    real = 6*num.subs({bj:C[2,j] for j,bj in enumerate(b)})
    value = sum(C[i,j]*real.diff(yi,yj)/4 for i,yi in enumerate(y)
                for j,yj in enumerate(y))
    equal(value,0)
    return str(S.factor(num))


def square(order):
    # Contract all matrix-unit pairs, leaving an external traceless X.
    total = 0
    for reverse in product((0,1),repeat=4):
        parent = {}

        def root(k):
            parent.setdefault(k,k)
            if parent[k]!=k:
                parent[k]=root(parent[k])
            return parent[k]

        def join(a,b):
            parent[root(a)]=root(b)

        seen = {}
        for j,word in enumerate([order,"aij","bjk","ckl","Xli"]):
            if j and reverse[j-1]:
                word = word[::-1]
            for h,v in enumerate(word):
                p,q = (j,h),(j,(h+1)%(3 if j else 4))
                if v in seen:
                    r,s = seen[v]
                    join(p,s)
                    join(q,r)
                else:
                    seen[v]=p,q
        a,b = map(root,seen['X'])
        w,z = map(root,[(0,0),(0,3)])
        if a==b:
            continue
        assert a==w and b==z
        total += (-1)**sum(reverse)*N**(len(set(map(root,parent)))-2)
    return total


def moments():
    u = S.symbols('u')
    for r in range(7):
        for s in range(7-r):
            n = r+s+1
            beta = S.integrate(u**r*(1-u)**s,(u,0,1))
            equal(S.factorial(n)*beta,factorial(r)*factorial(s))
    c = {''.join(order):square(order) for order in permutations('abc')}
    assert c == {key:N**3+2*N if key[1]=='b' else 2*N for key in c}
    gamma = N**2/144+N**2/(48*S.pi**2)+S.Rational(1,24)
    bare = (1-2*S.Rational(2,6))*gamma*N/(2*S.pi)
    A,B = S.symbols('A B')
    total = sum(v*(A if key[1]=='b' else B) for key,v in c.items())/2
    solution = S.solve(S.Poly(total-bare,N).all_coeffs(),[A,B],dict=True)[0]
    equal(solution[A],1/(864*S.pi)+1/(288*S.pi**3))
    equal(solution[B],1/(864*S.pi)-1/(576*S.pi**3))
    return dict(color={key:str(v) for key,v in c.items()},
                middle=str(S.expand(solution[A])),outer=str(S.expand(solution[B])),
                bare=str(S.expand(bare)))


def eigen(sign):
    x = S.symbols('x')
    delta = N*(x-S.Rational(1,2))/2
    c1 = sign-1/N
    c2 = sign*(N/4-1/N)+S.Rational(1,4)+1/(2*N**2)
    c3 = sign*(N**2/16+1/(2*N**2))+N/48-5/(12*N)-1/(6*N**3)
    c4 = (sign*(N**3/64+N/48-7/(24*N)-1/(6*N**3))
          -3*N**2/64+S.Rational(13,96)+7/(24*N**2)+1/(24*N**4))
    fourth = c4+3*delta*c3+3*delta**2*c2+delta**3*c1
    compare = (sign*(N**3*x**3/8+N*(-3*x**2/4+3*x/4-S.Rational(1,6))
                     +(3*x/4-S.Rational(2,3))/N-1/(6*N**3))
               +N**2*(-x**3/8+3*x**2/8-x/4)+3*x**2/8-x+S.Rational(13,24)
               +(S.Rational(5,12)-x/4)/N**2+1/(24*N**4))
    equal(fourth,compare)
    return str(S.expand(fourth))


if __name__ == '__main__':
    N = S.symbols('N')
    print(json.dumps(dict(link_markings=angular_graphs(),chain=chain(),square=moments(),
                          symmetric=eigen(1),alternating=eigen(-1)),indent=2))
