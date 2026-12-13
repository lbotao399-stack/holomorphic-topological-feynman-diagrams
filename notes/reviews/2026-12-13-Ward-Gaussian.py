"""Independent span determinants and the local square identity. Run with python-flint."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, permutations, product
from math import factorial, prod
from pathlib import Path
import json
import sys
from flint import fmpz_mat, fmpz_mpoly_ctx

chambers = Path(__file__).resolve().parents[2]/'explore/line-defects/4d-cs-crossing/chambers'
sys.path.insert(0,str(chambers))
import gaussian
import links


def square(index):
    # 0 is the bridge attachment, 1 and 2 carry the two Wilson slots,
    # 3 carries the degree-one test. -3 is the fixed exterior bulk point.
    pq = {168:(0,2),240:(1,2)}[index]
    edges = [(-1,1),(-2,2),(0,1),(2,3)]
    edges += {168:[(0,3),(1,2)],240:[(0,2),(1,3)]}[index]+[(0,-3)]
    ctx = fmpz_mpoly_ctx.get('e,f,g,t,r,q,theta,kappa,a,y'.split(','))
    e,f,g,t,r,q,theta,kappa,a,y = ctx.gens()
    K = [[e,f,g],[f,t,r],[g,r,q]]
    p,s = pq
    for row in K:
        row.append(theta*row[p]+(1-theta)*row[s])
    K.append([theta*u+(1-theta)*v for u,v in zip(K[p],K[s])])
    K[3][3] += kappa
    mu = {i:a*row[0] for i,row in enumerate(K)}
    mu[-3] = ctx.constant(1)
    U = [mu.get(i,0)-mu.get(j,0) for i,j in edges]
    V = [[(K[i][k] if i>=0 else 0)-(K[j][k] if j>=0 else 0) for k in range(4)]
         for i,j in edges]

    def pair(i,j):
        b,c = edges[j]
        return (V[i][b] if b>=0 else 0)-(V[i][c] if c>=0 else 0)

    def slot(i,n):
        if i<0:
            return -1-i if i!=-3 and n==0 else None
        return 2+3*i+n

    def row(i,j,n):
        return [int(slot(i,n)==k)-int(slot(j,n)==k) for k in range(14)]

    rows = [[row(i,j,n) for n in range(3)] for i,j in edges]
    out = {}
    count = 0
    for edge in range(2,6):
        options = set(range(7))-{edge}
        values = [0,0]
        for z in combinations(sorted(options),3):
            h,i,j = sorted(options-set(z))
            omit = [2 if k in z else 0 if k==edge else 1 for k in range(7)]
            det = -int(fmpz_mat([c for k,rs in enumerate(rows)
                                 for n,c in enumerate(rs) if n!=omit[k]]).det())
            if not det:
                continue
            count += 1
            # Twice the real cubic moment. Pair uses K rather than K/2.
            moment = 2*y**3*U[h]*U[i]*U[j]+y*(
                U[h]*pair(i,j)+U[i]*pair(j,h)+U[j]*pair(h,i))
            values[0] += det*moment*prod(U[k] for k in z)
            values[1] += det*moment*sum(V[k][3]*prod(U[l] for l in z if l!=k)
                                      for k in z)
        out[edge] = values
    residual = e*f*(r-q)+e*g*(r-t)+f*f*q-2*f*g*r+g*g*t
    factor = (-1 if index==168 else 1)*y*K[0][3]*a*a*residual
    assert factor
    for n in (0,1):
        coeffs = [sum(v[n]*(int(edges[k][0]==i)-int(edges[k][1]==i))
                      for k,v in out.items()) for i in range(4)]
        for i,c in enumerate(coeffs):
            expected = n*factor*(int(i==3)-theta*int(i==p)-(1-theta)*int(i==s))
            assert c==expected
    return dict(nonzero_minors=count, test_neighbours=list(pq), factor_monomials=len(factor))


def matrix(edges,t,n,base):
    # Ground all indices strictly below base.
    D = fmpz_mat([[int(i==k)-int(j==k) for k in range(base,n)] for i,j in edges])
    TD = fmpz_mat([[s*v for v in row] for row,s in zip(D.tolist(),t)])
    M = D.transpose()*TD
    d = int(M.det())
    assert d>0
    adj = fmpz_mat([[int(x) for x in row] for row in (M.inv()*d).tolist()])
    assert adj*M==fmpz_mat([[d*int(i==j) for j in range(n-base)] for i in range(n-base)])
    return d,D,adj


def flag_and_edges(t,l):
    flags = list(range(l))+[a for triple in t for a in triple]
    order = sorted(range(len(flags)),key=lambda i:(isinstance(flags[i],str),flags[i]))
    owners = [i if i<l else l+(i-l)//3 for i in order]
    edges = list(zip(owners[:-2:2],owners[1:-2:2]))
    sign = 1
    while order:
        i = order.pop()
        sign *= (-1)**sum(j>i for j in order)
    return sign,edges,owners[-2]-l,owners[-1]-l


def add_monomial(coeff,edges,W,numerator):
    # Expand products of x_i-x_j with x_0=0.
    for bits in product((0,1),repeat=len(W)):
        idx = tuple(sorted(edges[k][b] for k,b in zip(W,bits)))
        if 0 not in idx:
            coeff[idx] += (-1)**sum(bits)*numerator


def span(t,l,heats,jets,p):
    """Use original dT_0 and d(T_last-T_0). Keep all edge signs and factors of 2."""
    flag,edges,X,Y = flag_and_edges(t,l)
    v,n,E = len(t),len(t)+l,len(edges)
    h0 = E-v
    L = E-n+1
    J = sum(jets)
    q = h0+J-p
    extra = tuple(i for i,j in enumerate(jets) for _ in range(j))
    assert h0 in (2,4) and p>=1 and q>=1
    xdet,_,_ = matrix(edges,heats,n,1)
    det,D,adj = matrix(edges,heats,n,l)
    H = D*adj
    K = H*D.transpose()
    H,K = [[[int(z) for z in row] for row in A.tolist()] for A in (H,K)]
    def col(i,axis):
        if i<l:
            return i if axis==0 else None
        return l+3*(i-l)+axis
    def row(i,j,axis):
        return [int(col(i,axis)==k)-int(col(j,axis)==k) for k in range(l+3*v)]
    start = [row(0,-1,0),row(l-1,0,0)]
    rows = [[row(i,j,axis) for axis in range(3)] for i,j in edges]
    dst = defaultdict(int)
    wick = {}
    num_minors = 0
    for W in combinations(range(E),L+1):
        remain = sorted(set(range(E))-set(W))
        # The x block is square already, so a forest test removes many minors.
        if not fmpz_mat([r[:n] for r in [
              [int(i==0) for i in range(n)],[int(i==l-1) for i in range(n)]]]+[
              [int(i==a)-int(i==b) for i in range(n)] for a,b in (edges[k] for k in remain)]).det():
            continue
        total = 0
        for z in combinations(remain,h0):
            y = [k for k in remain if k not in z]
            omit = [2 if k in z else 0 if k in W else 1 for k in range(E)]
            A = start+[r for i,rs in enumerate(rows) for j,r in enumerate(rs) if j!=omit[i]]
            d = int(fmpz_mat(A).det())
            if not d:
                continue
            num_minors += 1
            if h0==2:
                real = K[y[0]][y[1]]
            else:
                i,j,k,u = y
                real = K[i][j]*K[k][u]+K[i][k]*K[j][u]+K[i][u]*K[j][k]
            if z not in wick:
                barred = z+extra
                wick[z] = factorial(p)*factorial(q)*sum(
                    prod(H[k][X if i in A else Y] for i,k in enumerate(barred))
                    for A in combinations(range(len(barred)),p))
            total += d*real*wick[z]*2**len(z)*(-1)**len(y)
        add_monomial(dst,edges,W,total)
    # 2 d(span), heat numerator, real pair denominators, spectral denominators.
    factor = Q(flag*(-1)**(E+v+J)*2*prod(heats)*prod(heats[k] for k in extra),
               2**(E+h0//2)*det**(h0+J+h0//2))
    direct = {k:factor*u for k,u in dst.items() if u}
    g = gaussian.GaussianLink(t)
    state = g.at(heats,jets,p)
    assert state.radicand==Q(1,xdet*det**3)
    ref = defaultdict(Q)
    for W,u in state.poly.items():
        add_monomial(ref,edges,W,state.common*u)
    assert direct=={tuple(sorted(k+(l-1,))):u for k,u in ref.items() if u}
    return num_minors,direct,state


def replay():
    from degree import alternated
    shapes = defaultdict(list)
    for i,(w,t,aut) in enumerate(links.representatives(4)):
        if len(w) in (3,4) and not links.Link(w,t).zero:
            assert aut==1
            shapes[t].append((i,w))
    counts = Counter()
    digest = sha256()
    nonempty = []
    for t,rows in shapes.items():
        i,w = rows[0]
        l = len(w)
        times = [11*k*k+23*k+17 for k in range(len(t)+4)]
        n,poly,st = span(t,l,times,[0]*l,1)
        digest.update(str((i,sorted(poly.items()),st.radicand)).encode())
        counts['nonzero_span_minors'] += n
        counts['full_span_polynomial_coefficients'] += len(poly)
        counts['shapes'] += 1
        _,eds,X,Y = flag_and_edges(t,l)
        def neighbours(u):
            return {a if b==u+l else b for a,b in eds if u+l in (a,b)}
        adjacent = l+X in neighbours(Y)
        parallel = neighbours(X)==neighbours(Y)
        if i in (168,240):
            assert (X,Y)==({168:2,240:5}[i],4)
            assert eds==[(j,l+x) for j,x in enumerate({168:(1,3,4,5),240:(1,2,3,4)}[i])]+[
                (l+x,l+y) for x,y in [(0,1),(0,2),(0,3),(1,4),(2,5),(3,5)]]
        zero = adjacent or parallel or i in (168,240)
        if not zero:
            nonempty.append(i)
        counts['adjacent'] += len(rows)*adjacent
        counts['parallel'] += len(rows)*parallel
        counts['square'] += len(rows)*(i in (168,240))
        for word in permutations(range(l)):
            counts['all_orders'] += 1
            assert bool(st.chamber(word))== (not zero)
        for j,w in rows:
            counts['orbits'] += 1
            if not zero:
                counts['surviving_geometric'] += 1
                counts['surviving_color'] += int(bool(alternated(w,t)))
        if i in (120,168,240,348,408,528):
            jets = [1,0,2,2][:l]
            n,poly,st = span(t,l,times,jets,1)
            counts['decorated_controls'] += 1
            if zero:
                assert not any(st.chamber(w) for _,w in rows)
    assert counts['orbits']==456 and counts['surviving_geometric']==363
    assert counts['surviving_color']==335
    chain = (('X',0,3),(3,1,4),('Y',2,4))
    for k in range(9):
        times = [1+k*(i+1)**2 for i in range(5)]
        _,poly,st = span(chain,3,times,[0,0,0],1)
        a,b,c,s,t = map(Q,times)
        u,v = a*s/(a+s),c*t/(c+t)
        B = b+u+v
        C = b/(8*B**3)*(a*s/(a+s)**3)*(c*t/(c+t)**3)
        assert poly[(2,)]>0 and poly[(2,)]**2*st.radicand==C*C*B/(u*b*v)
        counts['three_vertex_normalizations'] += 1
    return dict(local_square={i:square(i) for i in (168,240)},counts=dict(counts),
                surviving_shape_indices=nonempty,span_digest=digest.hexdigest())


if __name__=='__main__':
    print(json.dumps(replay(),indent=2))
