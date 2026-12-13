"""Independent null-frame checks for the untwisted stationary resolution."""
from collections import Counter
from itertools import combinations,combinations_with_replacement,permutations,product
from math import comb
from pathlib import Path
import json
from flint import fmpz_mat

D = range(11)
S = range(32)


def dual(i):
    return (i+5)%10 if i<10 else 10


def gamma(word,s):
    """Lower Clifford word. Null creation, twice contraction, negative parity."""
    c = 1
    for i in reversed(word):
        if i==10:
            c *= -(-1)**s.bit_count()
            continue
        b = 1<<(i%5)
        if bool(s&b)==(i<5):
            return 0,0
        c *= (-1)**(s&(b-1)).bit_count()*(2 if i>=5 else 1)
        s ^= b
    return s,c


def symbol(p):
    norm = sum(p[i]*p[dual(i)] for i in D)
    sym = list(combinations_with_replacement(D,2))
    G = fmpz_mat(66,11)
    K = fmpz_mat(66,66)
    for r,(i,j) in enumerate(sym):
        for a in D:
            G[r,a] = p[i]*(a==j)+p[j]*(a==i)
        for t,(a,b) in enumerate(sym):
            def h(u,v):
                return int((min(u,v),max(u,v))==(a,b))
            tr = sum(h(u,dual(u)) for u in D)
            u = [sum(p[dual(k)]*h(k,l) for k in D) for l in (i,j)]
            ph = (1+int(a!=b))*p[dual(a)]*p[dual(b)]
            K[r,t] = (norm*h(i,j)+p[i]*p[j]*tr-p[i]*u[1]-p[j]*u[0]
                      -(dual(i)==j)*(norm*tr-ph))
    assert K*G==fmpz_mat(66,11)
    metric = [K.rank(),G.rank()]

    V = fmpz_mat(352,32)
    R = fmpz_mat(352,352)
    for i,s in product(D,S):
        V[32*i+s,s] = p[i]
        for j,k in product(D,D):
            if not p[k]:
                continue
            # Covariant p_k and upper gamma indices. In the null frame
            # Clifford products on distinct indices still require trace terms.
            for word,a in [((i,k,j),1),((j,),-(dual(i)==k)),((k,),int(dual(i)==j)),
                           ((i,),-(dual(k)==j))]:
                u,v = gamma(tuple(map(dual,word)),s)
                R[32*i+u,32*j+s] += p[k]*a*v
    assert R*V==fmpz_mat(352,32)
    gravitino = [R.rank(),V.rank()]

    levels = [list(combinations(D,k)) for k in range(5)]
    W = []
    for low,high in zip(levels,levels[1:]):
        W.append(fmpz_mat([[sum((-1)**i*p[j] for i,j in enumerate(w)
                                if w[:i]+w[i+1:]==u) for u in low] for w in high]))
    I = fmpz_mat([[sum((-1)**i*p[dual(j)] for i,j in enumerate(w)
                        if w[:i]+w[i+1:]==u) for w in levels[4]] for u in levels[3]])
    W[-1] = I*W[-1]
    for f,g in zip(W,W[1:]):
        assert g*f==fmpz_mat(g.nrows(),f.ncols())
    form = [f.rank() for f in reversed(W)]
    assert metric==[55 if norm else 11,11]
    assert gravitino==[320 if norm else 192,32]
    assert form==[120 if norm else 36,45,10,1]
    return dict(p=p,p_squared=norm,metric=metric,gravitino=gravitino,form=form)


def ten():
    # All indices label a null basis in the order of this program.
    C = {}
    for i in range(5):
        j = (i+1)%5
        for row in [(i,i+5,10),(i+5,j,j+5)]:
            for t in permutations(range(3)):
                C[tuple(row[j] for j in t)] = (-1)**sum(a>b for a,b in combinations(t,2))
    eigen = [i%5+1 for i in range(10)]+[6]
    contraction = {(i,j):sum(C.get((i,a,b),0)*C.get((j,dual(a),dual(b)),0)
                               for a,b in product(D,D)) for i,j in product(D,D)}
    vector = [sum(C.get((dual(i),j,k),0)*eigen[j]*contraction[dual(j),dual(k)]
                  for j,k in product(D,D)) for i in D]
    assert vector==[-10,-8,-6,-4,-2,0,0,0,0,0,0]
    frame = [[a*eigen[i]**r for i,a in enumerate(vector)] for r in range(5)]
    det = int(fmpz_mat([v[:5] for v in frame]).det())
    state = {0:1}
    for w in reversed(frame):
        out = Counter()
        for i,v in enumerate(w):
            for s,c in state.items():
                k,a = gamma((i,),s)
                out[k] += v*a*c
        state = {k:v for k,v in out.items() if v}
    assert state=={31:det} and det==-1105920
    return dict(vector=vector,determinant=det,top_component=state[31],
                ten_vacua_nonzero_coefficient=det**3)


def bounds():
    # Twice ordinary engineering mass, ghost number. Lorentz pair split.
    grading = [(0,0),(0,0),(1,0),(-2,1),(-1,1),(-2,1),(-4,2),(-6,3)]
    awards = []
    for d,g in grading:
        assert d+2*g>=0
        deg = g+1
        cost = 4-d-2*deg
        assert 2*cost>=deg
        awards.append([d,g,cost,deg])
    # (multiplicity, doubled mass, ghost number, resolution)
    witnesses = [
        [(8,2,0,0),(2,0,0,0)],
        [(8,10,-4,4),(16,-4,2,0)],
        [(10,-1,1,0),(5,5,-2,2),(1,1,0,0)]]
    values = [[sum(row[0]*row[i] for row in terms) for i in range(1,4)] for terms in witnesses]
    assert values==[[16,0,0],[16,0,32],[16,0,10]]
    return dict(doubled_mass_ghost_dual_cost_dual_resolution=awards,
                witness_mass2_ghost_resolution=values)


def replay():
    for i,j,s in product(D,D,S):
        u,a = gamma((i,j),s)
        v,b = gamma((j,i),s)
        assert all(a*(t==u)+b*(t==v)==2*(dual(i)==j)*(t==s) for t in {s,u,v})
    symbols = [symbol(p) for p in [[1]+[0]*10,[0]*10+[1],[1,0,2,0,0,2,0,3,0,0,-1]]]
    ref = Path(__file__).resolve().parents[2]/'explore/sugra-11d-qme/curvature-coupling/superspace/lift.json'
    rows = json.loads(ref.read_text())['prolongations']
    for r,h,f,c in rows:
        # Homogeneous jet ranks from the direct polynomial right inverse.
        d = comb(10+r,10)
        e = comb(9+r,10)
        assert (h,f)==(66*d-11*e,352*d-32*e)
        assert c==sum((-1)**j*comb(11,3-j)*comb(10+r-j,10) for j in range(4))
    return dict(null_frame_symbols=symbols,prolongation_rows=len(rows),
                grading=bounds(),shift=ten())


if __name__=='__main__':
    print(json.dumps(replay(),indent=2))
