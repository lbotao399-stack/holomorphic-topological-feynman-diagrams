"""Tree contraction, paired detector and Dirichlet support, with no production imports."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, permutations, product
from math import factorial
from pathlib import Path
import json
import networkx as nx

ROOT = Path(__file__).resolve().parents[2]/'explore/five-d-cs-costello/order-six'


def read(path):
    return json.loads((ROOT/(path+'.json')).read_text())


def sgn(seq):
    return (-1)**sum(x > y for x,y in combinations(seq, 2))


def det(u,v):
    return u[0]*v[1]-u[1]*v[0]


P = ((1,0),(-1,0),(0,1),(0,-1))
O = tuple(range(4))
perms = list(permutations(O))
detector = read('planar/detector')


def edges(g):
    return [(a,b) for path in g['chains'] for a,b in zip(path,path[1:])]


def ribbons(g):
    # Last-edge spanning tree, root at external slot 3, half-edge labels are
    # 0..3 for marked slots then consecutive oriented edge endpoints.
    E = edges(g)
    vertices = [[] for _ in range(10)] + [[i] for i in O]
    nodes = list(O)
    for i,(a,b) in enumerate(E):
        vertices[a].append(4+2*i)
        vertices[b].append(5+2*i)
        nodes.extend([a,b])
    sign = sgn(sum(vertices, []))
    rev = nx.Graph()
    rev.add_nodes_from(range(14))
    tree = set()
    for i in reversed(range(len(E))):
        a,b = E[i]
        if not nx.has_path(rev,a,b):
            rev.add_edge(a,b)
            tree.update([4+2*i,5+2*i])
    assert len(tree) == 26
    # Recursively merge cyclic words, retaining contracted half-edges
    # as inert tokens for the eventual dual incidences.
    def merge(v,h):
        a,b,c = vertices[v]
        if (mask >> v) & 1:
            a,c = c,a
        order = [a,b,c]
        i = order.index(h) if h is not None else -1
        for d in order[i+1:]+order[:i] if i>=0 else order:
            buf.append(d)
            if d in tree:
                merge(nodes[d^1],d^1)
                buf.append(d^1)
    for mask in range(1<<14):
        buf=[]
        merge(13,None)
        stack=[(-1,0)]
        used=set()
        faces=[[]]
        marks=[]
        for h in buf:
            if h in tree:
                faces[stack[-1][1]].append(h)
            elif h<4:
                marks.append(stack[-1][1])
                faces[stack[-1][1]].append(h)
            elif h//2 not in used:
                faces[stack[-1][1]].append(h)
                used.add(h//2)
                stack.append((h//2,len(faces)))
                faces.append([])
            elif stack[-1][0] == h//2:
                faces[stack.pop()[1]].append(h)
            else:
                break
        else:
            if len(set(marks)) != 1:
                continue
            assert len(faces)==7 and len(stack)==1
            ext = faces.pop(marks[0])
            w = tuple(x for x in ext if x<4)
            w = w[w.index(0):]+w[:w.index(0)]
            yield w,sign*(-1)**mask.bit_count(),ext,faces


def mode(p):
    return p.index(p[0]^1)


def actions(g):
    E = edges(g)
    G = nx.Graph(E)
    assert len(E)==G.number_of_edges()
    ans = []
    for a in nx.algorithms.isomorphism.GraphMatcher(G,G).isomorphisms_iter():
        signs = sgn([a[v] for v in range(14)])*(-1)**sum((a[y],a[x]) in E for x,y in E)
        ans.append((tuple(a[v]-10 for v in range(10,14)),signs))
    assert len(ans)==g['aut']
    return ans


def admissible(adj,ground):
    # Increasing scalar coordinate. DP over subsets, no order enumeration.
    low,high = ground
    @lru_cache(None)
    def count(past):
        if len(past)==6:
            return 1
        ans = 0
        for i,N in enumerate(adj):
            if i in past:
                continue
            after = past | {i}
            if (i in low or N & past) and (i in high or N-after):
                ans += count(after)
        return ans
    return count(frozenset())


# Encode each order by the signs of its 15 pair comparisons.
all_orders = list(permutations(range(6)))
pair_order = list(combinations(range(6),2))
def mask(p):
    return sum(1<<k for k,(i,j) in enumerate(pair_order) if p.index(i)<p.index(j))


@lru_cache(None)
def good_orders(adj,low,high):
    ans=[]
    for p in all_orders:
        if all((i in low or adj[i].intersection(p[:k])) and
               (i in high or adj[i].intersection(p[k+1:])) for k,i in enumerate(p)):
            ans.append(mask(p))
    return tuple(ans)


@lru_cache(None)
def extensions(masks):
    return [[sum(1<<q for q,m in enumerate(masks) if ((m>>j)&1)==t)
             for j in range(15)] for t in range(2)]


@lru_cache(None)
def refined_count(adj,A,B,C):
    rs = good_orders(adj,A,B|C)
    ss = good_orders(adj,C,B)
    plus = good_orders(adj,A,B)
    minus = good_orders(adj,A,C)
    assert len(rs)==admissible(adj,(A,B|C))
    assert len(ss)==admissible(adj,(C,B))
    if not rs or not ss or not plus or not minus:
        return 0
    ex = [extensions(plus),extensions(minus)]
    count = 0
    for r in rs:
        indices = [[col[(r>>j)&1][j] for j in range(15)] for col in ex]
        for s in ss:
            bits = [-1,-1]
            for j in range(15):
                z=((r^s)>>j)&1
                bits[z] &= indices[z][j]
                if not bits[z]:
                    break
            else:
                count+=1
    return count


def support(ribbon,w):
    _,_,ext,faces = ribbon
    face = {h:i for i,f in enumerate(faces) for h in f}
    adj = [{face[h^1] for h in f if h^1 in face} for f in faces]
    points = {}
    x=y=0
    for h in ext:
        if h<4:
            a,b = P[w[h]]
            x,y = x+a,y+b
        else:
            points.setdefault((x,y),set()).add(face[h^1])
    if len(points)!=3:
        return None
    a,b,c=list(points)
    assert abs(det(b,c)+det(c,a)+det(a,b))==1
    # Verify the integral-basis claim using the original 19 columns.
    columns = [[int(4+2*j in f)-int(5+2*j in f) for f in faces] for j in range(19)]
    rem = list(range(6))
    while rem:
        j = next(i for i,row in enumerate(columns) if sum(abs(row[k]) for k in rem)==1)
        rem.remove(next(k for k in rem if columns[j][k]))
    pairs=[]
    for A,B,C in permutations(points.values()):
        pairs.append((admissible(adj,(A,B|C)),admissible(adj,(C,B))))
    old=min(r*s for r,s in pairs)
    adj = tuple(map(frozenset,adj))
    cells=min(refined_count(adj,*args) for args in
              (tuple(map(frozenset,g)) for g in permutations(points.values()) if sorted(g[1]) <= sorted(g[2])))
    assert cells <= old
    return Q(old,2**6*factorial(6)**2), Q(cells,2**6*factorial(6)**2)


def tree():
    # Direct order-six insertions on both terms of the planar word.  Count the
    # three cyclic cuts and the fourth, restoring the ordered 3+3 divisor.
    def atom(p,k):
        m = [P[v] for v in p]
        return sgn(p)*det(*m[:2])**k*det(*m[2:])**(6-k)
    cuts = [O[j:]+O[:j] for j in O]
    values = [sum(atom(w,k) for w in cuts) for k in range(7)]
    assert values[0]==values[-1]==-2 and values[1:6]==values[-2:0:-1]
    theta = read('degree_4')['total']
    norm=[]
    for u in (0,1):
        k2,k3 = -Q(3,20),-Q(1,15)
        k4,k5 = Q(4216,212625)-Q(130727,92897280)*u,Q(53281,3402000)-Q(130727,92897280)*u
        t = (-values[1]*k5/4 + values[2]*k2*k4 - values[3]*k3*k3/8)
        for label,weight in zip(('4','3+1','2+2','2+1+1','1+1+1+1'),
                                (k4,-k3/4,k2*k2,-k2/4,Q(1,16))):
            for word,d,(i,j,k),a,b in theta[label]['coefficients']:
                if d==2 and word==[list(O)]:
                    t+=weight*Q(a,b)*det(P[0],P[1])**i*det(P[0],P[2])**j*det(P[1],P[2])**k
        norm.append(-t/values[0])
    ans=[norm[0],norm[1]-norm[0],Q(0)]
    assert ans==list(map(Q,detector['trees_and_theta']))
    return values,ans


def quadratics():
    x=[Q(),Q(),Q()]
    for i,t in read('planar/squares').items():
        d={v['kind']:list(map(Q,v['normalized'])) for v in t['sectors']}
        for j,(s,p) in enumerate(zip(d['square'],d['pair'])):
            assert s+2*p==0 and -Q(3,20)*s-p/4 == -s/40 == Q(t['total'][j])
            x[j] -= s/80
    assert x==list(map(Q,detector['four_loop']))
    return x


def tables():
    out={}
    for name in ('k4/kernels','six-core/single','six-core/single_mixed','links/cuts','links/repeated','links/parallel'):
        file=read(name)
        for k,t in file.get('details',file).items():
            if k in detector['solved_bare']:
                out[int(k)]=(t.get('source_order',O),t['polynomial'])
    assert set(out)=={4,25,35,41,2261,2270,4084,4316}
    return out


def poly(p,weight,ans,order,terms):
    a,b,c,d = (P[p[j]] for j in order)
    x,y,z=det(a,b),det(d,c),det(a,c)
    for i,j,*v in terms:
        mon=x**(6-i-j)*y**i*z**j
        if mon:
            for k,t in enumerate(v):
                ans[k]+=weight*mon*Q(t)


def inventory():
    graphs = read('census/graphs_10')
    c = read('census/six_loop_colors')
    table = tables()
    cuts,finite = tree()
    finite = [x+y for x,y in zip(finite,quadratics())]
    bound = sharpened = 0
    details=[]
    stats=Counter()
    volume = {(i,tuple(w)):(Q(d),Q(v)) for i,w,d,v in read('planar/volume')['rows']}
    mixed = read('six-core/two')['383']
    ordinary = {(i,tuple(w)):Q(d) for i,w,d in detector['residual']}
    assert len(ordinary)==len(detector['residual'])==68
    for i,(graph,cdata) in enumerate(zip(graphs,c)):
        top = {tuple(t['trace'][0]):dict(t['rank_coefficients'])[6] for t in cdata['bare']
               if 6 in dict(t['rank_coefficients'])}
        if not top:
            continue
        reps=list(ribbons(graph))
        stats.update(graphs=1,planar_orientations=len(reps))
        assert len(reps)==2 and {w:s for w,s,*_ in reps}==top
        aut=actions(graph)
        terms=[]
        for p in perms:
            if any(len(a)==4 and p[a[1]-10]^p[a[2]-10]==1 for a in graph['chains']):
                continue
            for w,s in top.items():
                # Follow colors through the four matrix units E12,E23,E34,E41.
                if all((p[a]+1)%4 == p[b] for a,b in zip(w,w[1:]+w[:1])):
                    terms.append((p,Q(s*sgn(p),2*len(aut))))
        if i in table or i==0:
            val=[Q(),Q(),Q()]
            for p,d in terms:
                if i==0:
                    a,b,c0,e = (P[j] for j in p)
                    val[0]-=d*det(a,b)**3*det(c0,e)**3/1481760000
                else:
                    poly(p,d,val,*table[i])
            assert val==list(map(Q,detector['solved_bare'][str(i)])),(i,val)
            stats.update(solved=1,solved_permutations=len(terms))
            finite = [x+y for x,y in zip(finite,val)]
            continue
        if i==383:
            out={}
            for alpha,data,*rest in mixed['rows']:
                val = [Q()]
                for p,d in terms:
                    poly(p,d,val,O,[[2,0,data[0]],[2,1,data[1]],[2,2,data[2]],
                                    [3,0,data[3]],[3,1,data[4]],[4,0,data[5]]])
                if val[0]:
                    out[tuple(alpha)]=val[0]
            assert out=={tuple(a):Q(v) for a,v in detector['mixed']['rows']}
            stats.update(mixed_rows=len(out))
        else:
            stats.update(ordinary=1)

        # Count coefficient transport to the listed representatives using
        # only automorphisms of the full 14-vertex graph and GL2 equivalence.
        keys = [w for j,w in volume if j==i]
        weights=Counter()
        for p,d in terms:
            choices=set()
            for w in keys:
                for inv,s in aut:
                    if mode(tuple(p[k] for k in inv)) == mode(w):
                        choices.add((w,s))
            (w,s),=choices
            weights[w]+=s*d
        assert set(keys)==set(weights)
        for w,d in weights.items():
            old,v=volume.pop((i,w))
            assert d==old
            if i!=383:
                assert ordinary.pop((i,w)) == d
            observed = {support(r,w) for r in reps}
            (u,reduced),=observed
            assert u==v,(i,w,observed,v)
            sharpened+=abs(d)*reduced
            details.append([i,''.join(map(str,w)),str(d),str(v),str(reduced)])
            stats.update(modes=1)
            bound+=abs(d)*v
    assert not ordinary and not volume
    assert finite==list(map(Q,detector['finite']))
    assert bound==Q(1241837,33177600) and sharpened==Q(354929,11059200)
    def pi(n):
        return 4*sum(Q((-1)**j,(2*j+1)*k**(2*j+1)) for k in (2,3) for j in range(n))
    def f(t):
        return sum(v*t**(2*j) for j,v in enumerate(finite))
    assert -114 < f(pi(21))*10**6 < f(pi(20))*10**6 < -113
    assert sharpened+Q(114,10**6)<Q(1,31)
    return dict(counts=dict(stats),tree_cuts=cuts,finite=list(map(str,finite)),bound=str(bound),sharpened=str(sharpened),details=details)


if __name__=='__main__':
    print(json.dumps(inventory(),indent=2))
