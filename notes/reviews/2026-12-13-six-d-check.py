"""Recover six-dimensional order-five Ward incidences by cutting unmarked trees.

Regenerate all cubic and single-quartic trees first, without gluing Q graph
pairs. Test the original incidence and outward forms in unadapted orders and
execute actual left derivatives for every surviving face of a representative.
"""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from math import factorial, prod

from flint import fmpz_mat
import networkx as nx

POLARIZED = factorial(6)*factorial(8)
ROOT = -1


def require(ok, why):
    if not ok:
        raise ArithmeticError(str(why))


def digest(value):
    return sha256(json.dumps(value,sort_keys=True,separators=(',',':')).encode()).hexdigest()


def connected_masks(tree):
    """In a forest an induced subgraph is connected iff it has k-1 edges."""
    pairs = [(1<<u)|(1<<v) for u,v in tree.edges]
    return [mask for mask in range(1,1<<len(tree))
            if sum(mask&e==e for e in pairs)==mask.bit_count()-1]


def active(marks, connected):
    return all(2*(marks&s).bit_count()<=s.bit_count()+1 for s in connected)


def tree_code(tree, marked, four=None):
    """Encode the marked tree from its center(s), preserving the special vertex."""
    def branch(v,prev):
        return (int(v in marked)+2*int(v==four),tuple(sorted(
            branch(u,v) for u in tree[v] if u!=prev)))
    centers = nx.center(tree)
    return branch(centers[0],None) if len(centers)==1 else (
        4, tuple(sorted(branch(u,v) for u,v in (centers,centers[::-1]))))


def configurations(n, quartic):
    """Enumerate all inequivalent marked trees and count their polarizations."""
    for tree in nx.nonisomorphic_trees(n):
        high = [v for v,d in tree.degree if d>3]
        if max(dict(tree.degree).values())>3+quartic or len(high)>quartic:
            continue
        connected = connected_masks(tree)
        for four in ((high or list(tree)) if quartic else [None]):
            possible = [v for v in tree if tree.degree[v]<3+(v==four)]
            for marks in combinations(possible,6):
                mask = sum(1<<v for v in marks)
                if not active(mask,connected):
                    continue
                for v in tree:
                    tree.nodes[v]['flags'] = (v in marks, v==four)
                match = nx.algorithms.isomorphism.GraphMatcher(
                    tree,tree,node_match=nx.algorithms.isomorphism.categorical_node_match('flags',None))
                sym = sum(1 for _ in match.isomorphisms_iter())
                sym *= prod(factorial(3+(v==four)-tree.degree[v]-(v in marks)) for v in tree)
                require(POLARIZED%sym==0,'polarization')
                yield tree,marks,mask,four,connected,POLARIZED//sym


def facets(tree,marks,mask,connected):
    """Detect nonzero candidates solely by the induced-subset inequalities."""
    full = (1<<len(tree))-1
    for u,v in tree.edges:
        seen = {u}
        todo = [u]
        while todo:
            x = todo.pop()
            for y in tree[x]:
                if y not in seen and y!=v:
                    seen.add(y)
                    todo.append(y)
        left = sum(1<<x for x in seen)
        ends = (1<<u)|(1<<v)
        # Replacing u,v by one vertex lowers |U| by one on sets containing both.
        pure = all(2*(s&mask).bit_count()<=s.bit_count() for s in connected if s&ends==ends)
        nested = []
        for inside,outer in ((left,v),(full^left,u)):
            if 2*(inside&mask).bit_count()!=inside.bit_count()+1 or outer in marks:
                continue
            # The bridge becomes an additional spoke on the quotient side.
            enlarged = mask|(1<<outer)
            if active(enlarged,[s for s in connected if not s&inside]):
                nested.append(inside)
        require(len(nested)<=1 and (not nested or pure),'bridge incidence')
        yield u,v,pure,nested


def order(tree,marks):
    # Vertex, edge, orientation and cubic order are fixed before a face is chosen.
    vertices = sorted(tree,key=lambda v:(5*v+1)%len(tree))
    pairs = [(u,v) if (u+v)%3 else (v,u) for u,v in tree.edges]+[(v,ROOT) for v in marks]
    pairs.sort(key=lambda e:((19*e[0]+7*e[1])%23,e))
    legs = {v:[] for v in tree}
    edges = {}
    for i,(u,v) in enumerate(pairs):
        x,y = 2*i,2*i+1
        legs[u].append(x)
        if v!=ROOT:
            legs[v].append(y)
        edges[i] = (u,v,x,y)
    for v,slots in legs.items():
        slots.extend(40+3*v+i for i in range(3-len(slots)))
        slots.sort(key=lambda h:(23*h+v)%89)
    return vertices,edges,legs


def remove(word,h):
    i = word.index(h)
    word.pop(i)
    return -1 if i%2 else 1


def permutation(source,target):
    word = list(source)
    value = prod(remove(word,h) for h in target)
    require(not word,'slot count')
    return value


def wick(vertices,edges,legs):
    """Left removal of both ends, then account for the printed derivative order."""
    d = [x for u,v,x,y in edges.values() if v==ROOT]
    word = [x for v in vertices for x in legs[v]]+[-1-x for x in d]
    sign = 1
    for u,v,x,y in edges.values():
        sign *= remove(word,x)*remove(word,(-1-x) if v==ROOT else y)
    sign *= permutation(d,reversed(d))
    return sign,word,d


def select_tree(edges):
    chosen = []
    forest = nx.Graph()
    for i,(u,v,_,_) in edges.items():
        if u not in forest or v not in forest or not nx.has_path(forest,u,v):
            forest.add_edge(u,v)
            chosen.append(i)
    return [i for i in edges if i not in chosen]


def orientation(vertices,edges,cotree,flipped=None):
    """det[B | cotree units] in the original orders, with native cycle order."""
    rows = []
    for i,(u,v,x,y) in edges.items():
        rows.append([int(u==w)-int(v==w) for w in vertices]+[
            (1-2*int(i==flipped))*int(i==c) for c in cotree])
    result = int(fmpz_mat(rows).det())
    require(abs(result)==1, 'invalid adapted tree')
    return result


def outward(edges,inside):
    """Columns are Euler, outward, remaining inner coordinates, then outer."""
    ii = [i for i in edges if i in inside]
    oo = [i for i in edges if i not in inside]
    rows = [[1,-int(i in inside)]+[int(j==i) for j in ii[1:]+oo[1:]] for i in edges]
    sign = int(fmpz_mat(rows).det())
    require(abs(sign)==1, 'boundary chart')
    return sign


def nested_face(vertices,edges,legs,full,bridge,inside):
    iv = [v for v in vertices if inside>>v&1]
    ov = [v for v in vertices if v not in iv]
    b,a = (len(iv)-1)//2,(len(ov)-1)//2
    ie,oe = {},{}
    flipped = None
    for i,(u,v,x,y) in edges.items():
        if i==bridge:
            if u in iv:
                flipped = i
                u,v,x,y = v,u,y,x
            require(u in ov and v in iv,'misplaced bridge')
            oe[i] = (u,ROOT,x,None)
            derivative,output = x,y
        elif u in iv:
            require(v in iv or v==ROOT,'inner edge')
            ie[i] = edges[i]
        else:
            require(v in ov or v==ROOT,'outer edge')
            oe[i] = edges[i]
    require(len(ie)==3*b+1 and len(oe)==3*a+1,'factor order')
    ci,co = select_tree(ie),select_tree(oe)
    geo = outward(edges,ie)*orientation(vertices,edges,ci+co,flipped)
    geo *= orientation(iv,ie,ci)*orientation(ov,oe,co)
    expected = permutation(vertices,iv+ov)*(-1 if flipped is not None else 1)
    require(geo==expected,'geometric orientation')
    iw,si,di = wick(iv,ie,legs)
    ow,so,do = wick(ov,oe,legs)
    gw,sg,dg = full
    # Start with six odd test inputs. Apply each derivative right to left.
    word = list(dg)
    seq = iw*ow
    for h in reversed(di):
        seq *= remove(word,h)
    word = si+word
    for h in reversed(do):
        seq *= remove(word, output if h==derivative else h)
    seq *= permutation(so+word,sg)
    native = gw*permutation(dg,reversed(dg))
    require(seq==-geo*native,('one-hit sign',b,bridge))
    def code(vs,es):
        t = nx.Graph()
        t.add_nodes_from(vs)
        t.add_edges_from((u,v) for u,v,_,_ in es.values() if v!=ROOT)
        marks = [u for u,v,_,_ in es.values() if v==ROOT]
        return tree_code(t,marks)
    return (b,code(iv,ie),code(ov,oe)),(geo,flipped is not None,bridge in co)


def pure_face(vertices,edges,legs,full,bridge):
    u,v,h,k = edges[bridge]
    # Rotate the two cyclic vertex words to (a,b,h),(k,c,d).
    left,right = legs[u],legs[v]
    a,b = left.index(h),right.index(k)
    merged = left[a+1:]+left[:a]+right[b+1:]+right[:b]
    reduced = {**legs,u:merged}
    # The merged word has even length four. Fix it first in the quotient.
    qv = [u]+[w for w in vertices if w!=u and w!=v]
    qe = {i:(u if p==v else p,u if q==v else q,x,y)
          for i,(p,q,x,y) in edges.items() if i!=bridge}
    cq = select_tree(qe)
    geo = outward(edges,{bridge})*orientation(vertices,edges,cq)*orientation(qv,qe,cq)
    gw,sg,dg = full
    qw,sq,dq = wick(qv,qe,reduced)
    require(dg==dq and geo*gw==qw*permutation(sq,sg),'pure contraction sign')
    t = nx.Graph()
    t.add_nodes_from(qv)
    t.add_edges_from((x,y) for x,y,_,_ in qe.values() if y!=ROOT)
    return tree_code(t,[x for x,y,_,_ in qe.values() if y==ROOT],u),geo


def factor_catalog():
    """Enumerate the operator pairs independently of the parent graph inventory."""
    result = [{} for _ in range(6)]
    result[0][tree_code(nx.empty_graph(1),[0])] = 2
    for n in range(1,6):
        for tree in nx.nonisomorphic_trees(2*n+1):
            if max(dict(tree.degree).values())>3:
                continue
            masks = connected_masks(tree)
            for marks in combinations([v for v in tree if tree.degree[v]<3],n+1):
                if not active(sum(1<<v for v in marks),masks):
                    continue
                for v in tree:
                    tree.nodes[v]['d'] = v in marks
                matcher = nx.algorithms.isomorphism.GraphMatcher(
                    tree,tree,node_match=nx.algorithms.isomorphism.categorical_node_match('d',False))
                aut = sum(1 for _ in matcher.isomorphisms_iter())
                result[n][tree_code(tree,marks)] = aut
    return result


def component_integral(slots, assignment):
    # Bit 0 stands for theta_1 and bit 1 for theta_2 in the slot coefficient.
    # The component of S or D is odd exactly for zero or two theta factors.
    word = []
    sign = 1
    for slot in slots:
        exponent = assignment[slot]
        if slot.startswith('D') and exponent==1:
            sign *= -1
        if exponent&1:
            word.append(1)
        if exponent&2:
            word.append(2)
        if exponent in (0,3):
            word.append(slot)
    if word.count(1)!=1 or word.count(2)!=1:
        return 0,[]
    sign *= remove(word,1)*remove(word,2)
    return sign,word


def components():
    # In the two separate Berezin integrals sum over each possible bridge
    # species. In the common integral identify the coordinates first.
    count = 0
    species = Counter()
    for b in range(6):
        a = 5-b
        si = [f'Si{r}' for r in range(b+2)]
        di = [f'Di{r}' for r in range(b+1)]
        so = [f'So{r}' for r in range(a+2)]
        do = [f'Do{r}' for r in range(a+1)]
        for j,d in enumerate(do):
            for k,s in enumerate(si):
                result = [t for t in si+so+di+do if t!=s and t!=d]
                for first in result:
                    for second in result:
                        assignment = {t:int(t==first)+2*int(t==second) for t in result}
                        direct,word = component_integral(result,assignment)
                        require(direct!=0,'common Berezin integral')
                        total = 0
                        for bridge in range(4):
                            assignment[s],assignment[d] = bridge,3-bridge
                            x,inside = component_integral(si+di,assignment)
                            y,outside = component_integral(so+do,assignment)
                            if x*y==0:
                                continue
                            combined = outside+inside
                            z = 1
                            if bridge in (0,3):
                                z = remove(combined,d)*remove(combined,s)
                            total += x*y*z*permutation(combined,word)
                            species[('c','g1','g2','b')[bridge]] += 1
                        require(total==direct*(-1)**(a*b+j+k),('component',b,j,k,first,second))
                        count += 1
    return dict(ordered_placements=count, bridge_components=dict(sorted(species.items())))


def run():
    operators = factor_catalog()
    quartic = {}
    for tree,marks,mask,four,connected,labels in configurations(11,True):
        key = tree_code(tree,marks,four)
        require(quartic.setdefault(key,labels)==labels,'quartic orbit')
    cubic,joins,pure = {},Counter(),Counter()
    signs,types = Counter(),Counter()
    for tree,marks,mask,four,connected,labels in configurations(12,False):
        code = tree_code(tree,marks)
        if code in cubic:
            require(cubic[code]==labels,'cubic orbit')
            continue
        cubic[code] = labels
        vertices,edges,legs = order(tree,marks)
        full = wick(vertices,edges,legs)
        index = {frozenset((u,v)):i for i,(u,v,_,_) in edges.items() if v!=ROOT}
        seen = False
        for u,v,admissible,nested in facets(tree,marks,mask,connected):
            bridge = index[frozenset((u,v))]
            if admissible:
                key,geo = pure_face(vertices,edges,legs,full,bridge)
                pure[key] += labels
                signs['pure',geo] += 1
            for inside in nested:
                seen = True
                key,(geo,reverse,free) = nested_face(vertices,edges,legs,full,bridge,inside)
                joins[key] += labels
                signs['nested',geo] += 1
                types[reverse,free] += 1
        require(seen,'active cubic tree without nested cut')
    require(pure==Counter({k:3*v for k,v in quartic.items()}),'quartic incidence')
    expected = {}
    by_split = []
    for b,inner in enumerate(operators):
        a,outer = 5-b,operators[5-b]
        subtotal = 0
        for ci,ai in inner.items():
            for co,ao in outer.items():
                number = Fraction(POLARIZED*(a+1)*(b+2),ai*ao)
                require(number.denominator==1,'fractional pair count')
                subtotal += int(number)
                expected[b,ci,co] = int(number)
        by_split.append(dict(inner=b,outer=a,pairs=len(inner)*len(outer),polarizations=subtotal))
    require(joins==Counter(expected),'pair incidence')
    return dict(operator_counts=list(map(len,operators)),by_split=by_split,components=components(),
                cubic=len(cubic),quartic=len(quartic),pairs=len(joins),
                polarized_cubic=sum(cubic.values()),polarized_quartic=sum(quartic.values()),
                nested=sum(joins.values()),pure=sum(pure.values()),
                representative_signs={f'{k} {s:+d}':v for (k,s),v in sorted(signs.items())},
                bridge_orientations={f'reversed={r} cotree={c}':v for (r,c),v in sorted(types.items())},
                pairs_sha256=digest(sorted(joins.items())),quartic_sha256=digest(sorted(pure.items())))


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
