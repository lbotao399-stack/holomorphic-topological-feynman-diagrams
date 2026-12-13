"""Canonical admissible four-loop graphs in complex dimensions four and five."""
from collections import Counter
from functools import cache
from itertools import combinations,combinations_with_replacement,permutations,product
from math import factorial,prod


def require(condition,message):
    if not condition:
        raise ArithmeticError(message)


def degree_matrices(degrees):
    """Upper triangular edge multiplicities, in lexicographic pair order."""
    if len(degrees)==1:
        if not degrees[0]:
            yield ()
        return
    for head in product(*(range(1+min(degrees[0],d)) for d in degrees[1:])):
        if sum(head)!=degrees[0]:
            continue
        tail = tuple(d-x for d,x in zip(degrees[1:],head))
        if 2*max(tail)>sum(tail):
            continue
        for rest in degree_matrices(tail):
            yield head+rest


def connected(vertices,pairs):
    vertices = set(vertices)
    seen = {min(vertices)}
    while True:
        previous = len(seen)
        for x,y in pairs:
            if x in vertices and y in vertices and (x in seen or y in seen):
                seen.update((x,y))
        if len(seen)==previous:
            return seen==vertices


def relabel(edge,p):
    a,b = edge
    return (p[a],p[b]) if p[a]<p[b] else (p[b],p[a])


def reduce_core(vertices,pairs):
    """Suppress bivalent vertices and merge parallel edges."""
    g = {v:set() for v in vertices}
    for a,b in pairs:
        g[a].add(b)
        g[b].add(a)
    while len(g)>2:
        v = next((v for v,row in g.items() if len(row)==2),None)
        if v is None:
            break
        i,j = g.pop(v)
        g[i].remove(v)
        g[j].remove(v)
        g[i].add(j)
        g[j].add(i)
    if len(g)==2:
        return 'SP'
    degrees = sorted(map(len,g.values()))
    if degrees==[3]*4:
        return 'K4'
    if degrees==[3]*4+[4]:
        return 'W4'
    require(degrees==[3]*6,'Unrecognized core')
    return 'prism' if any(g[i]&g[j] for i in g for j in g[i]) else 'K33'


@cache
def skeletons():
    out = []
    for s in range(2,7):
        V = tuple(range(s))
        edges = tuple(combinations(V,2))
        for degrees in combinations_with_replacement(range(3,6),s):
            if sum(degrees)!=2*s+6:
                continue
            actions = [(p,tuple(edges.index(relabel(e,p)) for e in edges)) for p in permutations(V)
                       if all(degrees[i]==degrees[p[i]] for i in V)]
            for counts in degree_matrices(degrees):
                if any(tuple(counts[j] for j in a)>counts for p,a in actions):
                    continue
                pairs = tuple(e for e,n in zip(edges,counts) if n)
                if not connected(V,pairs) or not all(connected(set(V)-{v},pairs) for v in V):
                    continue
                multiplicity = tuple(n for n in counts if n)
                group = tuple((p,tuple(pairs.index(relabel(e,p)) for e in pairs))
                              for p,a in actions if tuple(counts[j] for j in a)==counts)
                out.append((degrees,pairs,multiplicity,group,reduce_core(V,pairs)))
    return tuple(sorted(out))


def decorations(D,skeleton):
    degrees,pairs,multiplicity,group,core = skeleton
    s = len(degrees)
    # For each pair, list the sorted lengths and their aggregate D-length.
    choices = [tuple((t,D*m-sum(t)) for t in combinations_with_replacement(range(1,D+1),m)
                     if D*m-sum(t)<D) for m in multiplicity]
    # Check each subset just when its last internal pair is chosen.
    tests = [[] for _ in pairs]
    for size in range(3,s):
        for subset in combinations(range(s),size):
            slots = [j for j,(a,b) in enumerate(pairs) if a in subset and b in subset]
            cap = D*(size-1)-1
            if len(slots)*(D-1)>cap:
                tests[slots[-1]].append((slots,cap))
    lens = [None]*len(pairs)
    gaps = [0]*len(pairs)
    actions = tuple(sorted({a for p,a in group}))
    def visit(j,residual):
        if j==len(pairs):
            row = tuple(lens)
            if all(row<=tuple(row[t] for t in a) for a in actions):
                yield row
            return
        for lengths,value in choices[j]:
            rest = residual-value
            if rest<0 or rest>(D-1)*(len(pairs)-j-1):
                continue
            gaps[j] = value
            if any(sum(gaps[t] for t in slots)>cap for slots,cap in tests[j]):
                continue
            lens[j] = lengths
            yield from visit(j+1,rest)
    yield from visit(0,D*(s-1)-1)


def expand(skeleton,row):
    degrees,pairs,multiplicity,group,core = skeleton
    n = len(degrees)
    chains = []
    for (a,b),lengths in zip(pairs,row,strict=True):
        part = []
        for length in lengths:
            part.append((a,*range(n,n+length-1),b))
            n += length-1
        chains.append(tuple(part))
    return tuple(chains)


def orbits(skeleton,row,paths):
    """Compute the full automorphism order and every vertex orbit without a matrix matcher."""
    degrees,pairs,multiplicity,group,core = skeleton
    total = len(degrees)+sum(length-1 for lengths in row for length in lengths)
    classes = list(range(total))
    def merge(i,j):
        a,b = sorted((classes[i],classes[j]))
        if a!=b:
            classes[:] = [a if v==b else v for v in classes]
    for i,part in enumerate(paths):
        for chain in part:
            target = part[row[i].index(len(chain)-1)]
            for x,y in zip(chain,target,strict=True):
                merge(x,y)
    count = 0
    for p,action in group:
        if tuple(row[j] for j in action)!=row:
            continue
        count += 1
        for i,j in enumerate(action):
            a,b = pairs[i]
            for chain,target in zip(paths[i],paths[j],strict=True):
                if p[a]>p[b]:
                    target = target[::-1]
                for x,y in zip(chain,target,strict=True):
                    merge(x,y)
    order = count*prod(factorial(m) for lengths in row for m in Counter(lengths).values())
    return order,tuple(tuple(j for j,t in enumerate(classes) if t==v) for v in sorted(set(classes)))


def after_deletion(edges,vertex,cycles):
    """Homeomorphism type of the cyclic part after removing the root."""
    adj = {}
    for a,b in edges:
        if vertex not in (a,b):
            adj.setdefault(a,set()).add(b)
            adj.setdefault(b,set()).add(a)
    leaves = [v for v,t in adj.items() if len(t)<2]
    while leaves:
        v = leaves.pop()
        for w in adj.pop(v):
            adj[w].remove(v)
            if len(adj[w])==1:
                leaves.append(w)
    if cycles==0:
        require(not adj,'Tree')
        return 'tree'
    hubs = [v for v,t in adj.items() if len(t)==3]
    require(adj and len(hubs)==2*(cycles-1),'Pruned degree')
    if cycles==1:
        return 'cycle'
    loops = 0
    for v in hubs:
        for w in adj[v]:
            x,y = v,w
            while len(adj[y])==2:
                x,y = y,next(u for u in adj[y] if u!=x)
            if y==v:
                loops += 1
    require(not loops%2,'Loop ends')
    if cycles==2:
        return {0:'theta',4:'dumbbell'}[loops]
    if loops:
        return 'cubic-4-loops-'+str(loops//2)
    ends = set()
    for w in adj[hubs[0]]:
        x,y = hubs[0],w
        while len(adj[y])==2:
            x,y = y,next(u for u in adj[y] if u!=x)
        ends.add(y)
    return 'K4' if len(ends)==3 else 'doubled-opposites'


def parity(values):
    return (-1)**sum(a>b for j,a in enumerate(values) for b in values[j+1:])


def rooted(D,g,vertex):
    """Move the insertion last, preserve all original edge labels and signs."""
    n = 4*D-2
    require(any(vertex in r['orbit'] for r in g['roots']),'Ineligible root')
    labels = tuple(n-1 if v==vertex else v-int(v>vertex) for v in range(n))
    edges = []
    for i,(a,b) in enumerate(g['edges']):
        x,y = labels[a],labels[b]
        edges.append(((min(x,y),max(x,y)),i,1 if x<y else -1))
    ordered,old,directions = zip(*sorted(edges))
    sign = parity(old)**(D+1)*(parity(labels)*prod(directions))**D
    support = tuple(sorted({labels[v] for v in g['bivalent']}|{n-1}))
    return dict(vertex_labels=labels,edges=ordered,old_edges=old,directions=directions,
                orientation=sign,support=support)


def record(D,index,sk,skeleton,row):
    degrees,pairs,multiplicity,group,core = skeleton
    paths = expand(skeleton,row)
    chains = tuple(p for part in paths for p in part)
    edges = tuple(sorted((min(x,y),max(x,y)) for p in chains for x,y in zip(p,p[1:])))
    n = 4*D-2
    require(len(edges)==len(set(edges))==4*D+1 and max(map(max,edges))==n-1,'Edge count')
    bivalent = tuple(range(len(degrees),n))
    degree = degrees+(2,)*len(bivalent)
    aut,classes = orbits(skeleton,row,paths)
    eligible = tuple(i for i in range(n) if all(d<=3 or j==i for j,d in enumerate(degree)))
    roots = []
    for part in classes:
        v = part[0]
        if v not in eligible:
            continue
        d = degree[v]
        support = tuple(sorted(set(bivalent)|{v}))
        require(aut%len(part)==0,'Root stabilizer')
        outputs = len(support)-1
        require(outputs==3*(n-1)-2*len(edges)+d and outputs>=D,'Cubic outputs')
        roots.append(dict(vertex=v,degree=d,stabilizer=aut//len(part),orbit=part,
                          support=support,cycles=5-d,outputs=outputs,
                          internal=after_deletion(edges,v,5-d)))
    require(sum(len(x['orbit']) for x in roots)==len(eligible),'Root coverage')
    return dict(index=index,sk=sk,lengths=tuple(x for t in row for x in t),edges=edges,
                chains=chains,core=core,aut=aut,cubic=max(degrees)==3,bivalent=bivalent,
                orbits=classes,roots=tuple(roots))


def census(D):
    """One record per canonical graph, numbered from zero separately in each dimension."""
    if D not in (4,5):
        raise ValueError('This census covers complex dimensions 4 and 5')
    index = 0
    for sk,skeleton in enumerate(skeletons()):
        for row in decorations(D,skeleton):
            yield record(D,index,sk,skeleton,row)
            index += 1


if __name__=='__main__':
    print(len(skeletons()),'skeletons',flush=True)
    for d in (4,5):
        graphs = list(census(d))
        print(d,len(graphs),sum(g['cubic'] for g in graphs),Counter(g['core'] for g in graphs),
              Counter(r['degree'] for g in graphs for r in g['roots']),flush=True)
