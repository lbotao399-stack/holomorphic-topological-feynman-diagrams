"""Cut at an aerial articulation and verify sharp block families."""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import product
from pathlib import Path
import json
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from angular import connected,orbit


def decode(code):
    return tuple((int(i),int(j)) for i,j in zip(code[::2],code[1::2]))


def archive(n):
    path=Path('../fifth/weights.json' if n==5 else '../weights.json')
    return {decode(k):F(v['raw']) for k,v in json.loads(path.read_text())['weights'].items()
            if len(k)==2*n}


small={h:s*v for n in [1,3] for g,v in archive(n).items() for h,s in orbit(g)}


fifth=archive(5)


def initial(g):
    s=1
    rows=[]
    for u,v in g:
        if u>v:s=-s
        rows.append((min(u,v),max(u,v)))
    if len(g)==5:
        h,t=min(orbit(tuple(rows)))
        return s*t*fifth[h]
    return s*small[tuple(rows)]


def vertices_after_cut(g,q):
    parts={i:{i} for i in range(2+len(g)) if i!=q}
    for i,row in enumerate(g,2):
        for j in row:
            if q in (i,j):continue
            both=parts[i]|parts[j]
            for k in both:parts[k]=both
    return set(frozenset(c) for c in parts.values())


def cap(g,q,c):
    slots=[0,1]+sorted((c|{q})-{0,1})
    def row(i):
        a,b=g[i-2]
        if i!=q:return slots.index(a),slots.index(b)
        own=[j for j in (a,b) if j in c]
        if 0 in c and 1 in c:return slots.index(a),slots.index(b)
        if 0 in c:return slots.index(own[0]),1
        if 1 in c:return 0,slots.index(own[0])
        return 0,1
    return tuple(row(i) for i in slots[2:])


def reduce_at(g,q):
    assert len(g)%2==1 and connected(g)
    parts=vertices_after_cut(g,q)
    if sum(bool(c-{0,1}) for c in parts)<2:return None
    a,b=g[q-2]
    factor=1
    children=[]
    for c in parts:
        seats=int(a in c)+int(b in c)
        grounds=len(c&{0,1})
        if seats!=grounds or len(c-{0,1})%2:return 0,[]
        if not grounds:factor*=2
        if grounds==1 and 0 in c:factor*=2 if a in c else -2
        child=cap(g,q,c)
        assert len(child)<len(g) and connected(child)
        children.append(child)
    return factor,children


@cache
def evaluate(g):
    if len(g)<=3:return initial(g)
    for q in range(2,len(g)+2):
        cut=reduce_at(g,q)
        if cut is not None:
            factor,children=cut
            for h in children:factor*=evaluate(h)
            return factor
    if len(g)==5:return initial(g)
    raise ValueError("A block above rank four requires its own integral")


def blocks(g):
    # A separate edge decomposition by depth-first lowpoints, using edge IDs
    # so opposite arrows with the same endpoints remain distinct.
    adj=[[] for i in range(2+len(g))]
    edges=[(i,j) for i,r in enumerate(g,2) for j in r]
    for e,(i,j) in enumerate(edges):
        adj[i].append((e,j))
        adj[j].append((e,i))
    stack=[]
    number={}
    ranks=[]
    def visit(i,parent):
        number[i]=len(number)
        low=number[i]
        for e,j in adj[i]:
            if e==parent:continue
            if j in number:
                if number[j]<number[i]:
                    stack.append(e)
                    low=min(low,number[j])
                continue
            stack.append(e)
            child_low=visit(j,e)
            low=min(low,child_low)
            if child_low>=number[i]:
                verts=set()
                count=0
                while True:
                    k=stack.pop()
                    verts.update(edges[k])
                    count+=1
                    if k==e:break
                r=count-len(verts)+1
                if r:ranks.append(r)
        return low
    visit(0,None)
    assert not stack and len(number)==len(adj) and sum(ranks)==len(g)-1
    return tuple(sorted(ranks))


def chain(k,l,r):
    # Articulations q_1,...,q_{k-1} have labels 2 through k.
    assert k>=2
    graph=[(q-1 if q>2 else 0,q+1 if q<k else 1) for q in range(2,k+1)]
    for endpoint,q,s in [(0,2,l),(1,k,r)]:
        graph.append((endpoint,q))
        graph.append((q,len(graph)+1) if s else (endpoint,q))
    for q in range(2,k):graph.append((q,q+1))
    return tuple(graph)


def mixed_chain(word):
    # The two active ends have labels 2+i, 3+i for block i.
    graph=[[None,None] for _ in range(len(word)+1)]
    graph[0][0],graph[-1][1]=0,1
    for i,r in enumerate(word):
        a,b=i+2,i+3
        graph[i][1]=b
        if r==2:
            graph[i+1][0]=a
            graph.append([a,b])
        else:
            assert r==4
            c=len(graph)+2
            graph[i+1][0]=c
            graph.extend([[a,b],[a,c+2],[c,c+1]])
    return tuple(tuple(p) for p in graph)


def petal(g,q,code):
    h=decode(code)
    assert h[0]==(0,1)
    shift=len(g)-1
    return g+tuple(tuple(q if u==2 else u+shift for u in p) for p in h[1:])


def replay():
    stats=Counter()
    magnitudes=Counter()
    for g,expected in archive(5).items():
        if not connected(g) or not {0,1}<={i for p in g for i in p}:continue
        rr=blocks(g)
        stats['graphs']+=1
        if rr==(2,2):magnitudes[str(abs(expected))]+=1
        if len(rr)>1:
            stats['multiple_blocks']+=1
            assert evaluate(g)==expected
        for q in range(2,7):
            result=reduce_at(g,q)
            if result is None:continue
            factor,pieces=result
            assert factor==0 or all(len(h)<=3 for h in pieces)
            value=F(factor)
            for h in pieces:value*=initial(h)
            assert value==expected
            stats['cuts']+=1
            if expected:stats['nonzero_cuts']+=1
            h=list(g)
            h[q-2]=h[q-2][::-1]
            factor,pieces=reduce_at(tuple(h),q)
            for t in pieces:factor*=initial(t)
            assert factor==-expected
            stats['swaps']+=1
    for k in range(2,16):
        for l,r in product(range(2),repeat=2):
            g=chain(k,l,r)
            assert len(g)==2*k+1 and blocks(g)==(2,)*k
            assert evaluate(g)==F(2*(-1)**(l+r),24**k*2**(l+r))
            stats['chain_tests']+=1
    for k in range(1,8):
        for word in product((2,4),repeat=k):
            g=mixed_chain(word)
            assert len(g)==1+sum(word) and blocks(g)==tuple(sorted(word))
            assert evaluate(g)==F(1,2*24**word.count(2)*23040**word.count(4))
            stats['mixed_tests']+=1
    petals=['0124232324','0124232334','0124252645']
    for k in range(1,5):
        for word in product(petals,repeat=k):
            g=((0,1),)
            target=F(1,2)
            for code in word:
                g=petal(g,2,code)
                target*=2*fifth[decode(code)]
            assert blocks(g)==(4,)*k and evaluate(g)==target
            stats['petal_tests']+=1
    return dict(checks=stats,rank_two_pair_magnitudes=magnitudes)


if __name__=='__main__':
    data=json.dumps(replay(),indent=2,sort_keys=True)+'\n'
    print(data,end='')
    if '--write' in sys.argv:Path('result.json').write_text(data)
    else:assert data==Path('result.json').read_text()
