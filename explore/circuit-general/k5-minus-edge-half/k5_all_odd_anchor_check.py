"""Independent symbolic witness of strict K5 exceptional anchoring at odd N=23."""
from collections import deque
from itertools import combinations
N=23
E=tuple(combinations(range(5),2))
P={e:i for i,e in enumerate(E)}
def edge(i,j):return P[tuple(sorted((i,j)))]
def cutlist():
    for mask in range(1,1023):
        edges=[e for i,e in enumerate(E) if mask>>i&1]
        parts=[{i} for i in range(5)]
        for a,b in edges:
            A=next(x for x in parts if a in x)
            B=next(x for x in parts if b in x)
            if A!=B:
                parts.remove(A);parts.remove(B);parts.append(A|B)
        yield tuple(P[e] for e in edges),len(edges)-5+len(parts)
cuts=tuple(cutlist())
def deg(x,v):return sum(x[i] for i,e in enumerate(E) if v in e)
def to_alpha(r):
    d=[deg(r,v)//2 for v in range(5)]
    assert all(deg(r,v)==2*d[v] for v in range(5))
    return tuple(d[i]+d[j]-r[z] for z,(i,j) in enumerate(E))
def verify(r0,w):
    q=deque([(to_alpha(r0),0)]); seen=set(); anchors=branches=height=0
    while q:
        a,k=q.popleft()
        if a in seen:continue
        seen.add(a);height=max(height,k)
        assert sum(a)==3*N and all(0<2*x<N for x in a)
        assert all(2*sum(a[i] for i in I)>N*h for I,h in cuts)
        d=[deg(a,v)-N for v in range(5)]
        r=[d[i]+d[j]-a[z] for z,(i,j) in enumerate(E)]
        assert min(d)>0 and min(r)>=0 and max(r)<=N//2
        if not all(r):anchors+=1;continue
        vs=[v for v in range(5) if v!=w]
        v=next((v for v in vs if r[edge(v,w)]==N//2),vs[0])
        c=-N+2*d[v]+2*a[edge(v,w)]
        assert c%2==1 and c
        for x in range(5):
            if x in (v,w):continue
            for destination in (edge(v,w),edge(w,x)):
                b=list(a);b[edge(v,x)]-=1;b[destination]+=1;b=tuple(b)
                assert deg(b,w)==deg(a,w)+1
                q.append((b,k+1));branches+=1
    return len(seen),anchors,branches,height
first=verify((11,2,2,1,1,1,1,2,1,1),0)
second=verify((3,2,4,1,3,1,3,2,3,1),0)
assert first==(7,6,6,1),first
assert second==(35,29,36,4),second
print('dangerous-edge and interior strict anchoring controls',first,second)
