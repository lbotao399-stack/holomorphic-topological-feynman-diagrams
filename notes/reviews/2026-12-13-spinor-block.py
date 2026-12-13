"""Independent integer Clifford matrices and character subtraction by tensor type."""
from collections import Counter
from itertools import combinations, combinations_with_replacement, permutations, product
import json
import numpy as np

axes=range(5)
directions=range(11)
subsets=[s for k in range(6) for s in combinations(axes,k)]


def require(ok,why):
    if not ok:
        raise ArithmeticError(why)


def sign(order):
    return (-1)**sum(a>b for i,a in enumerate(order) for b in order[i+1:])


def mask(s):
    return sum(1<<i for i in s)


def slot(a,*s):
    return 32*a+mask(s)


def gammas():
    one=np.eye(2,dtype='int64')
    parity=np.diag([1,-1])
    create=np.array([[0,0],[1,0]],dtype='int64')
    def tensor(a):
        out=np.array([[1]],dtype='int64')
        for u in reversed(a):
            out=np.kron(out,u)
        return out
    up=[tensor([parity]*j+[create]+[one]*(4-j)) for j in axes]
    dual=np.zeros((32,32),dtype='int64')
    for s in subsets:
        t=tuple(i for i in axes if i not in s)
        dual[mask(t),mask(s)]=sign(t+s)*(-1)**(len(t)*(len(t)+1)//2)
    return up+[2*u.T for u in up]+[tensor([parity]*5)],dual


def compare():
    g,c=gammas()
    actual=np.zeros((11,11,32,32),dtype='int64')
    # The four summands of the five-form coefficient in (3.21).
    # Antisymmetrise first, grouping permutations of the last three indices.
    for i,j in permutations(axes,2):
        k,l,n=sorted(set(axes)-{i,j})
        actual[i,j]-=6*144*sign((i,j,k,l,n))*g[k+5]@g[l+5]@g[n+5]
    for i in axes:
        k,l,n,r=sorted(set(axes)-{i})
        a=24*12*(-1)**i*g[k+5]@g[l+5]@g[n+5]@g[r+5]
        for j in directions:
            actual[i,j]-=a@g[j]
            actual[j,i]-=g[j]@a
    a=120*g[5]@g[6]@g[7]@g[8]@g[9]
    for i,j in product(directions,repeat=2):
        actual[i,j]+=g[i]@a@g[j]
    actual=(actual@c).transpose((0,2,1,3)).reshape(352,352)
    model=np.zeros_like(actual)
    for i,j in product(axes,repeat=2):
        model[slot(i,j),slot(j,i)]-=9
        model[slot(i,i),slot(j,j)]+=2
    model[slot(10),slot(10)]=5
    for i in axes:
        model[slot(i,i),slot(10)]=model[slot(10),slot(i,i)]=-1
        for j in axes:
            if j!=i:
                model[slot(i),slot(j,i,j)]=model[slot(j,i,j),slot(i)]=3*sign((i,j))
        model[slot(i),slot(5+i)]=model[slot(5+i),slot(i)]=12
        model[slot(i),slot(10,i)]=model[slot(10,i),slot(i)]=-6
    require(np.array_equal(768*model,actual),'open block')
    return dict(entries=int(actual.size),nonzero=int(np.count_nonzero(actual)),ranks=[5,24,1,5])


def character():
    # Normalize an SL5 weight by subtracting its smallest entry.
    def label(m,q,w):
        return m,q,tuple(x-min(w) for x in w)
    def dual(t):
        m,q,w=t
        return label(3-m,-5-q,[-x for x in w])
    def tensor(m,h,d,s=None):
        w=[d.count(5+i)-d.count(i)+int(s is not None and i in s) for i in axes]
        return label(m,2*sum(w)+5*h-5*(s is not None),w)
    left=Counter()
    def pair(t,n):
        left[t]+=n
        left[dual(t)]+=n
    for d in combinations_with_replacement(directions,2):
        pair(tensor(0,0,d),1)
    for k,m,h in [(3,0,0),(1,-1,1),(2,-1,1),(1,-2,2),(0,-3,3)]:
        for d in combinations(directions,k):
            pair(tensor(m,h,d),1)
    for s in subsets:
        pair(tensor(0,1,(),s),1)
        for j in directions:
            pair(tensor(1,0,(j,),s),1)
    require(left.total()==1386,'input')
    def remove(t,paired=True):
        m,q,w=t
        for u in (t,label(m+1,q+5,w)):
            if paired:
                pair(u,-1)
            else:
                left[u]-=1
    # Ghost rows are indexed by exterior degrees 3,4,5 in the domain.
    for s in subsets:
        if len(s)>=3:
            m,q,w=tensor(0,1,(),s)
            remove(label(m-1,q-5,w))
    for d in combinations_with_replacement(directions,2):
        if not all(5<=i<10 for i in d):
            remove(tensor(0,0,d))
    for d in combinations(directions,3):
        if sum(i<5 for i in d)>=2:
            remove(tensor(0,0,d))
    # The open block already contains its paired contributions.
    for i in axes:
        for d in (i,i+5):
            remove(tensor(1,0,(d,),()),False)
        for j in axes:
            remove(tensor(1,0,(i,),(j,)),False)
    right=Counter()
    for i in axes:
        for m,q,e in [(-1,7,1),(-2,8,-1)]:
            for s,t in product(subsets,[0,1]):
                right[label(m+len(s)+t,q-3*len(s)-5*t,
                            [e*(i==j)+(j in s) for j in axes])]+=1
    for m,q in [(0,0),(-3,15)]:
        for s,t in product(subsets,[0,1]):
            right[label(m+len(s)+t,q-3*len(s)-5*t,[j in s for j in axes])]+=1
    require(left==right,'graded character')
    return dict(cohomology=left.total(),labels=len(right),multiplicities=sorted(Counter(right.values()).items()))


if __name__=='__main__':
    print(json.dumps(dict(**compare(),**character()),indent=1))
