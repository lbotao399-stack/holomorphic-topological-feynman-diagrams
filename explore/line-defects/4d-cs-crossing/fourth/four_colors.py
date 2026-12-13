"""Trace-pairing contractions on two defining sl_N lines in arbitrary rank."""
from itertools import permutations,product
import sympy as sp

N=sp.symbols('N',positive=True,integer=True)


def loops(lines,vertices):
    """One cyclic order per vertex and full matrix-unit pairing on every edge."""
    links={}
    classes={}
    def root(x):
        classes.setdefault(x,x)
        while classes[x]!=x:
            x=classes[x]
        return x
    def join(x,y):
        classes[root(x)]=root(y)
    for j,word in enumerate((*lines,*vertices)):
        for i,e in enumerate(word):
            if e in links:
                a,b=links.pop(e)
                join(a,(j,i+1))
                join(b,(j,i))
            else:
                links[e]=((j,i),(j,i+1))
        if j>=2:join((j,len(word)),(j,0))
    if links:raise ValueError('Unpaired indices')
    a,b,c,d=(root((j,k)) for j in range(2) for k in (0,len(lines[j])))
    free=len({root(k) for k in classes}-{a,b,c,d})
    if a==b and c==d:return 0,N**free
    if a==d and b==c:return N**free,0
    raise ArithmeticError('External contraction')


def color(first,second,vertices=()):
    shared=sorted(set(first)&set(second))
    terms=[0,0]
    for flip in product((0,1),repeat=len(vertices)):
        orders=[v[::-1] if f else v for f,v in zip(flip,vertices)]
        for mask in range(1<<len(shared)):
            omitted={e for i,e in enumerate(shared) if mask>>i&1}
            lines=[[e for e in line if e not in omitted] for line in (first,second)]
            weight=(-1)**sum(flip)*(-1/N)**len(omitted)
            val=loops(lines,orders)
            for i in range(2):terms[i]+=weight*val[i]
    return tuple(map(sp.expand,terms))


def exchange(permutation):
    return color(tuple(range(len(permutation))),tuple(permutation))


if __name__=='__main__':
    for p in permutations(range(4)):
        print(p,exchange(p))
