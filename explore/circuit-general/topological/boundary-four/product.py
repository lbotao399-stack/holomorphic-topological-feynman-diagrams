"""All orbits and a symbolic associator in two target dimensions."""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import comb, factorial, prod, lcm
from angular import connected, edges, orbit, representatives
from prepare import candidates, encode


def split(g):
    unseen=set(range(2,2+len(g)))
    while unseen:
        component={min(unseen)}
        for _ in g:
            for i,j in edges(g):
                if j>=0 and (i+2 in component or j+2 in component):
                    component.update([i+2,j+2])
        unseen-=component
        perm=[0,1]+sorted(component)
        yield tuple(tuple(perm.index(j) for j in g[i-2]) for i in perm[2:])


def terms(g,I,mul):
    for colors in product((0,1),repeat=len(g)):
        jets=[[0,0] for _ in range(len(g)+2)]
        for c,(a,b) in zip(colors,g):
            jets[a][c]+=1
            jets[b][1-c]+=1
        f,h,*p=map(tuple,jets)
        yield (f,h,tuple(sorted(p))),(-1)**sum(colors)*I*mul


def nonzero(d):
    return {k:x for k,x in d.items() if x}


def product_data(receipt,max_n):
    table={}
    summary={}
    operators=[{((0,0),(0,0),()):F(1)}]
    known={}
    for n in range(1,max_n+1):
        reps=list(representatives(n))
        direct=candidates(n)
        expected=comb(n+1,2)**n
        assert sum(size for g,size,f in reps)==expected
        classification=Counter()
        star=Counter()
        labelled=0
        denom=1
        total=0
        for g,size,f in reps:
            key=encode(g)
            if not f:
                I=F(0)
                how='odd stabilizer'
            elif not set(u for p in g for u in p)>={0,1}:
                I=F(0)
                how='scale'
            elif not connected(g):
                I=prod(known[c] for c in split(g))
                how='product'
            else:
                I=receipt[key]
                total+=bool(I)
                how='integral'
            classification[how]+=1
            labelled+=size*bool(I)
            denom=lcm(denom,I.denominator)
            for h,s in orbit(g):
                assert known.setdefault(h,s*I)==s*I
            table[key]={'orbit':size,'raw':str(I),'method':how}
            if not I:continue
            # Separate the reflected partner when its aerial orbit differs.
            for h in sorted(set(h for h,s in orbit(g))):
                if any(t<h for k,(t,s) in enumerate(orbit(h)) if k%2==0):
                    continue
                images={t for k,(t,s) in enumerate(orbit(h)) if k%2==0}
                factor=F(2**n*len(images),factorial(n))
                table[key].setdefault('coefficients',{})[encode(h)]=str(known[h]*factor)
                for mon,c in terms(h,known[h],factor):
                    star[mon]+=c
        star=nonzero(star)
        assert all(star.get((h,f,p),0)==(-1)**n*v for (f,h,p),v in star.items())
        operators.append(star)
        summary[n]={'ordered':expected*2**n,'nonzero_ordered':labelled*2**n,
                    'orbits':len(reps),'counts':dict(classification),
                    'integral_nonzero':total,'plane_monomials':len(star),
                    'raw_denominator':denom}
        assert len(direct)==classification['integral']
    assert known[((0,1),)]==F(1,2)
    assert known[((0,1),(0,1))]==F(1,4)
    assert known[((0,3),(0,1))]==F(1,12)
    assert known[((1,3),(0,1))]==-F(1,12)
    assert known[((1,3),(0,2))]==-F(1,24)
    return table,summary,operators


@cache
def leibniz(pair,word):
    if not any(pair):return {word:1}
    j=int(pair[0]==0)
    smaller=list(pair)
    smaller[j]-=1
    values=Counter()
    for old,c in leibniz(tuple(smaller),word).items():
        for i,x in enumerate(old):
            nv=list(old)
            nv[i]=x[0]+(1-j),x[1]+j
            values[tuple(nv[:2]+sorted(nv[2:]))]+=c
    return dict(values)


def associativity(operators,omit=False):
    lengths=[]
    for n in range(1,len(operators)):
        left=Counter()
        right=Counter()
        for k in range(n+1):
            if omit and k==n:continue
            for (a,b,T),c in operators[k].items():
                for (u,v,U),d in operators[n-k].items():
                    for (f,h,*r),w in leibniz(a,(u,v)+U).items():
                        left[f,h,b,tuple(sorted(T+tuple(r)))]+=c*d*w
                    for (f,h,*r),w in leibniz(b,(u,v)+U).items():
                        right[a,f,h,tuple(sorted(T+tuple(r)))]+=c*d*w
        if omit:
            lengths.append(len([k for k in set(left)|set(right) if left[k]!=right[k]]))
        else:
            assert nonzero(left)==nonzero(right)
            lengths.append(len(nonzero(left)))
    return lengths
