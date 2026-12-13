"""Original sign and normalization on all single-arm diagrams."""
from single_base import BASES,SPLIT,GRAPHS,geometry,build,Q,require
from original import EXAMPLES,density,determinant


def chart(index,t,arms,tails,core_chart=geometry):
    chains = GRAPHS[index]['chains']
    edges,_,C,_ = core_chart(index)
    ts = {}
    vol = Q(1)
    metric = Q(1)

    def add(a,b,r):
        assert r>0 and frozenset((a,b)) not in ts
        ts[frozenset((a,b))] = r

    def path(row,r):
        nonlocal vol
        grid = [1]+[tails[v-10] for v in row[1:-1]]+[0]
        vol *= r**(len(row)-2)
        for j,(a,b) in enumerate(zip(row,row[1:])):
            add(a,b,r*(grid[j]-grid[j+1]))

    for (a,b),r in zip(edges[1:],t[1:],strict=True):
        row, = [row for row in chains if (row[0],row[-1])==(a,b)]
        path(row,r)
    r = t[0]
    for i,((a,b,c,d),(x,s,u)) in enumerate(zip(((2,8,1,7),(8,0,9,1)),arms,strict=True)):
        add(a,b,r*(1-x-s))
        add(c,d,r*s)
        vol *= x*r**3/(u*(1-u))**2
        metric *= x*r/(u*(1-u))
        if i==0:
            add(b,c,x*r/u)
            r = x*r/(1-u)
        else:
            p,q = [row for row in chains if (row[0],row[-1])==(0,9)]
            path(p,x*r/u)
            path(q,x*r/(1-u))
    segment = [(a,b) for row in chains for a,b in zip(row,row[1:])]
    assert len(segment)==len(ts)==19
    return segment,[ts[frozenset(k)] for k in segment],vol,metric


def cross(p,q):
    return p[0]*q[1]-p[1]*q[0]


def frame(sources):
    p,q,j,k = sources
    assert all(sum(axis)==0 for axis in zip(*sources))
    b = cross(p,q)
    c = cross(k,j)
    d = cross(p,j)
    return b,c,d


def check_chart(index,formula,data,mixed=False):
    U,q,polys = formula
    t,arms,tails,sources = data
    if mixed:
        from single_mixed_base import geometry as core_chart, SPLIT as split
    else:
        core_chart,split = geometry,SPLIT
    segment,times,volume,metric = chart(index,t,arms,tails,core_chart)
    actual,root = density(segment,times,sources)
    assert (actual,root)==density(segment,times,sources,0)
    uk = int(U(*t))
    assert root==metric*uk
    b,c,d = frame(sources)
    c,d = Q(c,b),Q(d,b)
    m,n,r,s = tails
    scale = b**6*(m-n)**2*t[1]*(t[2] if mixed else c*t[1])/8
    R,beta = t[0],1
    for i,(x,h,u) in enumerate(arms):
        scale *= R*x/(u*(1-u))*beta*u**2*x**i
        R = R*x/(1-u)
        beta *= 1-u
    if index in split.values():
        scale *= -(1-u)/u
    z,y = m-n,n
    for x,h,u in reversed(arms):
        z,y = x*z,h+x*y
    if mixed:
        w = z*d-y*c
        value = sum(int(v(*t))*z**a*c**j*w**k*r**i*s**l for (a,j,k,i,l),v in polys.items())
    else:
        f = c*(r-s)
        g = d*(r-s)-s
        w = z*g-y*f
        value = sum(int(v(*t))*z**a*f**j*w**k for (a,j,k),v in polys.items())
    raw = scale*value/(z*uk**q)
    signed = actual*volume
    from single_sign import orientations
    chart_sign,sigma = orientations(index,core_chart)
    sign = chart_sign*sigma*(-1 if mixed else 1)
    require(signed==sign*raw,('Sign or factor',index,str(signed),str(raw)))
    return dict(sign=int(sign),density=str(signed),radicand=str(root))


def examples():
    for i,(_,params,tails,sources) in enumerate(EXAMPLES):
        t = (1,2,3,5,7,11,13,17,19) if i==0 else (1,5,4,8,3,7,9,6,2)
        yield t,params[:2],tails,sources
    yield ((1,3,6,4,2,9,5,2,8),EXAMPLES[1][1][1:],EXAMPLES[0][2],
           ((2,-1),(3,1),(-2,-4),(-3,4)))


if __name__=='__main__':
    for i in BASES:
        formula = build(i)
        for j in (i,SPLIT[i]):
            print(j,[check_chart(j,formula,v) for v in examples()],flush=True)
