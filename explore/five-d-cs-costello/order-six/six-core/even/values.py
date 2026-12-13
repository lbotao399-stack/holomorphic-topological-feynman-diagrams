"""Exact signed bare values for each specified even arm depth."""
from collections import Counter,defaultdict
from fractions import Fraction as Q
from functools import cache
from math import comb,factorial,lcm,prod
import json
import sys

from exterior import HERE,BASES,common,distinct,ZERO,parity,require,times_N,subtract
from controls import sector_data
from single import scalar_sums,shifted
from single_sign import orientations
from original import net_and_cycles
from flint import fmpq_mat


def family(i):
    return common if i in common.BASES else distinct


def layout(index,h,geometry):
    # Use the original labels on 0..9, then the extra trivalent pairs
    # from outside to inside, then the four tails.
    k = 2*h
    extra = 2*k-4
    chains = common.GRAPHS[index]['chains']
    shifted_paths = [tuple(v+extra if v>=10 else v for v in p) for p in chains]
    edges,chords,_,_ = geometry(index)
    paths,direct = [],[]
    u,v = 2,7
    pairs = [(8,1)]+[(10+2*j,11+2*j) for j in range(k-2)]+[(0,9)]
    for x,y in pairs:
        paths.extend([(u,x),(y,v)])
        if x:
            paths.append((x,y))
        else:
            paths.extend(p for p in shifted_paths if (p[0],p[-1])==(0,9))
        direct.append(paths[-1 if x else -2][:2])
        u,v = x,y
    paths += [next(p for p in shifted_paths if (p[0],p[-1])==e) for e in edges[1:]]
    canonical = sorted((p if p[0]<p[-1] else p[::-1] for p in paths),key=lambda p:(p[0],p[-1],p))
    if h==1:
        require(canonical==shifted_paths,'Original ordering')
    original = [(a,b) for p in canonical for a,b in zip(p,p[1:])]
    return paths,original,direct,chords


def orientation(index,h,geometry):
    paths,original,direct,chords = layout(index,h,geometry)
    k,extra = 2*h,4*h-4
    ordered,selector = [],[]
    for pos,p in enumerate(paths):
        ordered.append(pos)
        ordered.extend(len(paths)+v-10-extra for v in p[1:-1])
        selector.extend(frozenset(e) for e in zip(p,p[1:]))
    shuffle = [selector.index(frozenset(e)) for e in original]
    require(sorted(shuffle)==sorted(ordered)==list(range(3*k+13)),'Chain coverage')
    chart = parity(ordered)*parity(shuffle)
    direct += [paths[i+3*k][:2] if i else paths[0] for i in chords]
    _,C = net_and_cycles(tuple(original),14+extra)
    sigma = fmpq_mat([[row[original.index(e)] if e in original else -row[original.index(e[::-1])]
                      for e in direct] for row in C]).det()
    require(abs(sigma)==1,'Cycle coordinates')
    if h==1:
        require((chart,int(sigma))==orientations(index,geometry),'Six-loop sign')
    return chart*int(sigma)


@cache
def moment(h,p,a,split):
    k = 2*h
    values = Counter({a:Q(1)})
    shares = [Q(3,8),Q(2,5)]
    for i in range(k):
        if i>=2:
            shares.append(shares[i-2]*Q(i-1,i+4))
        new = Counter()
        for n,v in values.items():
            for j in range(n+1):
                rho = Q(k+i,2)+p+j
                require(rho>-1,'Lead exponent')
                new[j] += v*comb(n,j)*factorial(n-j)/prod(rho+l for l in range(1,n-j+3))
        values = new
    tail = sum(v*shifted(k+p,j,split) for j,v in values.items())
    return prod(shares)*tail*(-Q(1,3) if split else 1)


def numerator(i,h,N,a,b):
    row = subtract(times_N(a,N),{k:-2*h*v for k,v in b.items()})
    if i in common.BASES:
        fac = N[0,0]**(h-1)
        return 1,{(x,y+h-1,w):v*fac for (x,y,w,r,s),v in row.items()}
    # Take the two ordinary moments before adding the last tree powers.
    D = lcm(*range(1,h+4))
    extra = {(0,0):common.ONE}
    for _ in range(h-1):
        new = defaultdict(lambda:ZERO)
        for (g,l),u in extra.items():
            for (r,s),v in N.items():
                new[g+r,l+s] += u*v
        extra = new
    out = defaultdict(lambda:ZERO)
    for (g,l),u in extra.items():
        group = defaultdict(lambda:ZERO)
        for (x,y,w,r,s),v in row.items():
            require(D%(r+g+1)==D%(s+l+1)==0,'Moment denominator')
            group[x,y+h-1,w] += v*((D//(r+g+1))*(D//(s+l+1)))
        for key,v in group.items():
            out[key] += v*u
    return D*D,{k:v for k,v in out.items() if v}


def values(i,h,source=sector_data):
    require(h>=1 and i in BASES,'Depth or graph')
    U,N,a,b,_ = source(i)
    module = family(i)
    D,polys = numerator(i,h,N,a,b)
    same = module is common
    extra = (1,2,0,0,0,0,0,0,0) if same else (1,1,1,0,0,0,0,0,0)
    sums,info = scalar_sums(i,U,h+5,polys,module.geometry(i)[0],extra)
    output = {}
    for index in (i,module.SPLIT[i]):
        sign = orientation(index,h,module.geometry)*(1 if same else -1)
        factor = Q(sign*prod(range(1,2*h+2,2)),D*2**(h+2))
        total = Counter()
        for (x,y,w),pair in sums.items():
            for j in range(w+1):
                base = comb(w,j)*factor*moment(h,x+w-j-h,j,index!=i)
                for l in (range(w-j+1) if same else (w-j,)):
                    m = base*comb(w-j,l)*(-1)**(w-l)
                    if same:
                        m *= shifted(y+j+l,w-j-l,False)
                    for n,v in enumerate(pair):
                        total[int(same)+y+j,l,n] += m*v
        labels = sorted({(p,q) for (p,q,n),v in total.items() if v})
        require(all(p>=h+1 and p+q<=h+3 for p,q in labels),'Quadratic support')
        output[str(index)] = [[p,q,*[str(total[p,q,n]) for n in (0,1)]] for p,q in labels]
        if h==1:
            path = HERE.parent/('single.json' if same else 'single_mixed.json')
            require(output[str(index)]==json.loads(path.read_text())[str(index)]['polynomial'],'Six-loop value')
    return dict(pole=info['pole'],orbits=info['scalar_orbits'],rows=output)


if __name__=='__main__':
    h = int(sys.argv[1])
    result = {}
    for i in map(int,sys.argv[2:] or BASES):
        result[str(i)] = values(i,h)
        print(i,result[str(i)]['orbits'],file=sys.stderr,flush=True)
    print(json.dumps(result,indent=2))
