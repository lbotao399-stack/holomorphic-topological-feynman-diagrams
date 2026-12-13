"""Independent Wagner checks from the original chart and signed stream."""
from collections import Counter
from functools import lru_cache
from hashlib import sha256
from importlib import import_module
from itertools import product
from pathlib import Path
from struct import pack
import argparse
import json
import sys

from flint import fmpq as Q

base = import_module('2026-12-13-wagner-bare')
cascade = import_module('2026-12-13-wagner-cascade')
check, digest = base.check, base.digest


@lru_cache(65536)
def pinned(pair):
    """Read all three exponents, including the one omitted at infinity."""
    h,left,right = pair
    def powers(t):
        i,j,k,r,s = t
        return (i,j,16-i-j-k if k else 0),(r,s,16-h-k-r-s)
    A,B = powers(left)
    C,D = powers(right)
    cols = sorted(zip(C,D,A,B))
    (x,p,a,u),(y,q,b,v),_ = cols
    return pack('11b',h,a,b,left[2],u,v,x,y,right[2],p,q)


class Records(Counter):
    def __getitem__(self,k):
        return super().__getitem__(pinned(k))

    def __setitem__(self,k,value):
        super().__setitem__(pinned(k),value)


def scan(archive,expected):
    index = expected["index"]
    proof = sha256()
    pairs = Records()
    points = Counter()
    cuts = Counter()
    counts = Counter()
    least = 16
    lower = 16
    with (archive/f'{index}.terms.jsonl').open('rb') as stream:
        for n,line in enumerate(stream,1):
            if n%500000==0:
                print(n,len(pairs),len(cuts),dict(counts),file=sys.stderr,flush=True)
            proof.update(line)
            A,B,C,D,h,v = json.loads(line)
            a,b,c,d = tuple(A),tuple(B),tuple(C),tuple(D)
            least = min(least,base.full_condition(a,b,c,d,h))
            w = Q(v)
            negative = min(x+y for x,y in zip(a,b))
            lower = min(lower,negative)
            if h==0:
                counts['prod'] += 1
                # Carry both powers of the unpinned distance under the anchor move.
                if sorted(a)>sorted(b):
                    a,b = b,a
                cols = sorted((c[k],a[k],b[k],k) for k in range(4))
                s,t,u,r = (v[3] for v in cols)
                i,j = [d[base.PAIRS.index(tuple(sorted((k,u))))] for k in (s,t)]
                x,y,z,_ = map(tuple,zip(*cols))
                for pt in base.POINTS:
                    points[pt] += (w*base.monomial(i,j,pt)*base.triangle(x,pt)*
                                   base.triangle(y,pt)*base.triangle(z,pt))
                continue
            if negative<0:
                # Find the first ordinary positive vacancy, if one exists.
                choice = [(x,y,k) for x,y in ((a,b),(b,a)) for k in range(4)
                          if x[k]==0 and y[k]>0]
                if choice:
                    x,y,k = choice[0]
                    r = (k,)+tuple(i for i in range(4) if i!=k)
                    tags = [tuple(z[i] for i in r) for z in (x,y,c)]
                    moved = tuple(d[base.PAIRS.index(tuple(sorted((r[i],r[j]))))]
                                  for i,j in base.PAIRS)
                    counts['path'] += 1
                    base.push_pair(*tags,moved,h,w,pairs,points)
                    continue
            empty = [i for i in range(4) if a[i]==b[i]==0]
            if not empty and negative>=0:
                counts['path'] += 1
                base.push_pair(a,b,c,d,h,w,pairs,points)
                continue
            if empty:
                k = empty[0]
            else:
                if 0 not in a:
                    a,b = b,a
                k = a.index(0)
                check(b[k]==-1,(n,a,b))
            sides = [i for i in range(4) if i!=k]
            u,t,x = [tuple(z[i] for i in sides) for z in (a,b,c)]
            y = tuple(d[base.PAIRS.index(tuple(sorted((k,i))))] for i in sides)
            if empty:
                counts['2pt'] += 1
                cuts[(u,t,h),(x,y,c[k])] += w
            else:
                counts['moment'] += 1
                for i,j in product(range(3),repeat=2):
                    lt = tuple(v-int(m==i) for m,v in enumerate(t))
                    rt = tuple(v-int(m==j) for m,v in enumerate(y))
                    cuts[(u,lt,h),(x,rt,c[k])] += (-w if i==j else w)/2
    check(proof.hexdigest()==expected['terminal_sha256'],'stream')
    check(sum(counts.values())==expected['terminal_terms'] and least>0,'cuts')
    info = dict(terms=sum(counts.values()),triple_margin=least,lower_pair=lower,
                counts=dict(counts),stream=proof.hexdigest())
    return info,points,cuts,pairs


def endpoints(archive,pairs,proof):
    index = proof["index"]
    sha = sha256()
    count = 0
    file = archive/f'{index}.path.json'
    with file.open('rb') as stream:
        for line in stream:
            line = line.strip()
            sha.update(line)
            if line in (b'[',b']'):
                continue
            h,x,y,v = json.loads(line.lstrip(b','))
            key = pack('11b',h,*x,*y)
            check(key==pinned((h,tuple(x),tuple(y))),'noncanonical path')
            check(pairs.pop(key)==Q(v)*proof['denominator'],(h,x,y,v))
            count += 1
    check(not any(pairs.values()),'remaining pairs')
    check(count==proof['endpoint_terms'],'endpoint count')
    check(sha.hexdigest()==proof['endpoint_sha256'],'endpoint digest')
    return dict(count=count,digest=sha.hexdigest())


def direct(cuts,proof,bank):
    rows = [(x,y,v) for (x,y),v in cuts.items() if v]
    direct = base.sunsets(rows,bank,proof['denominator'])
    check(direct['channels']==proof['two_point'],'two-point values')
    return direct


def audit(archive,original,index=401):
    def get(tag):
        return json.loads((archive/f'{index}.{tag}.json').read_text())
    proof = get('wagner')
    row,rec = json.loads(original.read_text())
    chart = base.scalar(index,row,rec)
    check(proof['index']==index and chart['digest']==proof['scalar_sha256'],'source')
    check(proof['denominator']==rec['denominator'],'denominator')
    del row,rec
    print('Scalar',chart['calls'],file=sys.stderr,flush=True)
    info,points,cuts,pairs = scan(archive,proof)
    check(info['counts']==proof['sectors'] and info['lower_pair']>=-1 and (index!=401 or info['lower_pair']==-1),'sectors')
    info['endpoints'] = endpoints(archive,pairs,proof)
    pairs.clear()
    pinned.cache_clear()
    products = get('products')
    check(digest(sorted(products))==proof['products_sha256'],'products')
    info['evaluations'] = base.angular(points,products,proof['denominator'])
    print('Endpoints and products',file=sys.stderr,flush=True)
    bank,_ = cascade.calibration()
    constants = direct(cuts,proof,bank)
    print('Two-point integrals',constants['canonical'],file=sys.stderr,flush=True)
    plane = get('plane')
    check(plane[:len(products)]==products and digest(sorted(plane))==proof['plane_sha256'],'plane')
    first = base.integrate(products,bank,'products')
    second = base.integrate(plane[len(products):],bank,'endpoints')
    check(second['digest']==proof['endpoint_plane_sha256'],'second digest')
    total = Counter()
    for part in (first,second,constants):
        total.update({k:Q(v) for k,v in part['channels'].items()})
    channels = {k:str(v) for k,v in total.items() if v}
    check(channels==proof['channels'],'all channels')
    result = dict(index=index,original=chart,terminal=info,products=first,endpoints=second,
                  direct=constants,channels=channels)
    return dict(row=result,bounds=base.path.distances([result]))


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive',type=Path)
    parser.add_argument('--scalar',type=Path)
    parser.add_argument('--index',type=int,default=401)
    args = parser.parse_args()
    index = args.index
    answer = audit(args.archive,args.scalar or args.archive/f'{index}.scalar.json',index)
    print(json.dumps(answer,indent=2,sort_keys=True))
