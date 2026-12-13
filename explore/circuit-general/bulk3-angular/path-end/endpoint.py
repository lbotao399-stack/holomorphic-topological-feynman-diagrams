"""Exact reduction of the marked V8_1 path at index 163. See README.md."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from functools import cache
from hashlib import sha256
from itertools import permutations, product
import json
from math import factorial, prod
from pathlib import Path
import sys

from flint import fmpq as Q, fmpq_mat as Matrix, nmod_mat as Mod

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]/'zigzag-angular'))
import multiply
import star

A, B, D = star.A, star.B, star.D
PERMUTATIONS = tuple(permutations(range(3)))
PRIME = 1000003
EDGES = ((0,1),(0,2),(0,3),(1,2),(1,3),(1,4),
         (2,3),(2,4),(2,5),(3,4),(3,5),(4,5))
DERIVATIVES = ((1,1,7,1,6),(1,1,7,2,5),(1,1,7,1,6))


def check(test, detail):
    if not test:
        raise ArithmeticError(detail)


def digest(data):
    return sha256(json.dumps(data,sort_keys=True,separators=(',',':')).encode()).hexdigest()


def anchors(t,h):
    """Return leaf powers at 0,1,infinity, attachment, then endpoint powers."""
    u,v,w,a,b = t
    return (u,v,16-u-v-w),w,(a,b,16-h-a-b-w)


def orders(t,h):
    leaf,w,hub = anchors(t,h)
    return tuple(a+max(0,u+w-8) for u,a in zip(leaf,hub)) if w else hub


def permute(t,h,order):
    leaf,w,hub = anchors(t,h)
    i,j,_ = order
    return leaf[i] if w else 0, leaf[j] if w else 0, w,hub[i],hub[j]


def admissible(left,right,h):
    return all(a<=7 and b<=7 and a+b+h<=15
               for a,b in zip(orders(left,h),orders(right,h)))


def group(rec):
    """Retain the original Gamma factors once, before any substitutions."""
    check(tuple(map(tuple,rec['core_edges']))==EDGES and rec['q']==8,'Expected q=8 dual path')
    blocks = defaultdict(lambda:defaultdict(Counter))
    gamma = [factorial(i) for i in range(8)]
    for alpha,c in rec['terms']:
        check(len(alpha)==12 and min(alpha)>0 and max(alpha)<8 and sum(alpha)==56,alpha)
        p = tuple(8-a for a in alpha)
        left = p[1],p[2],p[0],p[3],p[4]
        right = p[8],p[10],p[11],p[7],p[9]
        h = p[5]
        check(1<=h<=5 and 1<=16-sum(left[:3])<=7 and 1<=16-sum(right[:3])<=7,
              'Outside the endpoint calculation')
        bounds = tuple(min(7,15-h-b) for b in orders(right,h))
        check(max(orders(right,h))<=7 and all(x<=b for x,b in zip(orders(left,h),bounds)),
              'Divergent input')
        perm = tuple(sorted(range(3),key=lambda i:-bounds[i]))
        limits = tuple(bounds[j] for j in perm)
        blocks[h,limits][permute(right,h,perm)][permute(left,h,perm)] += (
            int(c)*prod(gamma[a-1] for a in p))
    return blocks


@cache
def candidates(h):
    result = []
    for u,v,w in product(range(1,8),repeat=3):
        if not 1<=16-u-v-w<=7:
            continue
        for a,b in product(range(8),repeat=2):
            if min(a,b,16-h-a-b-w)!=0:
                continue
            t = (u,v,w,a,b)
            if max(orders(t,h))<=7:
                result.append(t)
    for a,b in product(range(-4,8),repeat=2):
        t = (0,0,0,a,b)
        if max(orders(t,h))<=7:
            result.append(t)
    return sorted(result,key=lambda t:(bool(t[2]),bool(t[3]*t[4]),t))


@cache
def expanded(u,v,w):
    """The numerator after multiplying the normalized triangle by D^6."""
    p,a,b,d = star.star(8,u,v,w) if w else (star.ctx.constant(1),0,0,0)
    check(d<=6,'Triangle pole')
    return tuple(((int(i)-a,int(j)-b,int(k),int(l),int(m)),c)
                 for (i,j,k,l,m),c in (p*D**(6-d)).terms())


@cache
def vector(t):
    u,v,w,a,b = t
    return {(i-a,j-b,k,l,m):c for (i,j,k,l,m),c in expanded(u,v,w)}


def dilation(which):
    """D^6 times the endpoint with (x dot grad + 15), or its 0/1 reflection."""
    u,v,w,a,b = DERIVATIVES[which]
    triangle = star.star(8,u,v,w)
    p,i,j,d = triangle
    r = 2*B*star.partial(triangle,0).p+(A+B-1)*star.partial(triangle,1).p
    if d==6:
        r,rem = divmod(r,D)
        check(not rem,'Dilation pole')
    else:
        r *= D**(5-d)
    r += ((15-2*a)*B-b*(A+B-1))*p*D**(6-d)
    coeff = {(int(x)-i-a,int(y)-j-b-1,int(k),int(l),int(m)):c
             for (x,y,k,l,m),c in r.terms()}
    if which==2:
        return {(y,x,l,k,m):c for (x,y,k,l,m),c in coeff.items()}
    return coeff


@cache
def residue(c):
    return int(c.p)*pow(int(c.q),-1,PRIME)%PRIME


def pivots(matrix):
    rows,rank = matrix.rref()
    pos = 0
    for j in range(rank):
        while not rows[j,pos]:
            pos += 1
        yield pos
        pos += 1


def dense(vectors,locations):
    result = Matrix(len(locations),len(vectors))
    for j,col in enumerate(vectors):
        for k,c in col.items():
            if k in locations:
                result[locations[k],j] = c
    return result


def replace(h,limits,block,proof,reverse):
    """Solve on pivot rows over Q, then compare *every* Laurent coefficient."""
    easy = [t for t in candidates(h) if all(x<=y for x,y in zip(orders(t,h),limits))]
    if reverse:
        easy.reverse()
    wanted = sorted(set(t for row in block.values() for t in row))
    columns = [vector(t) for t in easy]
    if h==1:
        check(limits==(7,7,7),'Unexpected unit block')
        columns.extend(dilation(i) for i in range(3))
        easy.extend(range(3))
    targets = [vector(t) for t in wanted]
    names = sorted(set().union(*columns,*targets))
    loc = {k:i for i,k in enumerate(names)}
    matrix = Mod(len(names),len(easy),PRIME)
    for j,col in enumerate(columns):
        for k,c in col.items():
            matrix[loc[k],j] = residue(c)
    selected = list(pivots(matrix))
    rows = list(pivots(Mod([[int(matrix[j,i]) for j in range(len(names))]
                            for i in selected], PRIME)))
    check(len(rows)==len(selected),'Minor')
    chosen = [columns[i] for i in selected]
    mask = {names[i]:j for j,i in enumerate(rows)}
    solution = dense(chosen,mask).solve(dense(targets,mask))
    check(dense(chosen,loc)*solution==dense(targets,loc),'Full rational expansion')
    rhs = Matrix(len(wanted),len(block))
    where = {k:i for i,k in enumerate(wanted)}
    for j,terms in enumerate(block.values()):
        for t,c in terms.items():
            rhs[where[t],j] = Q(c)
    coeff = solution*rhs
    proof.append(dict(h=h,limits=limits,rows=len(names),targets=len(wanted),
                      endpoints=len(block),columns=len(selected),
                      derivative_columns=sum(type(easy[i])==int for i in selected),
                      selected_sha256=digest([easy[i] for i in selected])))
    for i,p in enumerate(selected):
        for j,right in enumerate(block):
            c = coeff[i,j]
            if c:
                yield easy[p],right,c


def transform(blocks,proof,reverse):
    data = Counter()
    # The h=1 derivatives add terms to the ordinary h=2 block before solving it.
    for h,limits in sorted(set(blocks)|{(2,(7,7,7))}):
        block = blocks[h,limits]
        if not block:
            continue
        for left,right,c in replace(h,limits,block,proof,reverse):
            if type(left)!=int:
                data[h,left,right] += c
                continue
            check(h==1,'Dilation on wrong kernel')
            u,v,w,a,b = DERIVATIVES[left]
            if left==2:
                right = permute(right,h,(1,0,2))
            la = (u,v,w,a-1,b)
            ra = (*right[:3],right[3]-1,right[4])
            for t,r,sign in ((la,right,1),(DERIVATIVES[left],ra,-1)):
                check(admissible(t,r,2),'Divergent shifted kernel')
                check(max(orders(r,2))<=6,'Uniform right bound after dilation')
                blocks[2,(7,7,7)][r][t] += sign*c
    weights = Counter()
    for (h,l,r),c in data.items():
        if not c:
            continue
        _,w,hub = anchors(l,h)
        if w:
            order = next(p for p in PERMUTATIONS if hub[p[1]]==0 and hub[p[0]]>0)
        else:
            order = next(p for p in PERMUTATIONS if min(hub[p[0]],hub[p[1]])>0)
        weights[h,permute(l,h,order),permute(r,h,order)] += c
    return {k:c for k,c in weights.items() if c}


@cache
def shape(h,left):
    u,v,w,a,b = left
    if not w:
        check(a>0 and b>0,'Triangle')
        return ('star',a,b,h),Q(1)
    check(b==0 and a>0,'Ladder')
    poles,shift = multiply.spec(8,v,w,h,u,a)
    check(max(poles)-min(poles)<7,'No common Mellin strip')
    gamma = prod(Q(factorial(7-x),factorial(x-1)) for x in (v,w,h))
    return ('path',)+tuple(k-shift for k in poles),gamma


@cache
def aligned(right):
    u,v,w,x,y = right
    p,a,b,d = star.star(8,u,v,w)
    check(a+x<=7 and b+y<=7 and d<=6,'Right denominator')
    return p*A**(7-a-x)*B**(7-b-y)*D**(6-d)


def plane(weights,denominator,proof):
    groups = defaultdict(Counter)
    for (h,left,right),c in weights.items():
        tag,gamma = shape(h,left)
        groups[tag][right] += gamma*c
    proof['groups'] = dict(Counter(t[0] for t in groups))
    total = multiply.C.constant(0)
    for (kind,*args),group in groups.items():
        inner = sum(c*aligned(r) for r,c in group.items() if c)
        if not inner:
            continue
        right = sum(c*multiply.lifted_term(*map(int,p)) for p,c in inner.terms())
        if kind=='path':
            left = multiply.A*multiply.path(8,tuple(args),0)
        else:
            p,a,b,d = multiply.triangle(8,*args)
            left = p*multiply.A**(7-a)*multiply.E**(7-b)*multiply.W**(13-d)
        total += left*right
    return list(multiply.rows(total*Q(-1,factorial(14)*denominator),(14,14,12)))


def from_record(rec, proof=None, *, reverse=False):
    """Return the rows for integrate_z5.integrate. Record rational identities if requested."""
    if proof is None:
        proof = {}
    proof['identities'] = []
    weights = transform(group(rec),proof['identities'],reverse)
    proof['terms_after_permutation'] = len(weights)
    return plane(weights,int(rec['denominator']),proof)


def load(path):
    raw = json.loads(path.read_text())
    if isinstance(raw,list):
        row,raw = raw
        check(row['index']==163,'Wrong archive')
    raw['terms'].sort()
    return raw


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('scalar',type=Path)
    parser.add_argument('--plane',type=Path,help='Save the plane intermediate')
    parser.add_argument('--reverse',action='store_true',help='Reverse the candidate list')
    args = parser.parse_args()
    raw = load(args.scalar)
    proof = dict(index=163,scalar_terms=len(raw['terms']),scalar_sha256=digest(raw),
                 denominator=raw['denominator'],reversed=args.reverse)
    rows = from_record(raw,proof,reverse=args.reverse)
    if args.plane:
        args.plane.write_text(json.dumps(rows,separators=(',',':'))+'\n')
    proof.update(plane_rows=len(rows),plane_sha256=digest(sorted(rows)))
    print(json.dumps(proof,indent=2))


if __name__=='__main__':
    main()
