"""Independent check of the one-flavour primitive and all physical levels through 24.

No imports from the construction. Every physical or endpoint token has explicit
oriented index slots. A contraction sets indices equal before reading off cycles.
"""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
from itertools import combinations,combinations_with_replacement,permutations,product
from math import factorial,comb
from pathlib import Path
import json
import sys

P = 1000003
ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT/'explore/twisted-holography-N4/finiteN_k2'
THRESHOLD = BASE/'threshold/primitive.json'
MOTION = BASE/'quantum-brane/one-flavour/primitive.json'
ODD = (1,2,3)
SUB = [s for n in range(4) for s in combinations(ODD,n)]
KEY = sorted(((a,b,s) for s in SUB for a,b in product(range(9),repeat=2)
              if 0<3*(a+b)+2*len(s)<=24),
             key=lambda t:(3*(t[0]+t[1])+2*len(t[2]),t))
ID = {k:i for i,k in enumerate(KEY)}
ENDS = ((),(-1,-2),(-1,-4),(-3,-2),(-3,-4))
NAMES = ('T','M','P','MM','R')
VAC = (-1,-2)
def parity(seq):
    return (-1)**sum(a>b for a,b in combinations(seq,2))

def odd(k):
    return (k in (-1,-2)) if k<0 else len(KEY[k][2])%2==0

def clean(poly):
    return {k:c for k,c in poly.items() if c}

def combine(*terms):
    out = Counter()
    for c,f in terms:
        for m,v in f.items():
            out[m] += c*v
    return clean(out)

def canonical(words):
    sign = 1
    blocks = []
    for word in words:
        if not word:
            sign *= 2
            continue
        total = sum(map(odd,word))
        if word[0]<0:
            if len(word)==2 and word!=VAC:
                return 0,()
        else:
            rotations = {}
            for k in range(len(word)):
                moved = sum(map(odd,word[:k]))
                key = word[k:]+word[:k]
                weight = (-1)**(moved*(total-moved))
                if key in rotations and rotations[key]!=weight:
                    return 0,()
                rotations[key] = weight
            word = min(rotations)
            sign *= rotations[word]
        if total%2:
            for w in blocks:
                if sum(map(odd,w))%2:
                    if w==word:
                        return 0,()
                    if w>word:
                        sign *= -1
        blocks.append(word)
    return sign,tuple(sorted(blocks))

def emit(out,words,coeff):
    s,m = canonical(words)
    if s:
        out[m] += s*coeff

def read(lines,old=False):
    out = Counter()
    for line in lines:
        c,*terms = line.split()
        words = []
        for term in terms:
            t,w = term[:-1].split('[')
            k = NAMES.index(t) if old else int(t)
            word = tuple(ID[0,0,tuple(map(int,x))] if old else int(x) for x in w.split(',') if x)
            words.append((ENDS[k][0],*word,ENDS[k][1]) if k else word)
        emit(out,words,Q(c))
    assert len(clean(out))==len(lines)
    return clean(out)

def multiply(a,b):
    out = Counter()
    for m,c in a.items():
        for n,d in b.items():
            emit(out,m+n,c*d)
    return clean(out)

def rotate(f,turn):
    out = Counter()
    for m,c in f.items():
        words = []
        for w in m:
            tokens = []
            for i in w:
                if i<0:
                    tokens.append(i)
                    continue
                x,y,s = KEY[i]
                t = tuple(1+(j-1+turn)%3 for j in s)
                c *= parity(t)
                tokens.append(ID[x,y,tuple(sorted(t))])
            words.append(tuple(tokens))
        emit(out,words,c)
    return clean(out)

def tree(f):
    out = Counter()
    for mono,c in f.items():
        prefix = 0
        for j,w in enumerate(mono):
            for k,i in enumerate(w):
                if i>=0:
                    x,y,s = KEY[i]
                    for a,b,t in product(range(x+1),range(y+1),SUB):
                        if not set(t)<=set(s):
                            continue
                        u = tuple(v for v in s if v not in t)
                        left,right = (a,b,t),(x-a,y-b,u)
                        if left not in ID or right not in ID:
                            continue
                        sign = (-1)**(prefix+len(s)+(1+len(t))*len(u))*parity(t+u)
                        new = w[:k]+(ID[left],ID[right])+w[k+1:]
                        emit(out,mono[:j]+(new,)+mono[j+1:],c*sign)
                prefix += odd(i)
    return clean(out)

def empty_action(f):
    out = Counter()
    for mono,c in f.items():
        pre = 0
        for j,w in enumerate(mono):
            for k,i in enumerate(w):
                if i in (-1,-2):
                    nw = w[:k]+(i-2,)+w[k+1:]
                    emit(out,mono[:j]+(nw,)+mono[j+1:],c*(-1)**pre)
                pre += odd(i)
    return clean(out)

def indices(mono):
    tokens = []
    labels = 0
    for w in mono:
        loop = w[0]>=0
        size = len(w) if loop else len(w)-1
        for j,k in enumerate(w):
            row = -1 if k in (-1,-3) else labels+(j-1)%size
            col = -1 if k in (-2,-4) else labels+j
            tokens.append((k,row,col))
        labels += size
    return tokens,labels

def sew(out,tokens,n,equalities,factor):
    # Index identifications only. The input token order is the coefficient order.
    color = list(range(n))
    for i,j in equalities:
        assert i>=0 and j>=0
        old,new = color[i],color[j]
        color = [new if k==old else k for k in color]
    unused = set(color)
    starts,tail = [],{}
    for j,(_,a,b) in enumerate(tokens):
        if a<0:
            starts.append(j)
        else:
            assert color[a] not in tail
            tail[color[a]] = j
            unused.discard(color[a])
        if b>=0:
            unused.discard(color[b])
    words,order = [],[]
    visited = set()
    for i in starts+list(range(len(tokens))):
        if i in visited:
            continue
        chain = []
        j = i
        while j not in visited:
            visited.add(j)
            k,_,b = tokens[j]
            chain.append(k)
            if odd(k):
                order.append(j)
            if b<0:
                break
            j = tail[color[b]]
        assert b<0 or i==j
        words.append(tuple(chain))
    emit(out,words,factor*2**len(unused)*parity(order))

def laplacian(f):
    out = Counter()
    for m,c in f.items():
        tokens,n = indices(m)
        pre = 0
        for i,(k,a,b) in enumerate(tokens):
            if k in (-1,-2):
                for j,(l,u,v) in enumerate(tokens):
                    if k+l==-5:
                        keep = [t for h,t in enumerate(tokens) if h not in (i,j)]
                        sew(out,keep,n,[(max(a,b),max(u,v))],c*(-1)**pre)
            pre += odd(k)
    return clean(out)

def trace(indices):
    sign,word = canonical((tuple(indices),))
    return {word:Q(sign)} if sign else {}

def cyclic_color(order,i,j,tokens,n):
    # Each consumed matrix X_ab is replaced on the color trace by E_ba.
    equal = []
    output = {}
    for k,t in enumerate(order):
        row,col = n+k,n+(k+1)%len(order)
        if t in ('a','b'):
            _,a,b = tokens[i if t=='a' else j]
            equal.extend(((row,b),(col,a)))
        else:
            output[t] = row,col
    return equal,output

def theta_sign(tokens,i,j,subsets):
    # Keep the Grassmann product as one list, using 4 for every odd matrix token.
    line = []
    sign = 1
    for subset in subsets:
        line.extend(subset)
        if len(subset)%2==0:
            line.append(4)
    for pos,(k,_,_) in enumerate(tokens):
        if pos in (i,j):
            x,y,s = KEY[k]
            extra = tuple(r for r in ODD if r not in s)
            line.extend(extra)
            sign *= parity(s+extra)*(-1)**((1+len(s))*len(extra))
        elif odd(k):
            line.append(4)
    assert sorted(a for a in line if a!=4)==[1,2,3]
    return sign*parity(line)

def marked(f,split=False):
    out = Counter()
    for mono,c in f.items():
        tokens,n = indices(mono)
        if split:
            assert len(mono)==2 and all(len(t)==2 and t[0]>=0 for t in mono)
            pairs = product((0,1),(2,3))
        else:
            pairs = permutations((r for r,(k,a,b) in enumerate(tokens) if k>=0),2)
        for i,j in pairs:
            si,sj = [set(KEY[tokens[p][0]][2]) for p in (i,j)]
            if si|sj!=set(ODD):
                continue
            rest = si&sj
            orderings = (('abU',1),('baU',-1)) if split else (
                ('baUV',1),('bUaV',-1),('aUbV',-1),('UabV',1))
            for subset in SUB:
                if not set(subset)<=rest or (split and set(subset)!=rest):
                    continue
                subsets = [subset]
                if not split:
                    subsets.append(tuple(sorted(rest-set(subset))))
                sign = theta_sign(tokens,i,j,subsets)
                kernels = {(1,0,0,1):Q(-1),(0,1,1,0):Q(1)} if split else jet_factors(tokens[i][0],tokens[j][0])
                for (dx,dy,ex,ey),rate in kernels.items():
                    untouched = []
                    for pos,(k,a,b) in enumerate(tokens):
                        if pos in (i,j):
                            continue
                        if split and pos<2:
                            k = ID[dy,dx,KEY[k][2]]
                        untouched.append((k,a,b))
                    for order,sg in orderings:
                        eq,outs = cyclic_color(order,i,j,tokens,n)
                        fresh = [(ID[dx,dy,subset],*outs['U'])]
                        if not split:
                            fresh.append((ID[ex,ey,subsets[1]],*outs['V']))
                        sew(out,fresh+untouched,n+len(order),eq,c*sign*rate*sg)
    return clean(out)

def triangle(a,b):
    out = {}
    for m,c in a.items():
        for n,d in b.items():
            out = combine((1,out),(1,marked({m+n:c*d},True)))
    return out

def pair(i,j,center=False):
    b = ID[0,0,tuple(a for a in ODD if a!=i)]
    g = ID[0,0,(j,)]
    sign = -1 if i==2 else 1
    body = trace((b,g))
    if center:
        body = combine((1,body),(Q(-1,2),multiply(trace((b,)),trace((g,)))))
    return combine((sign,body))

def checks():
    classical = json.loads(THRESHOLD.read_text())
    motion = json.loads(MOTION.read_text())
    cols = [read(classical['C'+str(i)],True) for i in range(4)]
    old_rho = read(classical['rho2'],True)
    adjust = motion['solution']
    first = read(motion['first_trace'])
    vacuum = {(VAC,VAC):Q(1)}
    new = [multiply(vacuum,first),{},read(adjust['K2']),read(adjust['K3'])]
    relation = read(adjust['rho2'])
    assert not adjust['rho1']
    def target(center):
        a = combine((1,pair(1,1,center)),(-1,pair(2,2,center)))
        op = multiply if center else triangle
        return combine((-2,op(pair(1,3,center),a)),(-2,op(pair(1,2,center),pair(2,3,center))))
    wanted = target(False)
    assert tree(first)==wanted==read(motion['rhs'])
    for turn in range(3):
        old = [rotate(v,turn) for v in cols]
        new_i = [rotate(v,turn) for v in new]
        result = []
        for j in range(4):
            left = tree(old[j])
            if j<3:
                left = combine((1,left),(1,laplacian(old[j+1])))
            if j==2:
                left = combine((1,left),(1,empty_action(rotate(old_rho,turn))))
            assert left==(multiply(vacuum,rotate(target(True),turn)) if not j else {}),('tree',turn,j,len(left))
            terms = [tree(new_i[j]),marked(old[j]),
                     laplacian(new_i[j+1]) if j<3 else {},
                     empty_action(rotate(relation,turn)) if j==2 else {}]
            residual = combine(*[(1,g) for g in terms])
            assert residual==(multiply(vacuum,rotate(wanted,turn)) if not j else {}),('motion',turn,j,len(residual))
            result.append(list(map(len,terms)))
    return result

@cache
def charge(i):
    x,y,s = KEY[i]
    return tuple(int(j in s) for j in ODD)+(x,y)

@cache
def split(i,j):
    x,y,a = KEY[i]
    z,w,b = KEY[j]
    if set(a)&set(b):
        return None
    k = ID[x+z,y+w,tuple(sorted(a+b))]
    return k,2*parity(a+b)*(-1)**(len(a)+len(b)+(1+len(a))*len(b))

def multisets(target,n):
    letters = [i for i in range(len(KEY)) if all(a<=b for a,b in zip(charge(i),target))]
    @cache
    def visit(lo,n,rem):
        if n==0:
            return ((),) if not any(rem) else ()
        if n>sum(rem):
            return ()
        ans = []
        for k in range(lo,len(letters)):
            i = letters[k]
            w = charge(i)
            if any(a>b for a,b in zip(w,rem)):
                continue
            for tail in visit(k,n-1,tuple(a-b for a,b in zip(rem,w))):
                if odd(i) and len(tail)>=3 and tail[2]==i:
                    continue
                ans.append((i,)+tail)
        return tuple(ans)
    return visit(0,n,target)

def coverings(slots):
    if not slots:
        yield ()
    elif len(slots)%2:
        for tr in combinations(slots,3):
            for rem in coverings(tuple(a for a in slots if a not in tr)):
                yield (tr,)+rem
    else:
        for k in slots[1:]:
            for rem in coverings(tuple(a for a in slots[1:] if a!=k)):
                yield ((slots[0],k),)+rem

def insert(basis,vec):
    v = {k:x%P for k,x in vec.items() if x%P}
    while v:
        p = min(v)
        if p not in basis:
            z = pow(v[p],-1,P)
            basis[p] = {i:z*x%P for i,x in v.items()}
            return True
        a = v[p]
        for i,b in basis[p].items():
            x = (v.get(i,0)-a*b)%P
            if x:
                v[i] = x
            else:
                v.pop(i,None)
    return False

@cache
def spin(pattern):
    # Multiplicities of integer angular momenta, tensoring one label at a time.
    states = Counter({0:1})
    for size,isodd in pattern:
        s = ((0,) if size==3 else (1,)) if isodd else range(size,-1,-2)
        nxt = Counter()
        for a,n in states.items():
            for b in s:
                for j in range(abs(a-b),a+b+1):
                    nxt[j] += n
        states = nxt
    return states[0]

@cache
def tensor_sorted(pattern):
    dim = spin(pattern)
    span = {}
    n = sum(a for a,_ in pattern)
    runs = []
    start = 0
    for length,p in pattern:
        if length>1:
            runs.append((start,start+length,p))
        start += length
    if dim:
        block = [i for i,(length,p) in enumerate(pattern) for _ in range(length)]
        seen = set()
        for pieces in coverings(tuple(range(n))):
            tag = tuple(sorted(tuple(block[j] for j in v) for v in pieces))
            if tag in seen:
                continue
            seen.add(tag)
            factors = [tuple(permutations(range(3))) if len(p)==3 else ((0,0),(1,1),(2,2)) for p in pieces]
            values = Counter()
            for entry in product(*factors):
                colors = [0]*n
                factor = parity(entry[0]) if n%2 else 1
                for part,fill in zip(pieces,entry):
                    for k,z in zip(part,fill):
                        colors[k] = z
                for l,r,p in runs:
                    if p:
                        if len(set(colors[l:r]))<r-l:
                            factor = 0
                            break
                        factor *= parity(colors[l:r])
                    colors[l:r] = sorted(colors[l:r])
                if factor:
                    values[tuple(colors)] += factor
            insert(span,values)
            if len(span)==dim:
                break
    assert len(span)==dim
    inverse = defaultdict(list)
    for j,col in enumerate(span.values()):
        for k,a in col.items():
            inverse[k].append((j,a))
    return tuple(span),dict(inverse)

@cache
def tensor(pattern):
    order = sorted(range(len(pattern)),key=lambda i:pattern[i],reverse=True)
    permuted = tuple(pattern[i] for i in order)
    pivots,values = tensor_sorted(permuted)
    if permuted==pattern:
        return pivots,values
    start,k = [0]*len(order),0
    for i in order:
        start[i] = k
        k += pattern[i][0]
    slots = [start[i]+j for i,(w,_) in enumerate(pattern) for j in range(w)]
    def turn(c):
        return tuple(c[j] for j in slots)
    return tuple(map(turn,pivots)),{turn(c):v for c,v in values.items()}

def basis(target,n):
    space = {}
    start = 0
    for multi in multisets(target,n):
        pattern = tuple((k,k>1 and odd(i)) for i,k in Counter(multi).items())
        pivots,inverse = tensor(pattern)
        if pivots:
            space[multi] = (start,pivots,inverse)
            start += len(pivots)
    return start,space

def derivatives(source,target):
    # Reverse one commutator at a time from each independent target coefficient.
    for labels,(_,colors,_) in target.items():
        for cs in colors:
            slots = list(zip(labels,cs))
            odd_flags = [int(odd(i)) for i in labels]
            out = Counter()
            for a,b in combinations(range(len(slots)),2):
                if a and slots[a]==slots[a-1] or slots[b]==slots[b-1] or cs[a]==cs[b]:
                    continue
                pair = split(labels[a],labels[b])
                if not pair:
                    continue
                i,factor = pair
                atom = (i,3-cs[a]-cs[b])
                factor *= parity((cs[a],cs[b],atom[1]))
                factor *= (-1)**(odd_flags[a]*sum(odd_flags[:a])+odd_flags[b]*(sum(odd_flags[:b])-odd_flags[a]))
                rem = slots[:a]+slots[a+1:b]+slots[b+1:]
                if odd(i):
                    if atom in rem:
                        continue
                    factor *= (-1)**sum(odd(z[0]) for z in rem if z<atom)
                else:
                    factor *= 1+rem.count(atom)
                ancestor,c = map(tuple,zip(*sorted(rem+[atom])))
                if ancestor not in source:
                    continue
                start,_,inverse = source[ancestor]
                for j,w in inverse.get(c,()):
                    out[start+j] += w*factor
            yield clean(out)

@cache
def jet_factors(i,j):
    # Expand the two affine shifts on the triangle directly in ordinary monomials.
    a,b,_ = KEY[i]
    c,d,_ = KEY[j]
    out = Counter()
    for h,k,l,m in product(range(a+1),range(b+1),range(c+1),range(d+1)):
        u,v = h+l,k+m
        s,t = a+c-u,b+d-v
        denom = prod_fac(h,k,l,m,a-h,b-k,c-l,d-m)
        p,q,r,z = h+k,l+m,a+b-h-k,c+d-l-m
        area = sum(Q((-1)**(x+y)*comb(p,x)*comb(z,y)*prod_fac(q+x,r+y),
                     factorial(q+r+x+y+2)) for x in range(p+1) for y in range(z+1))
        for dx in (0,1):
            dy = 1-dx
            jets = (u+dx,v+dy,s+dy,t+dx)
            out[jets] += (dx-dy)*area*prod_fac(*jets)/denom
    return clean(out)

def prod_fac(*args):
    n = 1
    for a in args:
        n *= factorial(a)
    return n

def quadratic_generators(target):
    groups = defaultdict(list)
    here = [i for i in range(len(KEY)) if all(x<=y for x,y in zip(charge(i),target))]
    for i,j in combinations_with_replacement(here,2):
        k = tuple(a+b for a,b in zip(charge(i),charge(j)))
        if any(x>y for x,y in zip(k,target)) or (i==j and odd(i)):
            continue
        groups[k].append((i,j))
    for k,words in groups.items():
        pivots = {}
        for word in words:
            pre = trace(word)
            v = tree(pre)
            while v:
                p = min(v)
                if p not in pivots:
                    pivots[p] = (pre,v)
                    break
                a,b = pivots[p]
                z = -v[p]/b[p]
                pre = combine((1,pre),(z,a))
                v = combine((1,v),(z,b))
            else:
                assert not tree(pre)
                yield k,(sum(map(odd,word))%2),pre

def product_columns(space,target,ell):
    if ell%2:
        return {},0,0
    gens = list(quadratic_generators(target))
    search = defaultdict(list)
    for i,(w,_,_) in enumerate(gens):
        search[w].append(i)
    def choose(start,rem,n):
        if n==1:
            for j in search[rem]:
                if j>=start:
                    yield (j,)
            return
        for j in range(start,len(gens)):
            w,s,_ = gens[j]
            if any(a>b for a,b in zip(w,rem)):
                continue
            for tail in choose(j+s,tuple(a-b for a,b in zip(rem,w)),n-1):
                yield (j,)+tail
    columns = defaultdict(dict)
    used = set()
    count = 0
    for labels in choose(0,target,ell//2):
        for i in set(labels)-used:
            assert not marked(gens[i][2]),(i,gens[i])
            used.add(i)
        pol = {():Q(1)}
        for i in labels:
            pol = multiply(pol,gens[i][2])
        vals = Counter()
        for mono,c in pol.items():
            letters = sum(mono,())
            sorted_letters = tuple(sorted(letters))
            if sorted_letters not in space:
                continue
            start,piv,_ = space[sorted_letters]
            for fill in product(range(3),repeat=len(mono)):
                atoms = list(zip(letters,(b for a in fill for b in (a,a))))
                odds = [z for z in atoms if odd(z[0])]
                if len(set(odds))<len(odds):
                    continue
                colors = tuple(x[1] for x in sorted(atoms))
                if colors in piv:
                    vals[start+piv.index(colors)] += parity(odds)*c
        vals = clean(vals)
        if vals:
            for slot,c in vals.items():
                columns[slot][count] = (c.numerator*pow(c.denominator,-1,P))%P
            count += 1
    return columns,len(used),count

def extra_tests():
    motion = json.loads(MOTION.read_text())
    closed = [read(lines) for lines in motion['quadratics']['cycles']]
    letters = [ID[0,0,s] for s in SUB if s]
    qs = [trace(w) for w in combinations_with_replacement(letters,2) if trace(w)]
    basis = {}
    for v in qs:
        insert(basis,{i:int(c) for i,c in tree(v).items()})
    assert len(qs)==25 and len(basis)==8
    span = {}
    for v in closed:
        assert not tree(v) and not marked(v)
        assert insert(span,{i:c.numerator*pow(c.denominator,-1,P) for i,c in v.items()})
    assert len(span)==17
    n = changes = 0
    for i,j,k,l in product(ODD,repeat=4):
        if i==j or k==l:
            continue
        a,b = pair(i,j),pair(k,l)
        g = marked(multiply(a,b))
        assert not combine((1,g),(1,tree(triangle(a,b))))
        n += 1
        changes += bool(g)
    assert (n,changes)==(36,24)
    return dict(quadratic_traces=len(qs),tree_rank=len(basis),closed=len(span),
                nonzero_individual_fans=sum(bool(marked(v)) for v in qs),
                ordered_products=n,nonzero_defects=changes)

def homotopies():
    # Word labels 0,1,2 = diagonal differences, 3,4,5 = B, 6,7,8 = E.
    def swap(word,s,weight):
        nxt = word[:s]+(word[s+1],word[s])+word[s+2:]
        # Include the sign of the odd prefix in each primitive itself.
        sign = (-1)**s
        variants[word] += sign*sign*weight
        variants[nxt] += sign*sign*weight
        return nxt
    variants,source = Counter(),Counter()
    for i in range(3):
        a = (i,i+3,i+6,i)
        b = (i,i+3,3+(i+1)%3,3+(i+2)%3)
        source[a] += 1
        source[b] += 1
        w = swap(swap(a,0,1),1,-1)
        assert swap(w,2,Q(1,2))==w
        if i==1:
            swap(swap(b,2,1),1,-1)
        if i==2:
            swap(swap(b,1,1),2,-1)
    assert combine((1,source),(-1,variants))=={(i,3,4,5):1 for i in range(3)}
    return dict(swaps=13,remaining_diagonal_sum=3)

def sparse(rows,cols):
    # Choose shortest live column, then shortest incident row. Augmentations go last.
    from heapq import heapify, heappush, heappop
    used = defaultdict(set)
    order = []
    for i,row in enumerate(rows):
        for j,x in list(row.items()):
            if x%P:
                row[j] = x%P
                used[j].add(i)
            else:
                del row[j]
    order = [(j>=cols,len(r),j) for j,r in used.items()]
    heapify(order)
    counts = [0,0]
    while order:
        augment,n,j = heappop(order)
        ids = used[j]
        if len(ids)!=n:
            continue
        i = min(ids,key=lambda k:len(rows[k]))
        counts[augment] += 1
        pivot = rows[i]
        val = pow(pivot.pop(j),-1,P)
        for k in pivot:
            used[k].remove(i)
            pivot[k] = pivot[k]*val%P
        ids.remove(i)
        for l in ids:
            row = rows[l]
            c = row.pop(j)
            for k,x in pivot.items():
                a = row.get(k,0)
                b = (a-c*x)%P
                if not b:
                    del row[k]
                    used[k].remove(l)
                else:
                    if not a:
                        used[k].add(l)
                    row[k] = b
        ids.clear()
        rows[i] = None
        for k in pivot:
            if used[k]:
                heappush(order,(k>=cols,len(used[k]),k))
    return counts[0],sum(counts)

def field_pairs(box):
    # Polarizations of the trace of two first derivatives of the superfield.
    def jets(i):
        x,y,s = KEY[i]
        for u,j in enumerate(s):
            yield j,s[:u]+s[u+1:],(-1)**u
        if x:
            yield 4,s,x
        if y:
            yield 5,s,y
    def ok(w):
        return all(a<=b for a,b in zip(w,box))
    letters = [i for i in range(len(KEY)) if ok(charge(i))]
    candidates = defaultdict(Counter)
    for i,j in product(letters, repeat=2):
        w = tuple(a+b for a,b in zip(charge(i),charge(j)))
        if not ok(w):
            continue
        for (a,u,c),(b,v,d) in product(jets(i),jets(j)):
            if a>b or set(u)&set(v):
                continue
            sign = parity(u+v)*(-1)**(odd(i)*len(v))
            emit(candidates[w,a,b],((i,j),),sign*c*d)
    grouped = defaultdict(dict)
    for (w,_,_),g in candidates.items():
        if insert(grouped[w],g):
            g = clean(g)
            assert not tree(g),g
            assert not marked(g)
            yield w,g

def subcharges(box):
    return product(*(range(x+1) for x in box))

def canonical_charge(w):
    return tuple(sorted(w[:3])+sorted(w[3:]))


def all_ranks(box):
    dim = []
    outgoing = []
    prev = None
    for n in range(sum(box)+1):
        count,space = basis(box,n)
        dim.append(count)
        if prev is not None:
            rk = sparse(list(derivatives(prev,space)),dim[-2])[0] if dim[-2] and count else 0
            outgoing.append(rk)
        prev = space
    while not dim[-1] and len(dim)>1:
        dim.pop()
    outgoing = (outgoing+[0])[:len(dim)]
    h = [d-a-b for d,a,b in zip(dim,[0]+outgoing,outgoing)]
    assert min(h)>=0
    return dim,outgoing,h

def diagonal(box):
    # Reduce diagonal products modulo P, one generator and all its powers at a time.
    gens = list(field_pairs(box))
    zero = (0,)*5
    state = {zero:{():{():1}}}
    for w,g in gens:
        for q in [q for q in sorted(state,key=sum,reverse=True) if all(a+b<=c for a,b,c in zip(q,w,box))]:
            # Only multiply earlier products by this generator and its powers.
            vectors = list(state[q].values())
            while all(a+b<=c for a,b,c in zip(q,w,box)):
                q = tuple(a+b for a,b in zip(q,w))
                nxt = state.setdefault(q,{})
                new = []
                for v in vectors:
                    out = Counter()
                    for mono,c in v.items():
                        for (pair,),d in g.items():
                            atoms = mono+pair
                            odds = [x for x in atoms if odd(x)]
                            if len(set(odds))==len(odds):
                                out[tuple(sorted(atoms))] += c*d*parity(odds)
                    if insert(nxt,out):
                        new.append(clean(out))
                vectors = new
                if not vectors:
                    break
        # Further powers of this generator have already been included.
    return len(gens),{q:Counter(map(len,space)) for q,space in state.items()}

def central(box):
    # Logarithmic derivative of the Hilbert series in the length variable.
    coeffs = {0:{(0,)*5:1}}
    powers = defaultdict(list)
    for i in range(len(KEY)):
        for j in range(1,sum(box)+1):
            w = tuple(x*j for x in charge(i))
            if any(x>y for x,y in zip(w,box)):
                break
            powers[j].append((w,(-1)**((j-1)*odd(i))))
    for n in range(1,sum(box)+1):
        c = Counter()
        for j in range(1,n+1):
            for w,sign in powers[j]:
                for t,num in coeffs[n-j].items():
                    q = tuple(x+y for x,y in zip(t,w))
                    if all(x<=y for x,y in zip(q,box)):
                        c[q] += sign*num
        assert all(v>=0 and v%n==0 for v in c.values())
        coeffs[n] = {q:v//n for q,v in c.items() if v}
    for n,counts in coeffs.items():
        for q,v in counts.items():
            yield canonical_charge(tuple(x-y for x,y in zip(box,q))),n,v

def full(box,records):
    z = [[0]*(sum(box)+1) for _ in range(3)]
    for q,n,v in central(box):
        for s,seq in zip(z,records[q]):
            for j,d in enumerate(seq):
                s[n+j] += d*v
    return z

def threshold():
    # Pauli traces with one common i suppressed in the odd length.
    klass = json.loads(THRESHOLD.read_text())
    a = combine((1,pair(1,1,True)),(-1,pair(2,2,True)))
    b = pair(3,1,True)
    primitive = combine(*[(1,read(klass['C'+str(i)],True)) for i in range(4)])
    z = multiply(multiply(a,b),primitive)
    z = combine(*[(1,rotate(z,i)) for i in range(3)])
    assert len(z)==8610
    physical = Counter()
    for m,v in z.items():
        if all(x>=-2 for w in m for x in w):
            assert m[:2]==(VAC,VAC)
            physical[m[2:]] += v
    _,space = basis((4,4,4,0,0),7)
    count,degree6 = basis((4,4,4,0,0),6)
    incoming = list(derivatives(degree6,space))
    def pauli(f):
        total = Counter()
        for m,v in f.items():
            if min(map(len,m))<2:
                continue
            letters = sum(m,())
            assert max(map(len,m))<=4
            def tr(w):
                if len(w)==2:
                    return 2*int(w[0]==w[1])
                if len(w)==3:
                    return 2*parity(w) if len(set(w))==3 else 0
                a,b,c,d = w
                return 2*(int(a==b and c==d)-int(a==c and b==d)+int(a==d and b==c))
            parts = []
            for w in m:
                parts.append([(cs,tr(cs)) for cs in product(range(3),repeat=len(w)) if tr(cs)])
            for vals in product(*parts):
                cs = sum((x for x,_ in vals),())
                coeff = int((-1)**(sum(len(w)==3 for w in m)//2))*v
                for _,x in vals:
                    coeff *= x
                atoms = list(zip(letters,cs))
                odds = [z for z in atoms if odd(z[0])]
                if len(set(odds))==len(odds):
                    total[tuple(sorted(atoms))] += coeff*parity(odds)
        return clean(total)
    assert not pauli(tree(physical))
    tested = pauli(physical)
    for atoms,v in tested.items():
        labels,cs = map(tuple,zip(*atoms))
        if labels in space:
            start,piv,_ = space[labels]
            if cs in piv:
                incoming[start+piv.index(cs)][count] = v.numerator*pow(v.denominator,-1,P)
    assert sparse(incoming,count)==(47,48)
    return dict(meson_terms=len(z),physical_terms=len(physical),pauli_terms=len(tested),
                incoming=47,augmented=48)

def prescribed(r,record):
    charge_box = (4-r,)*3+(r,r)
    ell = 7-r
    dims,values,h = record
    extra = count = 0
    both = values[ell-1]
    if not ell%2:
        _,old = basis(charge_box,ell-1)
        _,space = basis(charge_box,ell)
        rows = list(derivatives(old,space))
        cols,extra,count = product_columns(space,charge_box,ell)
        for k,row in enumerate(rows):
            row.update({dims[ell-1]+i:c for i,c in cols.get(k,{}).items()})
        base,both = sparse(rows,dims[ell-1])
        assert base == values[ell-1]
    assert both+values[ell]==dims[ell]
    return dict(shift=r,length=ell,used=extra,products=count,with_products=both,
                dimensions=dims[ell-1:ell+2],incoming=values[ell-1],
                outgoing=values[ell],cohomology=h[ell])

def family():
    rows = {}
    sectors = []
    prescribed_rows = []
    for r in range(5):
        box = (4-r,)*3+(r,r)
        gens,diag = diagonal(box)
        for w in subcharges(box):
            q = canonical_charge(w)
            if q not in rows:
                rows[q] = all_ranks(q)
            h = Counter({j:num for j,num in enumerate(rows[q][2]) if num})
            if q==(4,4,4,0,0):
                assert h[7]==1
                del h[7]
            assert h==diag.get(w,{}),(q,h,diag.get(w,{}))
        data = {'shift':r,'generators':gens,'SU(2)':rows[box],'U(2)':full(box,rows)}
        sectors.append(data)
        if r:
            prescribed_rows.append(prescribed(r,rows[box]))
        print(r,gens,sum(data['SU(2)'][2]),sum(data['U(2)'][2]),file=sys.stderr,flush=True)
    table = {''.join(map(str,q)):row for q,row in rows.items()}
    return dict(order='dimensions, outgoing ranks, cohomology at each length starting at zero',
                sectors=sectors,canonical_charges=len(rows),prescribed=prescribed_rows,
                subcharge_sha256=sha256(json.dumps(table,sort_keys=True).encode()).hexdigest())

def balanced():
    known = {canonical_charge(q) for r in range(5) for q in subcharges((4-r,)*3+(r,r))}
    def rep(m,k):
        return tuple((m+i)//k for i in range(k))
    need = {rep(a,3)+rep(b,2) for a in range(13) for b in range(9) if 2*a+3*b<=24}
    extra = sorted(need-known,reverse=True)
    assert len(extra)==4
    cases = []
    for q in extra+[(3,4,5,0,0)]:
        row = all_ranks(q)
        n,diag = diagonal(q)
        assert Counter({i:v for i,v in enumerate(row[2]) if v})==diag.get(q,{})
        out = dict(box=q, generators=n,cohomology=sum(row[2]),table=row)
        print(out,file=sys.stderr,flush=True)
        cases.append(out)
    return dict(balanced_weights=len(need),extra=cases[:-1],adjacent=cases[-1])

def all_levels():
    # Length Euler characteristic, with spin-one Cartan weights for each colour.
    adj = Counter({(0,0):1})
    centre = Counter({0:1})
    for i,(x,y,s) in enumerate(KEY):
        level = 3*(x+y)+2*len(s)
        for m in (-1,0,1):
            more = Counter()
            for (d,r),v in adj.items():
                for j in range(1,(24-d)//level+1):
                    more[d+j*level,r+j*m] += v*(-1)**j
                    if odd(i):
                        break
            adj.update(more)
        more = Counter()
        for d,v in centre.items():
            for j in range(1,(24-d)//level+1):
                more[d+j*level] += v
                if odd(i):
                    break
        centre.update(more)
    su = [adj[d,0]-adj[d,1]+2*(d==24) for d in range(25)]
    u = [sum(su[d-j]*centre[j] for j in range(d+1)) for d in range(25)]
    return {'SU(2)':su,'U(2)':u,'central':[centre[d] for d in range(25)]}

if __name__=='__main__':
    receipt = dict(prime=P,primitive=checks(),other=extra_tests(),homotopy=homotopies(),
                   threshold=threshold(),family=family(),
                   balanced=balanced(),levels=all_levels(),
                   inputs={p.parent.name:sha256(p.read_bytes()).hexdigest() for p in (THRESHOLD,MOTION)})
    print(json.dumps(receipt,indent=2,sort_keys=True))
