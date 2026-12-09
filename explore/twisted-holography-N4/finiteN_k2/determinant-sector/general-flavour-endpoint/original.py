"""Original polarized auxiliary operators at arbitrary flavour number.

Even variables: X[i,j], b[i,a], c[d,j], m[a,d].
Odd variables: beta[i,d], alpha[a,j], in that order.
The positive polynomial pairing gives an even monomial its factorial norm.
No original charge, odd relation, or endpoint variable is removed.
"""
from collections import defaultdict
from functools import lru_cache
from itertools import product
from math import factorial
from flint import fmpq, fmpq_mat


def clean(p):
    return {m: v for m, v in p.items() if v}


def add(*polys):
    out = defaultdict(fmpq)
    for p in polys:
        for m, v in p.items():
            out[m] += v
    return clean(out)


def scale(p, a):
    return clean({m: a*v for m, v in p.items()})


def multiply(p, q):
    out = defaultdict(fmpq)
    for (a, mask), v in p.items():
        for (b, other), w in q.items():
            if mask & other:
                continue
            sign = sum((other & ((1 << i)-1)).bit_count()
                       for i in range(mask.bit_length()) if mask >> i & 1) & 1
            out[(tuple(x+y for x,y in zip(a,b)), mask|other)] += (-1 if sign else 1)*v*w
    return clean(out)


def pairing(p, q):
    return sum((v*q.get(m,0)*factorial_norm(m) for m,v in p.items()),fmpq(0))


@lru_cache(None)
def factorial_norm(m):
    out = 1
    for a in m[0]:
        out *= factorial(a)
    return out


@lru_cache(None)
def compositions(n, k):
    if n < 0:
        return ()
    if k == 1:
        return ((n,),)
    return tuple((a,)+b for a in range(n+1) for b in compositions(n-a,k-1))


def contingency(rows, columns):
    if not rows:
        if not any(columns):
            yield ()
        return
    for row in compositions(rows[0],len(columns)):
        rest = tuple(c-v for c,v in zip(columns,row))
        if min(rest,default=0) >= 0:
            for tail in contingency(rows[1:],rest):
                yield row+tail


class Original:
    def __init__(self,q,k):
        self.q,self.k=q,k
        self.ne=q*q+2*q*k+k*k
        self.no=2*q*k
        self.one={((0,)*self.ne,0):fmpq(1)}

    def x(self,i,j): return self.q*i+j
    def b(self,i,a): return self.q*self.q+self.k*i+a
    def c(self,d,j): return self.q*self.q+self.q*self.k+self.q*d+j
    def m(self,a,d): return self.q*self.q+2*self.q*self.k+self.k*a+d
    def beta(self,i,d): return self.k*i+d
    def alpha(self,a,j): return self.q*self.k+self.q*a+j

    def ed(self,p,j):
        out={}
        for (a,mask),v in p.items():
            if a[j]:
                b=list(a);b[j]-=1
                out[(tuple(b),mask)]=v*a[j]
        return out

    def em(self,p,j):
        out={}
        for (a,mask),v in p.items():
            b=list(a);b[j]+=1
            out[(tuple(b),mask)]=v
        return out

    def od(self,p,j):
        return {(a,mask^(1<<j)):v*(-1 if (mask&((1<<j)-1)).bit_count()&1 else 1)
                for (a,mask),v in p.items() if mask>>j&1}

    def om(self,p,j):
        return {(a,mask|(1<<j)):v*(-1 if (mask&((1<<j)-1)).bit_count()&1 else 1)
                for (a,mask),v in p.items() if not mask>>j&1}

    def odd_relation(self,p,a,d):
        return add(*(self.em(self.od(p,self.beta(i,d)),self.b(i,a)) for i in range(self.q)),
                   *(self.em(self.od(p,self.alpha(a,j)),self.c(d,j)) for j in range(self.q)))

    def relation_adjoint(self,p,a,d):
        return add(*(self.om(self.ed(p,self.b(i,a)),self.beta(i,d)) for i in range(self.q)),
                   *(self.om(self.ed(p,self.c(d,j)),self.alpha(a,j)) for j in range(self.q)))

    def even_left(self,p,a,b):
        return add(*(self.om(self.od(p,self.alpha(b,j)),self.alpha(a,j)) for j in range(self.q)),
                   *(self.em(self.ed(p,self.m(b,d)),self.m(a,d)) for d in range(self.k)),
                   *(scale(self.em(self.ed(p,self.b(i,a)),self.b(i,b)),-1) for i in range(self.q)))

    def even_right(self,p,c,d):
        return add(*(self.om(self.od(p,self.beta(i,d)),self.beta(i,c)) for i in range(self.q)),
                   *(self.em(self.ed(p,self.m(a,d)),self.m(a,c)) for a in range(self.k)),
                   *(scale(self.em(self.ed(p,self.c(c,j)),self.c(d,j)),-1) for j in range(self.q)))

    def delta1(self,p):
        terms=[]
        for a,d in product(range(self.k),repeat=2):
            dm=self.ed(p,self.m(a,d))
            terms.extend(self.om(self.ed(dm,self.b(i,a)),self.beta(i,d)) for i in range(self.q))
            terms.extend(scale(self.om(self.ed(dm,self.c(d,j)),self.alpha(a,j)),-1) for j in range(self.q))
        return add(*terms)

    def delta0(self,p):
        return add(*(self.em(self.physical_contraction(p,i,j),self.x(i,j))
                     for i,j in product(range(self.q),repeat=2)))

    def delta(self,p): return add(self.delta0(p),self.delta1(p))

    def endpoint_adjoint(self,p):
        terms=[]
        for a,d in product(range(self.k),repeat=2):
            terms.extend(self.em(self.em(self.od(p,self.beta(i,d)),self.b(i,a)),self.m(a,d)) for i in range(self.q))
            terms.extend(scale(self.em(self.em(self.od(p,self.alpha(a,j)),self.c(d,j)),self.m(a,d)),-1) for j in range(self.q))
        return add(*terms)

    def multiplication(self,p,i,j):
        return add(*(self.em(self.om(p,self.alpha(a,j)),self.b(i,a)) for a in range(self.k)),
                   *(self.em(self.om(p,self.beta(i,a)),self.c(a,j)) for a in range(self.k)))

    def physical_contraction(self,p,i,j):
        return add(*(self.od(self.ed(p,self.b(i,a)),self.alpha(a,j)) for a in range(self.k)),
                   *(self.od(self.ed(p,self.c(a,j)),self.beta(i,a)) for a in range(self.k)))

    def symmetry_contraction(self,p,i,j):
        return add(*(self.od(self.ed(p,self.b(i,a)),self.alpha(a,j)) for a in range(self.k)),
                   *(scale(self.od(self.ed(p,self.c(a,j)),self.beta(i,a)),-1) for a in range(self.k)))

    def adjoint(self,p):
        return add(self.endpoint_adjoint(p),
                   *(self.multiplication(self.ed(p,self.x(i,j)),i,j)
                     for i,j in product(range(self.q),repeat=2)))

    def external_left(self,p,i,l,with_matrix=False):
        terms=[self.em(self.ed(p,self.b(l,a)),self.b(i,a)) for a in range(self.k)]
        terms += [self.om(self.od(p,self.beta(l,a)),self.beta(i,a)) for a in range(self.k)]
        if with_matrix:
            terms += [self.em(self.ed(p,self.x(l,j)),self.x(i,j)) for j in range(self.q)]
        return add(*terms)

    def external_right(self,p,j,m,with_matrix=False):
        terms=[self.em(self.ed(p,self.c(a,m)),self.c(a,j)) for a in range(self.k)]
        terms += [self.om(self.od(p,self.alpha(a,m)),self.alpha(a,j)) for a in range(self.k)]
        if with_matrix:
            terms += [self.em(self.ed(p,self.x(i,m)),self.x(i,j)) for i in range(self.q)]
        return add(*terms)

    def generator(self,g):
        kind,word,a,d=g
        if not word:
            assert kind==1
            return self.em(self.one,self.m(a,d))
        p=self.one
        for i,j in zip(word,word[1:]):p=self.em(p,self.x(i,j))
        if kind==0:return self.em(p,self.x(word[-1],word[0]))
        p=self.om(p,self.alpha(a,word[0])) if kind in (1,2) else self.em(p,self.c(a,word[0]))
        end=self.om(self.one,self.beta(word[-1],d)) if kind in (1,3) else self.em(self.one,self.b(word[-1],d))
        return multiply(p,end)

    def native_monomial(self,mono):
        p=self.one
        for g in mono:p=multiply(p,self.generator(g))
        return p

    def native_polynomial(self,poly):
        return add(*(scale(self.native_monomial(m),fmpq(v)) for m,v in poly.items()))

    def endpoint_keys(self,left,right,N,xd=None,ghost=None):
        """All charge-N monomials, retaining every nonnegative empty degree."""
        assert sum(left)==sum(right)
        q,k=self.q,self.k
        xd=(0,)*(q*q) if xd is None else xd
        left=tuple(left[i]-sum(xd[q*i:q*(i+1)]) for i in range(q))
        right=tuple(right[j]-sum(xd[q*i+j] for i in range(q)) for j in range(q))
        if min(left+right,default=0)<0:return
        loptions=[]
        roptions=[]
        for n in left:
            loptions.append([(b,mask) for mask in range(1<<k) for b in compositions(n-mask.bit_count(),k)])
        for n in right:
            roptions.append([(c,mask) for mask in range(1<<k) for c in compositions(n-mask.bit_count(),k)])
        for ls in product(*loptions):
            b=tuple(v for row,mask in ls for v in row)
            beta_mask=sum(mask<<(k*i) for i,(row,mask) in enumerate(ls))
            bcounts=tuple(sum(b[k*i+a] for i in range(q)) for a in range(k))
            betacounts=tuple(sum(mask>>d&1 for row,mask in ls) for d in range(k))
            for rs in product(*roptions):
                c=tuple(rs[j][0][d] for d in range(k) for j in range(q))
                alpha_mask=sum((rs[j][1]>>a&1)<<(q*k+q*a+j) for a,j in product(range(k),range(q)))
                alphacounts=tuple(sum(mask>>a&1 for row,mask in rs) for a in range(k))
                ccounts=tuple(sum(c[q*d:q*(d+1)]) for d in range(k))
                rows=tuple(N+bcounts[a]-alphacounts[a] for a in range(k))
                cols=tuple(N+ccounts[d]-betacounts[d] for d in range(k))
                g=-sum(b)-sum(c)
                if ghost is not None and g!=ghost:continue
                if min(rows+cols,default=0)<0:continue
                for m in contingency(rows,cols):
                    yield g,(xd+b+c+m,beta_mask|alpha_mask)

    def keys(self,left,right,N,full=False):
        if not full:
            yield from self.endpoint_keys(left,right,N)
            return
        def matrices(i,remaining,rows):
            if i==self.q:
                yield tuple(v for row in rows for v in row)
                return
            for total in range(left[i]+1):
                for row in compositions(total,self.q):
                    rest=tuple(c-v for c,v in zip(remaining,row))
                    if min(rest,default=0)>=0:
                        yield from matrices(i+1,rest,rows+[row])
        for xd in matrices(0,right,[]):
            yield from self.endpoint_keys(left,right,N,xd)


def matrix(columns):
    keys=sorted(set().union(*(p.keys() for p in columns))) if columns else []
    indexes={v:i for i,v in enumerate(keys)}
    out=fmpq_mat(len(keys),len(columns))
    for j,p in enumerate(columns):
        for key,v in p.items():out[indexes[key],j]=v
    return out,keys


def kernel(columns,domain):
    mat,_=matrix(columns)
    if not mat.nrows():return [{m:fmpq(1)} for m in domain]
    rr,rank=mat.rref()
    pivots=[next(j for j in range(len(domain)) if rr[i,j]) for i in range(rank)]
    free=sorted(set(range(len(domain)))-set(pivots))
    return [clean({domain[j]:fmpq(1),**{domain[p]:-rr[i,j] for i,p in enumerate(pivots) if rr[i,j]}})
            for j in free]


def rank(columns):return matrix(columns)[0].rank()


def relative_highest_basis(engine,keys,N,full=False):
    columns=[]
    for key in keys:
        p={key:fmpq(1)}
        images={}
        for a,b in product(range(engine.k),repeat=2):
            if a!=b:
                for side,op in enumerate((engine.even_left,engine.even_right)):
                    images.update({('even',side,a,b,m):v for m,v in op(p,a,b).items()})
            images.update({('relative',a,b,m):v for m,v in engine.relation_adjoint(p,a,b).items()})
        for i in range(engine.q-1):
            for side,op in enumerate((engine.external_left,engine.external_right)):
                images.update({('highest',side,i,m):v for m,v in op(p,i,i+1,full).items()})
        columns.append(images)
    return kernel(columns,keys)


def cohomology(q,k,N,left,right,full=False):
    engine=Original(q,k)
    blocks=defaultdict(list)
    for g,key in engine.keys(tuple(left),tuple(right),N,full):blocks[g].append(key)
    bases={g:relative_highest_basis(engine,keys,N,full) for g,keys in sorted(blocks.items())}
    differential=engine.adjoint if full else engine.endpoint_adjoint
    ranks={g:rank([differential(p) for p in basis]) for g,basis in bases.items()}
    endpoint_laplacian=sum(v*(v+1-2*i) for part in (left,right) for i,v in enumerate(part,1))+2*N*sum(left)
    for g,basis in bases.items():
        for p in basis:
            image=differential(p)
            assert not differential(image)
            if not full:
                assert add(engine.delta1(engine.endpoint_adjoint(p)),
                           engine.endpoint_adjoint(engine.delta1(p)))==scale(p,endpoint_laplacian)
            for a,d in product(range(k),repeat=2):
                assert not engine.relation_adjoint(image,a,d)
                assert engine.even_left(p,a,d)==scale(p,N if a==d else 0)
                assert engine.even_right(p,a,d)==scale(p,N if a==d else 0)
    answer={g:len(basis)-ranks.get(g,0)-ranks.get(g+1,0) for g,basis in bases.items()}
    assert min(answer.values(),default=0)>=0
    return dict(q=q,k=k,N=N,left=list(left),right=list(right),full=full,
                endpoint_laplacian_scalar=None if full else endpoint_laplacian,
                raw_dimensions={str(g):len(keys) for g,keys in sorted(blocks.items())},
                relative_highest_dimensions={str(g):len(basis) for g,basis in bases.items()},
                differential_ranks={str(g):r for g,r in ranks.items()},
                cohomology={str(g):n for g,n in answer.items() if n})
