"""Original Wagner polynomial, four separate compatibility reductions, and endpoints."""
from collections import Counter,defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import combinations,permutations,product
from math import comb,factorial,prod
from pathlib import Path
import json
import sys
from flint import fmpz_mpoly_ctx,fmpz_mpoly

HERE=Path(__file__).resolve().parent
AREA=HERE.parents[1]/'explore/circuit-general'
TARGET=AREA/'bulk3-angular/star-triangle/wagner.json'
EDGES=next(x['edges'] for x in json.loads((AREA/'fiveloop/skel5.json').read_text())
           if x['name']=='V8_4')
ORDER=(0,1,2,3,5,9,6,4,7,11,8,10)
CTX=fmpz_mpoly_ctx.get(tuple('x'+str(i) for i in reversed(range(12))))
X=CTX.gens()[::-1]
ONE=CTX.constant(1)
ZERO=CTX.constant(0)
forms={}


def require(test,label):
    if not test:raise ArithmeticError(label)


def identify(p):
    if p.leading_coefficient()<0:p=-p
    key=str(p)
    forms[key]=p
    return key


def parse(lines):
    return {identify(fmpz_mpoly(s,CTX)) for s in lines}


def parts(p):
    return {identify(g) for g,n in p.factor()[1] if len(g)>1} if p else set()


def kirchhoff():
    # 7 x 7 rooted Laplacian with reciprocal edge variables, clearing denominators
    # via the Cauchy-Binet formula. Components are checked by edge contractions.
    result=ZERO
    for cut in combinations(range(12),5):
        v=list(range(8))
        for i,(u,w) in enumerate(EDGES):
            if i in cut:continue
            if v[u]==v[w]:break
            v=[v[u] if s==v[w] else s for s in v]
        else:
            term=ONE
            for i in cut:term=term*X[i]
            result=result+term
    return result


def prefix_orders():
    edges=list(map(tuple,EDGES))
    ans=[]
    for g in permutations(range(8)):
        images=[tuple(sorted([g[u],g[v]])) for u,v in EDGES]
        if set(images)!=set(edges):continue
        a=tuple(edges.index(images[j]) for j in ORDER[:8])
        if set(a)==set(ORDER[:8]):ans.append(a)
    require(len(set(ans))==len(ans)==4,'Prefix orders')
    return sorted(ans)


def all_cliques(nodes,links):
    # Increasing search including all singletons and all nonmaximal cliques.
    neighbours={i:set() for i in nodes}
    for i,j in links:
        neighbours[i].add(j)
        neighbours[j].add(i)
    def visit(before,candidates):
        for i in sorted(candidates):
            now=before+(i,)
            yield now
            yield from visit(now,{j for j in candidates&neighbours[i] if j>i})
    return list(visit((),set(nodes)))


def step(nodes,links,j):
    # Incident edges in an augmented graph include both endpoint markers.
    ids=sorted(nodes)
    coeff=[]
    for code in ids:
        p=forms[code]
        a=p.derivative(11-j)
        require(not a.derivative(11-j),'Linear step')
        coeff.append((a,p-X[j]*a))
    events={(-2,-1):set()}
    for i,(a,b) in enumerate(coeff):
        events[-2,i]=parts(b)
        events[-1,i]=parts(a if a else b)
    for h,k in links:
        i=ids.index(h)
        l=ids.index(k)
        a,b=coeff[i]
        c,d=coeff[l]
        events[i,l]=parts(a*d-b*c)
    out=set()
    for three in combinations(range(-2,len(nodes)),3):
        tri=list(combinations(three,2))
        if all(pair in events for pair in tri):
            active=set.union(*(events[pair] for pair in tri))
            out.update(combinations(sorted(active),2))
    return set.union(*events.values()),out


@cache
def coefficients(key,j):
    p=forms[key]
    partial=[{} for _ in range(int(p.degrees()[11-j])+1)]
    for b,c in p.terms():
        u=list(map(int,b))
        k=u[11-j]
        u[11-j]=0
        partial[k][tuple(u)]=c
    return tuple(CTX.from_dict(x) if x else ZERO for x in partial)


def sylvester(a,b):
    # Independent Sylvester determinant over the remaining polynomial ring.
    n=len(a)-1
    m=len(b)-1
    rows=[(i,a) for i in range(m)]+[(i,b) for i in range(n)]
    sums={0:ONE}
    for offset,entries in rows:
        new={}
        for i,p in enumerate(entries,offset):
            if not p: continue
            for mask,s in sums.items():
                if mask>>i&1:continue
                v=s*p
                dest=mask|(1<<i)
                if (mask>>(i+1)).bit_count()%2:v=-v
                new[dest]=new.get(dest,ZERO)+v
        sums=new
    v=sums[(1<<(m+n))-1]
    require(v,'No coincident sections at a generic point')
    return v


@cache
def single(key,j,all_coefficients):
    a=coefficients(key,j)
    out=set()
    for p in (a if all_coefficients else (a[0],a[-1])):
        out.update(parts(p))
    if len(a)>=3:
        out.update(parts(sylvester(a,[k*h for k,h in enumerate(a) if k])))
    return out


@cache
def double(key,other,j):
    return parts(sylvester(coefficients(key,j),coefficients(other,j)))


def section(names,j,all_coefficients):
    out=set()
    for key in names:
        out.update(single(key,j,all_coefficients))
    active=sorted(k for k in names if len(coefficients(k,j))>=2)
    for h,k in combinations(active,2):
        out.update(double(h,k,j))
    return out


def profile(cliques):
    union9,union10=set(),set()
    nquad=Counter()
    degree=0
    for clique in cliques:
        ds=[len(coefficients(k,7))-1 for k in clique]
        require(max(ds)<=2 and ds.count(2)<=1,'At most one quadratic')
        nquad[ds.count(2)]+=1
        U=section(clique,7,True)
        degree=max(degree,max((len(coefficients(k,11))-1 for k in U),default=0))
        union9.update(U)
        union10.update(section(U,11,False))
    return union9,union10,[nquad[0],nquad[1]],degree


def star(p,roster):
    x,y,z=X[:3]
    A=p.derivative(11).derivative(10)
    R=p-(x*y+x*z+y*z)*A
    B,C,D=[R.derivative(i) for i in (11,10,9)]
    E=R-x*B-y*C-z*D
    a,b,c=[(B+C+D)-2*s for s in (B,C,D)]
    require(4*A*E==a*b+a*c+b*c,'Shifted star identity')
    require(all(min(h.coeffs())>0 for h in [a,b,c,A]),'Positive shifts')
    for f in (A,a,b,c,B,C,D,E):
        require(parts(f)<=roster,'Every endpoint factor')


def alphabet(roster,n):
    # Test the nested ordering by substitution t^(16^k), with x10=1.
    j=ORDER[n]
    rem=ORDER[n+1:]
    exponents={e:16**(len(rem)-k-2) for k,e in enumerate(rem[:-1])}
    def leading(p):
        require(p,'Non-endpoint root')
        pairs=[]
        for b,c in p.terms():
            vector=tuple(int(b[11-e]) for e in rem)
            require(max(vector)<16,'Unique base-16 digit')
            v=sum(exponents[e]*a for e,a in zip(rem,vector) if e in exponents)
            pairs.append((v,vector,int(c)))
        require(len({v for v,_,_ in pairs})==len(pairs),'No dominant tie')
        return min(pairs)[1:]
    angle={e:Q(1,32**(i+1)) for i,e in enumerate(ORDER[:-1])}
    angle[10]=0
    scales=defaultdict(Counter)
    for code in roster:
        p=coefficients(code,j)
        require(len(p)<=2,'Integration letters must be rational')
        if len(p)==1:continue
        a,u=leading(p[0])
        b,v=leading(p[1])
        delta=tuple(h-k for h,k in zip(a,b))
        letter=Q(-u,v)
        require(letter in (-1,1,Q(-1,2)),'Alphabet coefficient')
        phase=sum(h*angle[e] for h,e in zip(delta,rem))
        require(abs(phase)<angle[j]/2,'Separated rays')
        scales[delta][letter]+=1
    rows=[]
    for delta,counts in sorted(scales.items()):
        require(counts.get(1,0)<=1,'No repeated positive limit')
        if Q(-1,2) in counts:
            require(set(counts)=={-1,Q(-1,2)} and n==9,'Separate exceptional scale')
        rows.append(dict(valuation=list(delta),roots={str(x):counts[x] for x in sorted(counts)}))
    return dict(edge=j,polynomials=len(roster),scales=rows)



def logarithmic_coefficients():
    # Expand every term of the threefold primitive including the seven corner signs.
    # Multiply by (q-1)! M! / prod_i(n_i-1)! so that all coefficients are integers.
    stats=Counter()
    ring=fmpz_mpoly_ctx.get(('A','B','C'))
    x=ring.gens()
    for q in range(2,10):
        for n in product(range(1,q),repeat=3):
            M=sum(n)-q
            if M<=0:continue
            require(all(M<a+b for a,b in combinations(n,2)),'Strict pair inequality')
            stats['triples']+=1
            for mask in range(1,8):
                u=[a if mask>>i&1 else ring.constant(0) for i,a in enumerate(x)]
                terms=ring.constant(0)
                for k in product(*(range(b) for b in n)):
                    depth=3+sum(k)
                    if depth<q:continue
                    exps=[b-1-j for b,j in zip(n,k)]
                    if any(h and not t for h,t in zip(exps,u)):continue
                    coeff,rem=divmod(factorial(M),factorial(depth-q)*prod(map(factorial,exps)))
                    require(not rem,'Integral binomial')
                    sign=(-1)**(sum(k)+q-1+3-mask.bit_count())
                    terms+=sign*coeff*prod(t**h for t,h in zip(u,exps))*sum(u)**(depth-q)
                    stats['primitive_terms']+=1
                expected=sum(((-1)**(M+3-mask.bit_count()+b-1)*comb(M-1,b-1)*a**M
                              for a,b in zip(u,n) if b<=M),ring.constant(0))
                require(terms==expected,'Single-arm log coefficient')
                stats['corners']+=1
                stats['monomials']+=len(terms)
    return dict(stats)


def main():
    receipt=json.loads(TARGET.read_text())
    require(tuple(receipt['order'])==ORDER,'Order')
    U=kirchhoff()
    stages=[]
    bounds=[]
    actual=None
    for order in prefix_orders():
        nodes={identify(U)}
        links=set()
        sizes=[]
        letters=[]
        for n,j in enumerate(order):
            if order==ORDER[:8]:
                letters.append(alphabet(nodes,n))
                if n==3:star(U,nodes)
            sizes.append([len(nodes),len(links)])
            nodes,links=step(nodes,links,j)
        if letters:actual=letters
        require((len(nodes),len(links))==(21,83),'Final compatibility graph')
        cliques=all_cliques(nodes,links)
        require(len(cliques)==474,'All cliques')
        Q9,Q10,hist,degree=profile(cliques)
        rows=[nodes,Q9,Q10]
        cert,=[c for c in receipt['certificates'] if tuple(c['order'])==order]
        require(all(parse(cert['after_'+str(8+h)])==row for h,row in enumerate(rows)),'All projected factors')
        stages.append(dict(order=order,prefix=sizes,cliques=hist,max_degree_11=degree,
                           post_counts=[len(a) for a in rows]))
        bounds.append(rows)
    common=[set.intersection(*column) for column in zip(*bounds)]
    last=section(common[1],11,False)
    require(parse(receipt['simple10'])==last,'Simple depth-ten bound')
    common[2]&=last
    require(common[2]==parse(['x8 - x10','x8 + x10']),'Final letters')
    actual.extend(alphabet(row,n) for n,row in enumerate(common,8))
    require(actual==receipt['steps'],'All limiting letters')
    return dict(cotrees=len(U),elimination=stages,common=[sorted(x) for x in common],
                endpoints=[dict(edge=k['edge'],scales=len(k['scales']),
                                positive=sum(c['roots'].get('1',0) for c in k['scales']),
                                half=sum(c['roots'].get('-1/2',0) for c in k['scales'])) for k in actual],
                before_residue_test=1+len(ORDER[3:-1]),
                logarithm_check=logarithmic_coefficients(),after_residue_test=len(ORDER[3:-1]))


if __name__=='__main__':
    out=json.dumps(main(),indent=2)+'\n'
    dest=Path(__file__).with_suffix('.json')
    if sys.argv[1:]==['--write']:dest.write_text(out)
    else:require(dest.read_text()==out,'Replay')
    print(out,end='')
