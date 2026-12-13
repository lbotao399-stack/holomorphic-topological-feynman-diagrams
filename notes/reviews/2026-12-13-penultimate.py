"""Independent integer-weight calculation and penultimate differential tests."""
from math import prod
from itertools import combinations,combinations_with_replacement,permutations,product
from pathlib import Path
from hashlib import sha256
import sys,json,subprocess
from collections import Counter
from functools import cache, lru_cache

axes=range(5)
null=(0,)*5
def sign(row):
    return (-1)**sum(i>j for t,j in enumerate(row) for i in row[:t])

def vec(i):
    return tuple(int(i==j) for j in axes)

def add(u,v):
    return tuple(x+y for x,y in zip(u,v))

def sub(u,v):
    return tuple(x-y for x,y in zip(u,v))

def mul(A,B):
    out=Counter()
    for a,x in A.items():
        for b,y in B.items():out[add(a,b)]+=x*y
    return out

def basis(A):
    return Counter(x for x in A)

def total(I):
    return tuple(I.count(i) for i in axes)

V=basis(map(vec,axes))
dual=basis(tuple(-a for a in v) for v in V)
Y=mul(dual,basis(total(I) for I in combinations_with_replacement(axes,2)))-V
F=mul(V,basis(total(I) for I in combinations(axes,2)))-basis(total(I) for I in combinations(axes,3))
assert sum(Y.values())==70 and sum(F.values())==40

def wedge(A):
    val=mul(A,A)
    val.subtract({add(x,x):n for x,n in A.items()})
    assert all(n%2==0 and n>=0 for n in val.values())
    return Counter({a:b//2 for a,b in val.items() if b})

@cache
def weight(l):
    # Newton recurrence in the symmetric algebra of the forty closed letters.
    if l==null:return 1
    m=sum(l)//3
    s=0
    for (i,j,k,u,v),m0 in F.items():
        a,b,c,d,e=l
        while True:
            a,b,c,d,e=a-i,b-j,c-k,d-u,e-v
            if min(a,b,c,d,e)<0: break
            s+=m0*weight(tuple(sorted((a,b,c,d,e))))
    assert s%m==0
    return s//m

def dimensions():
    out=[]
    for e in (5,7):
        row=[]
        for t,slots in enumerate((wedge(Y),Y,{null:1})):
            # t replaces one vector by two forms at each step
            powers=e+t
            W=mul(slots,dual) if e==5 else slots
            rank=0
            for rho in permutations(axes):
                pos=tuple(powers+i-j for i,j in enumerate(rho))
                for shift,c in W.items():
                    lam=sub(pos,shift)
                    assert sum(lam)==3*((8 if e==5 else 11)+2*t)
                    if min(lam)>=0:
                        rank+=sign(rho)*c*weight(tuple(sorted(lam)))
            row.append(rank)
        out.append(row)
    return out


base=(Path(__file__).resolve().parents[2] /
      'explore/sugra-11d-qme/curvature-coupling/third-order/uniqueness')
p=104729


def marks(line):
    mark,u,v,w,n,*tail=map(int,line.split())
    assert 0<n<=12 and len(tail)==4*n
    assert all(0<=i<5 for i in (mark,u,v,w))
    form={}
    for j0,a,b,x in zip(tail[::4],tail[1::4],tail[2::4],tail[3::4]):
        assert 0<=j0<5 and 0<=a<5 and 0<=b<5 and a!=b and 1<=x<=13
        for i,j,k in [(a,b,x),(b,a,-x)]:
            form[j0,i,j]=form.get((j0,i,j),0)+k
    for i,j,k in product(axes,repeat=3):
        assert form.get((i,j,k),0)+form.get((j,k,i),0)+form.get((k,i,j),0)==0
    V={(u,v,w):1,(u,w,v):1}
    bracket={}
    for (i,a,b),(j,c,d) in product(form,repeat=2):
        if len({a,b,c,d})!=4:
            continue
        l,=set(range(5))-{a,b,c,d}
        g=(l,i,j)
        bracket[g]=bracket.get(g,0)+sign([l,a,b,c,d])*form[i,a,b]*form[j,c,d]
    for g in bracket:
        assert bracket[g]%4==0
        bracket[g]//=4
    assert all(sum(V.get((i,i,j),0) for i in range(5))==0 for j in range(5))
    assert all(sum(bracket.get((i,i,j),0) for i in range(5))==0 for j in range(5))
    for A in (V,bracket):
        assert all(A.get((i,k,j),0)==z for (i,j,k),z in A.items())
    return mark,V,bracket,form


def contract(word,sample,e):
    labels=list(map(int,word))
    mark,V,A,F=sample
    blocks=[tuple(labels[j:j+3]) for j in range(0,len(labels),3)]
    total=0
    # Check both positions of the odd vector factor. Order the remaining
    # form triples greedily and compensate in every volume separately.
    for first,second,sgn in [(A,V,1),(V,A,-1)]:
        for l,r in product(first,second):
            row=[(label,k) for label,k in zip(labels[1:3]+labels[4:6],l[1:]+r[1:])]
            pins={e:l[0],e+1:r[0],e+2:mark}
            used=tuple(tuple(v for j,v in row if j==i) for i in range(e))
            if not all(len(set(a))==len(a) for a in used):
                continue
            rem=[(j,k) for j,k in enumerate(blocks) if j>=2]
            order=[]
            slots=[len(a) for a in used]
            while rem:
                key=max(rem,key=lambda b:sum(8 if x>=e else slots[x] for x in b[1]))
                rem.remove(key)
                idx,b=key
                for z in b:
                    if z<e:slots[z]+=1
                opt=tuple((tuple(zip(b,t)),f) for t,f in F.items()
                          if all(x<e or pins[x]==val for x,val in zip(b,t)))
                order.append((idx,b,opt))
            flip=1
            for idx in range(e):
                flip*=sign([j for j,b,_ in order for z in b if z==idx])
            co=sgn*first[l]*second[r]*flip*prod_sign(used)
            total+=co*evaluate(order,used)
    return total


def prod_sign(sets):
    ans=1
    for sector in sets:
        ans*=sign(sector)
    return ans


def evaluate(order,used):
    e=len(used)
    @lru_cache(8192)
    def more(n,S):
        if n==len(order):return 1
        answer=0
        for pairs,val in order[n][2]:
            R=list(S)
            for b,x in pairs:
                if b>=e:continue
                if x in R[b]:break
                if sum(int(i>x) for i in R[b])%2:val=-val
                R[b]=tuple(sorted(R[b]+(x,)))
            else:
                answer+=val*more(n+1,tuple(R))
        return answer
    r=more(0,used)
    more.cache_clear()
    return r


def tests(e,indices,binary):
    file=base/f'minor{e}.txt'
    data=file.read_text().splitlines()
    q=198 if e==5 else 220
    assert len(data)==2*q and len(set(data[q:]))==q
    allmarks=[marks(line) for line in data[:q]]
    distinct=sum(any(j not in (a,b) and x for (j,a,b),x in F.items())
                 for _,_,_,F in allmarks)
    for word in data[q:]:
        labels=tuple(map(int,word))
        assert labels[0]==e and labels[3]==e+1
        lower=labels[1:3]+labels[4:]
        assert len(lower)==5*e+2+(e==5)
        assert all(lower.count(j)==5 for j in range(e))
        assert all(lower.count(j)==1 for j in range(e,e+2+(e==5)))
        assert max(lower[:4])<e and lower[0]!=lower[1] and lower[2]!=lower[3]
        for j in range(6,len(labels),3):
            a,b,c=labels[j:j+3]
            assert a!=b and a!=c
    words=[data[i+q] for i in indices]
    jets=[data[i] for i in indices]
    raw='\n'.join([f'{e} {len(indices)}']+jets+[' '.join(w) for w in words])+'\n'
    rows=subprocess.check_output([binary],text=True,input=raw)
    rows=[list(map(int,row.split())) for row in rows.splitlines()]
    values=[[contract(w,allmarks[j],e) for j in indices] for w in words]
    assert rows==[[z%p for z in row] for row in values]
    determinant=sum(sign(perm)*prod(values[i][j] for i,j in enumerate(perm))
                    for perm in permutations(range(len(indices)))) % p
    return dict(volumes=e,checked_jets=q,checked_words=q,
                jets_with_three_distinct_indices=distinct,
                sha256=sha256(file.read_bytes()).hexdigest(),
                indices=indices,exact_integer_entries=values,
                sampled_minor=determinant)


def replay(binary):
    assert all(p%d for d in range(2,324))
    profiles=dimensions()
    assert profiles==[[773,219,21],[1297,240,20]]
    bounds=json.loads((base/'bounds.json').read_text())
    for key,d,row in [('M15',3,profiles[0]),('B20',8,profiles[1])]:
        for j,x in enumerate(row):
            jets=[1]*((8 if d==3 else 11)+2*j)+[2]*(2-j)
            assert [d+j,0,jets,x] in bounds[key]['profiles']
            if j:
                assert x==bounds[key]['degrees'][str(d+j)]
    results=[tests(5,[0,197,85,88,65],binary),tests(7,[0,219,97],binary)]
    return dict(character_dimensions=profiles,prime=p,checks=results)


if __name__=='__main__':
    print(json.dumps(replay(sys.argv[1]),indent=2))
