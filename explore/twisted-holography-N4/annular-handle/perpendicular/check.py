"""Compact pairing, cyclic signs and matrix-unit endpoint checks."""
from collections import defaultdict
from fractions import Fraction
from itertools import product, permutations
import json


def sign(word):
    return (-1)**sum(x>y for i,x in enumerate(word) for y in word[i+1:])


def residue():
    # A one-coordinate map is a list (row, column, Dolbeault degree,
    # cutoff exponent in (1-chi), coefficient). Row/column parity equals
    # its Koszul index. Forms precede the matrices. 1-forms are h.
    g=[(0,0,0,1,1),(1,0,1,0,-1)]
    f=[(0,1,0,1,1),(0,0,1,0,1)]
    dual=[(0,1,0,0,1)]
    def pair(L,R):
        u=0
        for (i,j,k,l,s),(a,b,c,d,t) in product(L,R):
            if j!=a or i!=b: continue
            assert k+c==1
            # integral from 0 to 1 of (1-x)^(l+d)
            u+=Fraction(s*t*(-1)**(i+(i+j)*c),l+d+1)
        return u
    assert pair(f,g)==pair(g,f)==pair(g,dual)==1
    count=0
    # Every ordering of five Koszul factors. The product tensor law
    # and the two basis permutations compensate one another.
    for perm in permutations(range(5)):
        for cut in range(6):
            T=[int(i<cut) for i in perm]
            S=[1-j for j in T]
            through=sum(T[j]*S[i] for i in range(5) for j in range(i+1,5))
            moved=sign([i for i in perm if i<cut])*sign([i for i in perm if i>=cut])
            assert (-1)**through*moved*sign(perm)==1
            count+=1
    # Group barred forms with their holomorphic coordinates.
    assert [(-1)**(k*(k-1)//2) for k in (3,5)]==[-1,1]
    return count


def cyclic_signs():
    # entries (spatial parity, auxiliary-map parity, coefficient parity,
    # coefficient name, intrinsic sign, target parity on the object).
    def T(a):return (0,a,1-a,'column',1,0)
    def S(b):return (1,b,b,'row',(-1)**b,b)
    def tag(a,b):return (0,a^b,1^a^b,'tag',1,a)
    out={}
    for a,b in product(range(2),repeat=2):
        cases=[('aux', [T(a),tag(a,b),S(b)],1 if a or b else -1)]
        if a==b:
            cases.append(('D3',[tag(0,0),T(a),S(b)],(-1)**a))
        for kind,word,wanted in cases:
            vals=[]
            for r in range(3):
                rotated=word[r:]+word[:r]
                # reorder to spatial operators, then supermatrix operators,
                # then tag, row, column. Later variables cross earlier ones.
                factors=[]
                s=(-1)**rotated[0][5]
                for x,y,z,name,v,_ in rotated:
                    s*=v
                    factors.extend([0]*x+[1]*y+
                                   [{'tag':2,'row':3,'column':4}[name]]*z)
                vals.append(s*sign(factors))
            assert vals==[wanted]*3
            out[kind+str(a)+str(b)]=vals
    return out


def odd(v):
    return v[0] in ('p','b','c','d','e')


def mon(*w):
    return {tuple(w):1}


def plus(*terms):
    result=defaultdict(int)
    for scale,data in terms:
        for w,c in data.items():
            x=[a for a in w if odd(a)]
            if len(set(x))<len(x):continue
            result[tuple(sorted(w))]+=scale*c*sign(x)
    return {w:c for w,c in result.items() if c}


def mul(a,b):
    return plus(*((x*y,mon(*u,*v)) for u,x in a.items() for v,y in b.items()))


def deriv(a,x):
    terms=[]
    for w,c in a.items():
        for i,t in enumerate(w):
            if t==x:terms.append((c*(-1)**(odd(x)*sum(map(odd,w[:i]))),
                                  mon(*w[:i],*w[i+1:])))
    return plus(*terms)


def endpoints(N,K):
    # p,b denote psi and bar-psi. u,v denote u and bar-u.
    colors=range(N)
    flavors=range(K)
    allvars=[(a,i,r) for a,i,r in product('pbuv',colors,flavors)]
    def delta(f):
        terms=[]
        for a,b in ('bu','pv'):
            for i,r in product(colors,flavors):
                e=deriv(f,(b,i,r))
                if e:terms.append((1,deriv(e,(a,i,r))))
        return plus(*terms)
    count=0
    one=mon()
    def test(h,scalar,degree,action):
        nonlocal count
        assert delta(h)==plus((scalar,one))
        for w in allvars:
            u=mon(w)
            lhs=plus((1,delta(mul(h,u))),(-(-1)**degree,mul(h,delta(u))))
            assert lhs==plus((scalar,u),*action(w))
            count+=1
    J={}
    for i,j in product(colors,repeat=2):
        J[i,j]=plus(*((s,mon((a,i,r),(b,j,r))) for a,b,s in
                    [('v','p',1),('b','u',-1)] for r in flavors))
        def color(w):
            a,k,r=w
            if k==i and a in 'pu':return [(-1,mon((a,j,r)))]
            if k==j and a in 'bv':return [(+1,mon((a,i,r)))]
            return []
        test(J[i,j],0,1,color)
    for a,b in product(flavors,repeat=2):
        for kind,v in enumerate(('vp','bu','vu','bp')):
            h=plus(*((1,mon((v[0],i,b),(v[1],i,a))) for i in colors))
            def action(w):
                x,i,r=w
                if kind==0:
                    if x=='p' and r==b:return [(-1,mon(('p',i,a)))]
                    if x=='v' and r==a:return [(1,mon(('v',i,b)))]
                if kind==1:
                    if x=='b' and r==a:return [(-1,mon(('b',i,b)))]
                    if x=='u' and r==b:return [(1,mon(('u',i,a)))]
                if kind==2:
                    if x=='p' and r==b:return [(1,mon(('u',i,a)))]
                    if x=='b' and r==a:return [(1,mon(('v',i,b)))]
                if kind==3:
                    if x=='u' and r==b:return [(1,mon(('p',i,a)))]
                    if x=='v' and r==a:return [(-1,mon(('b',i,b)))]
                return []
            test(h,int(kind<2 and a==b)*N,int(kind<2),action)
            if kind==2:
                for j in J.values():
                    assert delta(mul(h,j))=={}
    # [Q0+Delta,cJ] and the second nested commutator on 1
    S=plus(*((1,mul(mon(('c',i,j)),J[i,j])) for i,j in J))
    Q0S=plus(*((1,mul(mon(('c',i,r),('c',r,j)),J[i,j]))
               for i,j,r in product(colors,repeat=3)))
    assert delta(S)=={}
    assert plus((2,Q0S),(1,delta(mul(S,S))))=={}
    return count


if __name__=='__main__':
    result={'ordered_residues':residue(),'cyclic_orders':cyclic_signs(),
            'operator_tests':[[n,k,endpoints(n,k)] for n,k in
                              product(range(1,4),range(1,4))]}
    print(json.dumps(result,indent=2,sort_keys=True))
