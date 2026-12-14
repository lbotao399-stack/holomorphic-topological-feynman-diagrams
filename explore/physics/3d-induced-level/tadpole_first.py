"""First moments for all original edges, including the returning path."""
from fractions import Fraction as F
from math import factorial
import json
from pathlib import Path
import sympy as s
from tadpole import value


def verify():
    n,j=s.symbols('n j',integer=True,positive=True)
    # All sums here have already been multiplied by (1/2)_n.
    t0=2/((n+1)*(2*n+1))
    t1=1/(n*(2*n+1))
    t2=3/(2*(n-1)*(2*n+1))

    def one(a):
        return (4*t2-2*t1 +4*a*t1*(2*n+1)/(n+1)
                +a*(a+1)*t0*2*(2*n+1)/(n+2))

    p=3*(n-1)*(one(j)+one(n+1-j))/(4*n*(2*n+1))
    expected=3/(2*n+1)*(1-2*(n-1)*j*(n+1-j)/(n*(n+1)*(n+2)))
    assert s.cancel(p-expected)==0
    assert s.simplify(s.summation(expected,(j,1,n)))==1
    return str(s.factor(p))


def rise(v,d):
    return factorial(v+d-1)//factorial(v-1)


def opposite_residues(n,j,ell):
    # Exact completion of the radial Mellin integral by upper-plane poles.
    a=F(2*ell+1,2)
    m=n+1
    res=F(0)
    for i in range(m+2):
        if i in (j,j+1):
            continue
        x=F(1,rise(2*ell+1+i,m))
        for t in range(m+2):
            if t not in (j,j+1,i):
                x/=t-i
        res+=x
    other=F(0)
    for i in range(m):
        x=F(1)
        for t in range(m):
            if t!=i:
                x/=t-i
        for t in range(m+2):
            if t not in (j,j+1):
                x/=2*a+t+i
        other+=x
    assert res==other
    return res


def spoke(n,j):
    return F(3,2*n+1)*(1-F(2*(n-1)*j*(n+1-j),n*(n+1)*(n+2)))


def current(n,i,j):
    if j==n+1:
        return spoke(n,i)
    if i==0:
        return F(1,2)
    assert j==i+1
    return F(1,2)-sum(spoke(n,k) for k in range(1,i+1))


def archived():
    p=Path(__file__).resolve().parents[2]/'taxonomy/higher-order-completion/tadpole_all_edges.json'
    data=json.loads(p.read_text())
    vals=[]
    for item in data['moments']:
        if len(item['edges'])==1:
            edge=data['edges'][item['edges'][0]]
            v=F(item['value'].get('sqrtpi^4','0'))
            assert v==current(4,*edge)*value(4)
            vals.append([edge,str(v)])
    assert len(vals)==9
    return vals


if __name__=='__main__':
    checks=0
    rows=[]
    for n in range(2,22,2):
        vals=[spoke(n,j) for j in range(1,n+1)]
        assert sum(vals)==1 and vals==vals[::-1]
        assert current(n,n//2,n//2+1)==0
        for j in range(1,n+1):
            for ell in (0,1,6):
                assert opposite_residues(n,j,ell)>0
                checks+=1
        rows.append([n,*map(str,vals[:n//2])])
    print(json.dumps(dict(formula=verify(),radial=checks,archived=archived(),
                          spokes=rows),indent=2))
