"""Exact lower terms for the double-trace substitutions at paired momenta."""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import json
from flint import fmpq_mat

HERE=Path(__file__).resolve().parent
BASE=HERE.parent
ODD=(1,3,5)


def read(file):
    return json.loads((BASE/file).read_text())


def theta_tree(n,t):
    k2=-Q(3*n*n+10,20)
    k3=-Q(2*n*n+5,30)
    k4=Q(1,24)+n**2*(Q(1102559,5443200)-Q(35701,1935360)*t)+n**4*(Q(4216,212625)-Q(130727,92897280)*t)
    k5=Q(1,120)+n**2*(Q(64649,21288960)*t-Q(98477,3991680))+n**4*(Q(53281,3402000)-Q(130727,92897280)*t)
    s=-Q(n*n,4)
    weights={'4':k4,'3+1':s*k3,'2+2':k2*k2,'2+1+1':s*k2,'1+1+1+1':s*s}
    theta=Q(0)
    for key,r in read('degree_4.json')['total'].items():
        for word,d,(i,j,k),a,b in r['coefficients']:
            if not i and word==[[0,2],[1,3]]:
                assert i+j+k==6
                theta+=Q(a,b)*Q(n)**d*weights[key]*(-1)**k
    return theta/2-n*k5-n*k3*k3/2


def first():
    ranks=(4,5,6)
    mat=fmpq_mat([[n**j for j in ODD] for n in ranks])
    vec=fmpq_mat([[str(theta_tree(n,t)) for t in (0,1)] for n in ranks])
    answer=mat.inv()*vec
    data={}
    for i,j in enumerate(ODD):
        x,y=[Q(str(answer[i,k])) for k in (0,1)]
        assert [x,y-x]==[-Q(r) for r in read('tensor/components.json')['rows'][j][0]]
        data[j]=[x,y-x,Q(0)]
    return data


def fourth():
    rows=list(map(json.loads,(HERE/'double_four.jsonl').read_text().splitlines()))
    singles=list(map(json.loads,(BASE/'paired/quadratic_all.jsonl').read_text().splitlines()))
    assert len(rows)==len(singles)==50
    count=Counter()
    out=Counter()
    for i,(data,old) in enumerate(zip(rows,singles,strict=True)):
        assert data['graph']==i==old['graph'] and data['placements']==55
        assert all(Q(x)==-Q(y) for x,y in zip(data['combined']['1'],old['combined']['0']))
        count['point_checks']+=len(data['mode_checks'])
        by=Counter()
        for entry in data['sectors']:
            count['scalar_orbits']+=entry['terms']
            j=entry['rank']
            for k,c in enumerate(entry['normalized']):
                if entry['kind']=='square':
                    by[j,k]-=Q(c)/2
                    by[j+2,k]-=3*Q(c)/20
                else:
                    assert entry['kind']=='pair'
                    by[j+2,k]-=Q(c)/4
        for j in ODD:
            for k in (0,1):
                assert by[j,k]==Q(data['combined'][str(j)][k])
                out[j,k]+=Q(by[j,k],2)
    return {j:[out[j,0],out[j,1],Q(0)] for j in ODD},dict(count)


def assemble():
    tree=first()
    four,stats=fourth()
    total={j:list(map(sum,zip(tree[j],four[j]))) for j in ODD}
    def vectors(t):
        return {j:list(map(str,w)) for j,w in t.items()}
    return dict(tree_theta=vectors(tree),four_loop=vectors(four),lower=vectors(total),checks=stats)


if __name__=='__main__':
    print(json.dumps(assemble(),indent=2))
