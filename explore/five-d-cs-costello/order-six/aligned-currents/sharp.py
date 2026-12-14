"""Fixed-component ranks through length two, then arbitrary prescribed lists."""
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
import json
from flint import fmpq_mat

HERE=Path(__file__).resolve().parent


def matrix(rows):
    return fmpq_mat([list(map(str,row)) for row in rows])


def certify():
    local=json.loads((HERE/'local.json').read_text())
    direct=json.loads((HERE/'word.json').read_text())
    assert local['frame']==direct['frame']==[2,3]
    out={}
    for i,r in direct['graphs'].items():
        lifts={k:list(map(Q,v)) for k,v in local['graphs'][i]['vectors'].items()}
        rows=[[list(map(Q,v)) for v in terms] for terms in r['first']]
        assert matrix(sum(rows,[])).rank()==3
        cases={}
        for j,t in enumerate(rows):
            p=((1,-1,2,-2),(0,1,3,-4))[j]
            for e,k,tail,split in ((1,0,0,i=='385'),(13,17,2,i!='383')):
                a,b=p[tail:tail+2]
                left,right=('1000','0100') if tail==0 else ('0010','0001')
                mean=Q(1,2) if split else Q(5,6)
                # The two entering leads have opposite original orientation.
                assert [x+mean*y for x,y in zip(t[e],t[k])]==[
                    ((mean-1 if split else mean)*a*u+mean*b*v)
                    for u,v in zip(lifts[left],lifts[right])]
            rank=matrix(t).rank()
            assert rank==(2 if i=='385' else 3)
            if i=='385':
                x,y,z,w=p
                prod=[(x*z*a-x*w*b-y*z*c+y*w*d)/4 for a,b,c,d in
                      zip(*(lifts[h] for h in ('1010','1001','0110','0101')))]
                t=t+[prod]
            slots,det=next((p,A.det()) for p in combinations(range(len(t)),3)
                           if (A:=matrix([t[k] for k in p])).det())
            cases[str(j)]=dict(first_rank=rank,rows=slots,determinant=str(det))
        a,b=rows
        entries=[(j,k) for j in range(2) for k in range(19)]
        ids,det=next((p,A.det()) for p in combinations(entries,3)
                     if (A:=matrix([rows[j][k] for j,k in p])).det())
        cases['both']=dict(rows=ids,determinant=str(det))
        out[i]=cases
    return out


if __name__=='__main__':
    print(json.dumps(certify(),indent=2))
