"""Independent simultaneous support bound using a scalar condition modulo a prime."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from math import lcm, gcd, isqrt
from pathlib import Path
import json
import sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'paired'))
import contacts as c

P=2147483647


def vectors(i):
    table=defaultdict(Counter)
    for term in c.COLORS[i]['bare']:
        tours=term['trace']
        if len(tours)==1:
            a,b,k,d=tours[0]
            assert a==0
            if b>d:
                continue
        else:
            (a,k),other=tours
            assert a==0
        table[k].update(dict(term['rank_coefficients']))
    out={}
    for j,a,b in ((1,2,3),(2,3,1),(3,1,2)):
        row={d:4*(table[a][d]-table[b][d]) for d in range(7)}
        assert row[1]==-row[0]
        if any(row.values()):
            out[j]=c.compact(row)
    return out


def data():
    pending=list(map(json.loads,(c.HERE/'pending.jsonl').read_bytes().splitlines()))
    pending+=json.loads((c.HERE/'contacts.json').read_bytes())['mixed_modes']
    original=c.vectors
    c.vectors=vectors
    try:
        _,allrows,_=c.collapse({})
    finally:
        c.vectors=original
    selected=Counter()
    out=[]
    for i,p,w in sorted(pending,key=lambda r:(r[0],c.key(r[1]))):
        row=Counter(allrows[i,c.key(p)])
        assert {j:q for j,q in row.items() if j%2==0}=={j:Q(q) for j,q in w}
        vals=[row[j] for j in (0,3,5,2,4,6)]
        den=lcm(*(x.denominator for x in vals))
        t=[int(x*den) for x in vals]
        g=gcd(*t)
        if next(x for x in t if x)<0:
            g=-g
        selected[tuple(v//g for v in t)]+=1
        x,y,z,u,v,t=vals
        targets=[[d,str(a)] for d,a in ((2,u-Q(13,6)*x-y-20*z),(4,v),(6,t)) if a]
        if targets:
            out.append([i,p,targets])
    assert out==list(map(json.loads,(HERE/'smaller.jsonl').read_bytes().splitlines()))
    assert selected.total()==9722 and len(out)==8977
    return selected


def residue(v):
    return pow(v,-1,P)


def normalize(rows):
    height=max(abs(i) for r in rows for i in r[:3])
    assert 2*height**2<P
    delta=next(d for d in range(1000) if all(z or not (x or y) or (x+d*y)%P
                                             for x,y,z,*_ in rows))
    inf=defaultdict(Counter)
    finite=defaultdict(Counter)
    for (x,y,z,u,v,t),n in rows.items():
        h=u+257*v+65537*t
        if z:
            scale=residue(z)
            finite[(x+delta*y)*scale%P,y*scale%P][h*scale%P]+=n
        elif x or y:
            scale=residue(x+delta*y)
            inf[y*scale%P][h*scale%P]+=n
    return height,delta,inf,finite


def budget(points):
    return sum(max(counts.values()) for counts in points.values())


def fit(points,minimum):
    support=budget(points)
    lines={}
    peak=max(max(c.values()) for c in points.values())
    groups=sorted(points.items(),key=lambda kv:max(kv[1].values()),reverse=True)
    for i,(x,q) in enumerate(groups):
        if support<minimum:
            break
        support-=max(q.values())
        rest=[(residue(x1-x),d) for x1,d in groups[i+1:]]
        for h,n in q.items():
            if support+n<minimum:
                continue
            hits=Counter()
            for scale,other in rest:
                for target,m in other.items():
                    hits[(target-h)*scale%P]+=m
            for b,m in hits.items():
                if n+m>=minimum:
                    key=(h-b*x)%P,b
                    lines[key]=max(lines.get(key,0),n+m)
    return peak,lines


def run():
    assert all(P%k for k in range(2,isqrt(P)+1))
    rows=data()
    height,d,inf,fin=normalize(rows)
    assert d==5
    threshold=744-budget(fin)
    peak,lines=fit(inf,threshold)
    assert peak<threshold and max(lines.values())==720
    options={}
    for (a,b),n in lines.items():
        terms=Counter()
        for (x,y),values in fin.items():
            k=(a*x+b*y)%P
            for h,m in values.items():
                terms[(h-k)%P]+=m
        for t,m in terms.items():
            if m+n>=744:
                options[a,b,t]=n,m
    answers=[]
    for r,s in ((20,0),(-4,0),(0,1),(-52,-2)):
        a=13*residue(6)%P
        b=(1-d*a)%P
        t=(r+257*s)%P
        n,m=options.pop((a,b,t))
        assert n==720 and m==(25 if r==20 else 24)
        counts=Counter()
        for (x,y,z,u,v,w),j in rows.items():
            if not (x or y or z):
                assert u or v or w
                continue
            same=(u+257*v+65537*w-a*(x+d*y)-b*y-t*z)%P==0
            exact=6*u==13*x+6*y+6*r*z and v==s*z and w==0
            assert same==exact
            if exact:
                counts[bool(z)]+=j
        assert (counts[False],counts[True])==(n,m)
        answers.append(dict(modular=[a,b,t],last_column=[r,s,0],
                            infinite=n,finite=m,deleted=m+n))
    assert not options
    return dict(prime=P,rows=rows.total(),input_height=height,
                fixed=sum(n for t,n in rows.items() if not any(t[:3])),
                finite_directions=len(fin),finite_upper=budget(fin),
                infinite_directions=len(inf),infinite_peak=peak,
                threshold=threshold,slopes=len(lines),solutions=answers)


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
