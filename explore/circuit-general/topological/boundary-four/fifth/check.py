"""Evaluate and replay all fifth-order Poisson boundary weights."""
import json
import sys
from collections import Counter
from fractions import Fraction as F
from math import factorial,gcd,lcm,prod
from pathlib import Path
from tempfile import TemporaryDirectory
from subprocess import run

from graph import bridge, candidates, connected, encode, orbit, representatives, serialize
from certify import atan_bounds, certify, error
from product import associativity, nonzero, product_data, split, terms


def bound(s):
    e=25*error()[5]
    a,b=atan_bounds(F(1,5))
    c,d=atan_bounds(F(1,239))
    lo,hi=16*a-4*d,16*b-4*c
    out={}
    for line in s.splitlines():
        n,graph,L,q=line.split()
        assert n=='5' and graph not in out
        m=sum(c>='2' for c in graph)
        center=F(int(q),2**84)
        radius=int(L)*e
        choices=[-180*(center+r)/p**4 for r in (-radius,radius) for p in (lo,hi)]
        j=round(choices[0])
        assert max(abs(t-j) for t in choices)<F(1,100)
        out[graph]=F(j,11520*2**m)
    return out


def evaluate():
    with TemporaryDirectory() as d:
        exe=Path(d)/'fifth'
        run(['g++','-O3','-std=c++17','-ftrapv','integrate.cpp','-o',exe],check=True)
        path=Path(d)/'queries'
        with path.open('w') as f:
            for g in candidates(5):
                serialize(g,f)
        with path.open() as f:
            return run([exe],stdin=f,stdout=-1,text=True,check=True).stdout


def summarize(receipt):
    direct=bound(receipt)
    low,_,ops=product_data(certify(Path('../volumes.txt').read_text()),4)
    known={}
    for key,entry in low.items():
        g=tuple((int(u),int(v)) for u,v in zip(key[::2],key[1::2]))
        for h,s in orbit(g):known[h]=s*F(entry['raw'])
    star=Counter()
    table={}
    classes=Counter()
    labelled=0
    nonzero_count=0
    denom=1
    for g,size,stabilizer in representatives(5):
        key=encode(g)
        if not stabilizer:
            I=F(0)
            how='odd stabilizer'
        elif not set(u for pair in g for u in pair)>={0,1}:
            I=F(0)
            how='scale'
        elif not connected(g):
            I=prod(known[c] for c in split(g))
            how='product'
        else:
            I=direct.pop(key)
            how='bridge' if bridge(g) else 'integral'
            if how=='bridge':assert I==0
        classes[how]+=1
        labelled+=size
        nonzero_count+=size*bool(I)
        denom=lcm(denom,I.denominator)
        table[key]={'orbit':size,'raw':str(I),'method':how}
        if not I:continue
        signed={}
        for h,s in orbit(g):
            assert signed.setdefault(h,s)==s
        assert len(signed)==size
        while signed:
            h=min(signed)
            t=signed[h]
            images={u for k,(u,v) in enumerate(orbit(h)) if k%2==0}
            for u in images:del signed[u]
            factor=F(32*len(images),factorial(5))
            table[key].setdefault('coefficients',{})[encode(h)]=str(I*t*factor)
            for mon,c in terms(h,I*t,factor):star[mon]+=c
    assert not direct and labelled==15**5
    aerial={}
    for m in range(4,9):
        values=[F(v['raw']) for key,v in table.items() if v['method']=='integral'
                and sum(c>='2' for c in key)==m]
        D=lcm(*(v.denominator for v in values))
        assert D==46080 and gcd(*(int(D*v) for v in values))==1
        aerial[m-4]={'direct':len(values),'nonzero':sum(map(bool,values)),
                     'generator':str(F(1,D))}
    for key,v in [('0102051315',-18),('0102051613',19),('0101052635',1),
                  ('0102053624',1),('0104232645',-1),('0314232645',-1)]:
        assert F(table[key]['raw'])==F(v,46080)
    star=nonzero(star)
    assert all(star.get((b,a,p),0)==-v for (a,b,p),v in star.items())
    ops.append(star)
    equal=associativity(ops)[-1]
    control=associativity(ops,omit=True)[-1]
    assert equal and control
    summary={'ordered':labelled*32,'nonzero_ordered':nonzero_count*32,
             'orbits':len(table),'counts':dict(classes),
             'integral_nonzero':sum(v['raw']!='0' and v['method']=='integral' for v in table.values()),
             'aerial_loops':aerial,'plane_monomials':len(star),'raw_denominator':denom,
             'associator_equal_terms':equal,'omission_defects':control}
    print(summary)
    return json.dumps({'order_5':summary,'weights':table},indent=2)+'\n'


if __name__=='__main__':
    archive=Path('volumes.txt')
    table=Path('weights.json')
    s=archive.read_text() if '--arithmetic' in sys.argv else evaluate()
    result=summarize(s)
    if '--write' in sys.argv:
        archive.write_text(s)
        table.write_text(result)
    else:
        assert s==archive.read_text() and result==table.read_text()
