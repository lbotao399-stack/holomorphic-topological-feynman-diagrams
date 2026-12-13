"""Exact all-depth propagation checks and equality with the six-loop tables."""
from hashlib import sha256
import json
import sys

from exterior import BASES,HERE,common,distinct,make,require,subtract,times_N
from gutil import convergent


def sizes(row):
    return sum(map(len,row.values()))


def sector_data(i):
    U,N,sector = make(i)
    a,b,c = [sector(k) for k in (0,2,4)]
    common_chain = i in common.BASES
    require(all(x+y+w==(2 if common_chain else 3) and y>=int(not common_chain)
                for x,y,w,g,l in a),('Offset support',i))
    correction = subtract(b,times_N(a,N))
    require(times_N(correction,N)=={k:3*v for k,v in c.items()},('Four-form identity',i))
    require(all(not v%U for v in c.values()),('Extra cancellation',i))
    require(all(k[:3]==(1,2 if i in common.BASES else 3,0) for k in correction),('Correction shape',i))
    correction = {k:v//3 for k,v in correction.items()}
    require(times_N(correction,N)==c,('Exact normalization',i))
    return U,N,a,correction,c


def control(i,source=sector_data):
    U,N,a,b,c = source(i)
    same = i in common.BASES
    edges = (common if same else distinct).geometry(i)[0]
    require(all(set(v.monoms())<=set(U.monoms()) for v in N.values()),('Transfer support',i))
    filename = 'single.json' if same else 'single_mixed.json'
    record = json.loads((HERE.parent/filename).read_text())[str(i)]
    extra = (1,2,0,0,0,0,0,0,0) if same else (1,1,1,0,0,0,0,0,0)
    def powers(row):
        for label,poly in sorted(row.items()):
            for p,x in poly.terms():
                yield label,tuple(int(y)+1+e for y,e in zip(p,extra)),int(x)
    counts = []
    for row,d in ((a,11),(b,13)):
        alpha = {m for _,m,_ in powers(row)}
        require(all(convergent(edges,tuple(2*x for x in m),d) for m in alpha),('Scalar convergence',i,d))
        counts.append(len(alpha))
    # (2h+1)!! (N a + 2h b) at h=1.
    old = subtract(times_N(a,N),{k:-2*v for k,v in b.items()})
    digest = sha256()
    for label,m,x in powers(old):
        if same:
            require(label[3:]==(0,0),'Common tail slots')
            label = label[:3]
        digest.update((str((label,m,3*x))+'\n').encode())
    require(record['terms_sha256']==digest.hexdigest(),('Six-loop identity',i))
    return dict(terms=[sizes(row) for row in (a,b,c)],powers=counts,transfer=sizes(N),six_loop=sizes(old))


if __name__=='__main__':
    result = {}
    for i in map(int,sys.argv[1:] or BASES):
        result[str(i)] = control(i)
        print(i,result[str(i)],file=sys.stderr,flush=True)
    print(json.dumps(result,indent=2))
