"""Direct replay of the alternative four-loop values and all nonvanishing supports."""
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
from math import prod
from pathlib import Path
import json
import runpy
import sys
from flint import fmpz_mat

HERE=Path(__file__).resolve().parent
direct=runpy.run_path(str(HERE/'2026-12-13-four-periods.py'))
from enumerate_four import census,require
from masks import masks
from periods import _tables


def supplement():
    raw=(direct['AREA']/'lifts/supplement.jsonl').read_bytes()
    data=[json.loads(line) for line in raw.splitlines()]
    rows={(d,i):(sk,waves,val) for d,i,sk,_,_,_,_,waves,val in data}
    require(len(rows)==len(data)==170,'Supplement coverage')
    return rows,sha256(raw).hexdigest()


def sparse_basis(G,C,flow,chains):
    """Choose integral cycle coordinates for a sparse exterior product."""
    cycles=fmpz_mat(C)
    particular=fmpz_mat(flow)
    choices=[]
    for cuts in combinations(range(len(chains)),4):
        anchors=[chains[i][-1] for i in cuts]
        basis=fmpz_mat([[r[e] for e in anchors] for r in C])
        orientation=basis.det()
        if not orientation:
            continue
        require(abs(orientation)==1,'Unimodular basis')
        V=basis.inv().numer_denom()[0]*cycles
        H=particular-V.transpose()*fmpz_mat([flow[e] for e in anchors])
        W=V.tolist()
        if orientation<0: W[0]=[-x for x in W[0]]
        H=H.tolist()
        cost=sum(bool(v) for row in H+W for v in row)
        choices.append((cost,cuts,W,H))
    best=None
    for _,cuts,W,H in sorted(choices)[:12]:
        ctx,matrix,sign,den=direct['independent_minor'](G,W,H,chains)
        for columns,rows in enumerate((matrix,list(zip(*matrix)))):
            costs=[sum(map(len,row)) for row in rows]
            key=prod(costs),sum(costs),cuts,columns
            if best is None or key<best[0]:
                best=(key,ctx,rows,sign,den)
    _,ctx,rows,sign,den=best
    top=sign*direct['subset'](ctx,rows)
    p=top//den
    require(p*den==top and p.total_degree()==15,'Integral determinant')
    return p


def cofactor(G,C,rhs,chains,p,base):
    # A second cycle basis, all time columns, no edges omitted.
    D=rhs.ncols()
    t=[base**i+2*base-1 for i in range(G.ne)]
    W=[[x*y for x,y in zip(r,t)] for r in C]
    U=(fmpz_mat(W)*fmpz_mat(C).transpose()).det()
    inv,den=fmpz_mat(list(zip(*G.incidence()))+W).inv().numer_denom()
    y=(inv*rhs).tolist()
    rows=[[yi*x for yi,x in zip(col,r)] for col in zip(*y) for r in C]
    value=fmpz_mat([[1]*G.ne]+rows).det()*U**4
    z=t[:]
    for chain in chains:
        for i,e in enumerate(chain):
            z[e]=sum(t[j] for j in chain[i:])
    require(value==sum(t)*den**(4*D)*p(*z)!=0,'Augmented cofactor')
    return str(p(*z))


def integrate(D,g,waves):
    G,C,flow,rhs=direct['systems'](g,waves)
    chains=direct['chains_for'](g)
    p=sparse_basis(G,C,flow,chains)
    checks=[cofactor(G,C,rhs,chains,p,base) for base in (2,3)]
    weights=direct['push'](p,chains)
    edges=tuple((a[0],a[-1]) for a in g['chains'])
    total=Counter()
    for powers,weight in weights.items():
        for label,c in direct['lookup'](edges,powers,D+4).items():
            total[label]+=c*weight
    require(set(total)<={'1','z3','z5'},'Period span')
    if g['core'] in ('prism','K33'): _tables.clear()
    return [len(p),len(weights),checks,[str(total[e]) for e in ('1','z3','z5')]]


def record(hasher,row):
    hasher.update((json.dumps(row,separators=(',',':'))+'\n').encode())


def replay():
    frames,hframes=direct['archive']('frames.jsonl.gz')
    archive,hvalues=direct['archive']('values.jsonl.gz')
    chosen={(d,i):(sk,waves) for d,i,sk,_,_,_,_,waves in frames}
    values={(d,i):v for d,i,*v in archive}
    require(len(chosen)==len(values)==len(frames)==len(archive)==12403 and
            set(chosen)==set(values),'Complete initial archives')
    extra,hextra=supplement()
    require(set(extra)=={k for k,v in values.items() if v==['0']*3},'Exactly the zeros')
    report=dict(frames=hframes,initial_integrals=hvalues,supplement=hextra)
    checks=sha256()
    supports=sha256()
    seen=set()
    for D in (4,5):
        V=fmpz_mat([[j**i for i in range(D)] for j in range(2,D+2)])
        require(V.det()==prod(b-a for a,b in combinations(range(2,D+2),2)),'Vandermonde')
        stats=Counter()
        margin=Q(1)
        for g in census(D):
            i=g['index']
            key=D,i
            seen.add(key)
            sk,waves=chosen[key]
            require(g['sk']==sk,'Skeleton identity')
            if key in extra:
                sk,waves,vals=extra[key]
                require(sk==g['sk'],'Supplement skeleton')
                sample=integrate(D,g,waves)
                require(sample[-1]==vals,'Direct target integral')
                values[key]=vals
                record(checks,[D,i,*sample])
                stats['direct']+=1
                stats['polynomial_terms']+=sample[0]
                stats['scalar_weights']+=sample[1]
                if stats['direct']%20==0: print('Direct checks',D,stats['direct'],flush=True)
            sign,lower=direct['bounds'](values[key])
            require(sign!=0,'Nonzero bare value')
            stats['positive' if sign>0 else 'negative']+=1
            margin=min(margin,lower)
            s=4*D-2-len(g['bivalent'])
            require(len(waves)==len(g['bivalent']) and all(len(y)==D for y in waves)
                    and not any(map(sum,zip(*waves))),'Support and balance')
            A=sum(max(map(abs,y)) for y in waves)+8*s
            require(A<=64,'Current bound')
            transformed=(fmpz_mat(waves)*V.transpose()).tolist()
            require(all(x for y in transformed for x in y),'Nonzero coordinates')
            stats['max_abs_coordinate']=max(stats['max_abs_coordinate'],
                    max(abs(int(x)) for y in transformed for x in y))
            record(supports,[D,i,[[int(x) for x in y] for y in transformed]])
            for support,order in masks(g):
                n=len(support)-len(waves)
                require(0<=n<=s and tuple(support[n:])==g['bivalent'] and
                        all(x<s for x in support[:n]),'Supported set')
                stats['supports']+=1
                record(supports,[support,order])
            for r in g['roots']:
                require(set(r['support'])==set(g['bivalent'])|{r['vertex']},'Root')
                stats['degree_'+str(r['degree'])]+=1
                stats['roots']+=1
        e=next(e for e in range(1,256) if margin>Q(1,2**e))
        require(e<=100 and margin>Q(62*128**20,2**256),'Perturbation margin')
        stats['strict_lower_power']=e
        print(D,dict(stats),flush=True)
        report[str(D)]=dict(sorted(stats.items()))
    require(seen==set(values),'Every index')
    report.update(direct_sha256=checks.hexdigest(),supports_sha256=supports.hexdigest())
    return report


if __name__=='__main__':
    data=json.dumps(replay(),indent=2)+'\n'
    path=Path(__file__).with_suffix('.json')
    if sys.argv[1:]==['--write']:
        path.write_text(data)
    else:
        require(data==path.read_text(),'Direct support replay')
