"""Independent degree counts and tests of the strict seven-input primitive."""

from itertools import combinations, chain
import json
from pathlib import Path
import sys
from math import prod
from subprocess import run
from tempfile import TemporaryDirectory

from flint import fmpz

HERE = Path(__file__).resolve()
SUGRA = HERE.parents[2] / "explore/sugra-11d-qme"
BASE = SUGRA / "curvature-coupling/third-order/constant-forms"
CURRENT = SUGRA / "collaboration/current_complex"
P = 6277101735386680763835789423207666416102355444464034515531


def dimensions():
    assert fmpz(P).is_prime() and 32 * 10 * (16 * 5 * 2000)**7 < P
    g = 17
    r = pow(3, (P-1)//g, P)
    assert r != 1 and pow(r, g, P) == 1
    z = [pow(r, j, P) for j in range(g)]
    inv = [0] + [pow(i, -1, P) for i in range(1, 8)]
    totals = [[0]*6 for x in range(8)]
    orbits = 0
    for a in combinations(range(g), 5):
        if sum(a) % g:
            continue
        orbits += 1
        factor = prod(1-z[(i-j) % g] for i in a for j in a if i != j) % P
        ext = [1]
        for i in a:
            ext.append(0)
            for k in range(len(ext)-1, 0, -1):
                ext[k] = (ext[k]+ext[k-1]*z[-i]) % P
        adams = [None]
        for m in range(1, 8):
            h = [1]+[0]*11
            for i in a:
                for j in range(1, len(h)):
                    h[j] = (h[j]+h[j-1]*z[i*m % g]) % P
            dual = sum(z[-i*m % g] for i in a)
            jets = {0: {}, 1: {}}
            for cost in range(1, 16//m+1):
                j = cost//2 + 1
                parity = cost % 2
                value = h[j+1]*h[1]-h[j+2] if parity else h[j]*dual-h[j-1]
                jets[parity][cost*m] = value % P
            adams.append(jets)
        # Newton recurrence for the two entire graded modules, with no
        # enumeration of partitions and no packing of Laurent coefficients.
        powers = []
        for parity in (0,1):
            bank = [{0:1}]
            for k in range(1,8):
                a_k = {}
                for i in range(1,k+1):
                    sign = -1 if not parity and i%2 == 0 else 1
                    for s,v in adams[i][parity].items():
                        for t,u in bank[k-i].items():
                            if s+t <= 16:
                                a_k[s+t] = a_k.get(s+t,0)+sign*v*u
                bank.append({s:v*inv[k] % P for s,v in a_k.items()})
            powers.append(bank)
        for x in range(8):
            b = x % 2
            for s in range(6):
                v = sum(c*powers[1][7-x].get(5+2*s+b-t,0)
                        for t,c in powers[0][x].items())
                totals[x][s] += v*ext[s]*factor*(ext[3] if b else 1)
    expected = json.loads((BASE/'dimensions.json').read_text())['rows']
    for x,row in enumerate(totals):
        row[:] = [n * pow(g**4, -1, P) % P for n in row]
        assert row == expected[x]['dimensions']
        assert sum((-1)**(5-i)*d for i,d in enumerate(row)) == expected[x]['quotient']
    return dict(prime=P, root=r, orbits=orbits, dimensions=totals)


def cycles():
    sys.path[:0] = [str(CURRENT/"mixed_integration"),str(CURRENT)]
    import six_conserving_nodes
    import six_vector_nodes
    data,_,terms = six_conserving_nodes.fixture()
    values = [(w,data[0],u) for w,u in terms]
    for row in (CURRENT/"mixed_six_weights.tsv").read_text().splitlines():
        w,t,mask = map(int,row.split())
        (p,u),_ = six_vector_nodes.fields(mask,t)
        values.append((w,p,u))
    assert len(values) == 137
    return values


def line(seq):
    return " ".join(map(str,seq))


def det(rows):
    if not rows:
        return 1
    return sum((-1)**i*c*det([w[:i]+w[i+1:] for w in rows[1:]])
               for i,c in enumerate(rows[0]) if c)


def dual(rows):
    return [(-1)**i*det([v[:i]+v[i+1:] for v in rows]) for i in range(5)]


def variations(x,seed):
    from random import Random
    rng=Random(seed)
    def draw():
        return [rng.randint(-2,2) for _ in range(5)]
    p=[draw() for _ in range(6)]
    p.append([-sum(t) for t in zip(*p)])
    u=[]
    for i in range(7):
        a=draw()
        if i<x:
            b=draw()
            a=[sum((v*s-w*t)*q for s,t,q in zip(b,a,p[i])) for v,w in zip(a,b)]
            assert sum(h*q for h,q in zip(a,p[i]))==0
        u.append(a)
    # Evaluate the constant action on all basis two-forms by random
    # integral linear combinations, including nondecomposable forms.
    f={(i,j):rng.randint(-2,2) for i,j in combinations(range(5),2)}
    assert sum(f[i,j]**2 for i,j in f)>0
    unit=[[int(i==j) for i in range(5)] for j in range(5)]
    for k in range(7):
        v=[(s,t) for s,t in zip(p,u)]
        v.pop(k)
        b=[0]*5
        for (i,j),c in f.items():
            if k<x:
                b[j]+=c*u[k][i]
                b[i]-=c*u[k][j]
            else:
                for l,r in enumerate(dual([unit[i],unit[j],p[k],u[k]])):
                    b[l]+=c*r
        if k<x:
            v.append((p[k],b))
            yield (-1)**k,x-1,v
        else:
            v.insert(0,(p[k],b))
            yield -1,x+1,v


def evaluate():
    data=json.loads((BASE/'ward.json').read_text())
    samples=cycles()
    prime=1000003
    inputs=[]
    for row in data['positive_current_primitive']:
        x=row['vectors']
        ids=data['rank_certificates'][x]['basis']
        assert len(ids)==len(row['numerators'])==row['rank']
        d=row['denominator']
        assert x!=6 or d==60
        inputs.append(str(len(ids)))
        for i,v in zip(ids,row['numerators']):
            inputs.append(line([i,v if x==6 else v*pow(d,-1,prime)%prime]))
    inputs.append(str(2*len(samples)))
    for weight,p,u in samples:
        for a in (0,1):
            for i in range(9):
                q=list(p[i])
                if i==2:
                    q[0]=a
                inputs.append(line(q+list(u[i])))
    tests=[]
    for x in (7,5,3,1):
        for j in range(5):
            factors=[]
            for s,y,v in variations(x,173501+10*x+j):
                inputs.append(line([y,*chain.from_iterable(p+u for p,u in v)]))
                factors.append(s*(pow(60,-1,prime) if y==6 else 1))
            tests.append(factors)
    with TemporaryDirectory() as temp:
        exe=Path(temp)/'read'
        run(['g++','-O3','-std=c++17','-ftrapv',HERE.with_suffix('.cpp'),'-o',exe],check=True)
        raw=run([exe],text=True,input='\n'.join(inputs)+'\n',capture_output=True,check=True)
    lines=iter(raw.stdout.splitlines())
    known=json.loads((BASE.parent/'result.json').read_text())['cycles']
    pairs=[]
    for i,group in enumerate((samples[:60],samples[60:])):
        totals=[0,0]
        for weight,p,u in group:
            left,right=[list(map(int,next(lines).split())) for _ in range(2)]
            for j in range(2):
                totals[j]+=weight*(right[j]-left[j])
        # Minus sign in K and the normalization of the two cycles.
        value=1008*sum(totals)
        assert value==known[i]['third_order_value']
        pairs.append(dict(nodes=len(group),terms_over_60=totals,normalized=value))
    residues=[]
    for factors in tests:
        values=[c*int(next(lines))%prime for c in factors]
        assert all(values) and sum(values)%prime==0
        residues.append(values)
    assert next(lines,None) is None
    return dict(cycles=pairs,ward_prime=prime,ward_terms=residues)


if __name__=="__main__":
    print(json.dumps(dict(characters=dimensions(),evaluation=evaluate()),indent=2))
