"""Close every remaining graphwise density rank via nested cuts and source orders."""
from verify import (G, HERE, POINTS, PRIME, SLOTS, ArgumentParser, Counter, F, Path, combinations,
                    fmpq_mat, generate, json, mod, nmod_mat, original, setup, sha256, times)
from tempfile import TemporaryDirectory
import subprocess
from math import comb

def regions(edges):
    for mask in range(1,1<<14):
        slots = [i for i in range(4) if (mask>>(10+i))&1]
        if len(slots) not in (1,2) or mask.bit_count()<4:
            continue
        inside = {v for v in range(14) if (mask>>v)&1}
        cut = [j for j,(a,b) in enumerate(edges) if (a in inside)!=(b in inside)]
        if len(cut)+len(slots)!=4:
            continue
        for part in (inside,set(range(14))-inside):
            found = {min(part)}
            while True:
                n = len(found)
                for a,b in edges:
                    if a in part and b in part and (a in found or b in found):
                        found.update((a,b))
                if len(found)==n:
                    break
            if part!=found:
                break
        else:
            h = sum(a in inside and b in inside for a,b in edges)-len(inside)+1
            if 0<h<6:
                assert len(inside)==2*h+2
                yield h,slots,cut,inside

def generic(i):
    edges,cycles,flows = setup(i)
    t = times(i,0)
    C = nmod_mat(cycles,PRIME)
    T = nmod_mat([[v*int(j==k) for k in range(19)] for j,v in enumerate(t)],PRIME)
    M = C*T*C.transpose()
    F0 = nmod_mat(flows,PRIME)
    response = F0-F0*T*C.transpose()*M.inv()*C
    return edges,C,response,sorted(regions(edges),key=lambda r:r[0])

def order(data,marks):
    edges,C,response,regions = data
    source = [(0,0)]*4
    rest = [i for i in range(4) if i not in marks]
    if len(marks)==1:
        for j,x in zip(rest,[(1,0),(0,1),(-1,-1)]):
            source[j] = x
    else:
        for j,x in zip(marks+rest,[(1,0),(2,0),(0,1),(-3,-1)]):
            source[j] = x
    X = nmod_mat([[source[k][d] for k in range(3)] for d in range(2)],PRIME)*response
    H = nmod_mat([[int(C[j,e]*X[a,e]) for e in range(19)] for a in (0,1) for j in range(6)],PRIME)
    assert H.rank()==12
    levels = []
    for h,slots,cut,inside in regions:
        if not set(marks)<=set(slots):
            continue
        a,b = cut[:2]
        if X[0,a]*X[1,b]==X[0,b]*X[1,a]:
            continue
        if levels:
            assert levels[-1][0]<h and levels[-1][1]<inside
        levels.append((h,inside))
    levels.append((6,set(range(14))))
    first = levels[0][1]
    marked = {10+j for j in marks}
    vertical = all(a in first and b in first for a,b in edges if a in marked or b in marked)
    if len(marks)==2:
        vertical &= any({a,b}==marked for a,b in edges)
    prev = 0
    allowed = 0
    for h,_ in levels:
        size = h-prev
        space = size+int(not prev and not vertical)
        allowed += min(size//2,(space-1)//2)
        prev = h
    return 3-allowed,[h for h,_ in levels],bool(vertical)

def pivot_rows(matrix):
    rref,rank = matrix.rref()
    pivots = [next(j for j in range(rref.ncols()) if rref[i,j]) for i in range(rank)]
    return rref,pivots

def bracket(i,j):
    a,b = original.P[i]
    c,d = original.P[j]
    return a*d-b*c

def space(slots,orders,perms):
    e,f,s0,s1,s2,s3 = orders
    n = 6-e-f
    mons = [(a,b,n-a-b) for a in range(n+1) for b in range(n-a+1)
            if e+a+b>=s0 and e+n-b>=s1 and f+n-a>=s2]
    constraints = [[comb(b,r)*comb(c,s)*(-1)**(b-r) if b>=r and c>=s else 0
                    for a,b,c in mons]
                   for r in range(s3-f) for s in range(s3-f-r)]
    eq,piv = pivot_rows(fmpq_mat(constraints)) if constraints else (None,[])
    values = []
    for p in perms:
        i,j,k,l = [p[m] for m in slots]
        x,y,z = bracket(i,j),bracket(i,k),bracket(j,k)
        assert y+z==bracket(k,l)
        row = [x**(a+e)*y**b*z**c*(y+z)**f for a,b,c in mons]
        values.append([row[j]-sum(eq[u,j]*row[t] for u,t in enumerate(piv))
                       for j in range(len(mons)) if j not in piv])
    return fmpq_mat(values).transpose()

def sparse(values,weights):
    # For each independent support, test all rank coefficients together.
    n = values.ncols()
    rank = values.rank()
    rhs = values*weights
    for size in range(rhs.rank(),rank+1):
        for ids in combinations(range(n),size):
            augmented = fmpq_mat([[values[i,j] for j in ids]+[rhs[i,k] for k in range(4)]
                                  for i in range(values.nrows())])
            rref,piv = pivot_rows(augmented)
            if piv==list(range(size)):
                out = [[F(str(rref[j,size+k])) for k in range(4)] for j in range(size)]
                assert all(any(w) for w in out)
                return dict(zip(ids,out))
    raise ArithmeticError('No spanning subset')


def check_values(details):
    with TemporaryDirectory() as temp:
        inp,exe = Path(temp)/'input',Path(temp)/'values'
        generate(inp,details)
        subprocess.run(['g++','-O3','-std=c++17',str(HERE/'values.cpp'),'-o',str(exe)],check=True)
        with inp.open() as stream:
            values = subprocess.check_output([str(exe)],stdin=stream)
    count = 0
    for line in values.splitlines():
        i,j,*vals = map(int,line.split())
        d = details[i]
        samples = [vals[SLOTS.index(p)] for p in d['placements']]
        for k,z in enumerate(samples):
            x = sum(mod(F(r[k]))*samples[m] for m,r in zip(d['pivots'],d['echelon']))
            assert x%PRIME==z
            count += k not in d['pivots']
    assert count==44*POINTS
    return count

def analyze(stream,emit=None):
    receipt = json.loads((HERE/'counts.json').read_text())
    assert sha256(stream.read_bytes()).hexdigest()==receipt['output_sha256']
    rows = {}
    for line in stream.read_text().splitlines():
        i,p,terms = json.loads(line)
        row = [F(0)]*4
        for k,c in terms:
            row[k//2] = F(c)
        rows.setdefault(i,{})[tuple(p)] = row
    details = {}
    for key,gap in receipt['uncolored_upper_minus_lower'].items():
        i = int(key)
        data = generic(i)
        left = [j-10 for chain in G[i]['chains'] if len(chain)==4 for j in chain[1:-1]][:2]
        assert len(left)==2
        right = [j for j in range(4) if j not in left]
        slots = left+right
        tests = [order(data,m) for m in [left,right]+[[j] for j in slots]]
        orders = [test[0] for test in tests]
        perms = list(rows[i])
        values = space(slots,orders,perms)
        rref,pivots = pivot_rows(values)
        assert len(pivots)==len(perms)-gap,(i,tests,len(pivots),len(perms)-gap)
        weights = fmpq_mat([[str(x) for x in w] for w in rows[i].values()])
        keep = sparse(values,weights)
        rows[i] = {perms[j]:row for j,row in keep.items()}
        details[i] = dict(slots=slots,orders=orders,cycle_dimensions=[x[1] for x in tests],
                          vertical=[x[2] for x in tests],placements=perms,pivots=pivots,
                          echelon=[[str(rref[j,k]) for k in range(len(perms))] for j in range(len(pivots))],
                          retained=list(keep))
    digest = sha256()
    counts = Counter()
    for i,record in rows.items():
        counts['graphs'] += 1
        for p,w in record.items():
            terms = [[2*k,str(c)] for k,c in enumerate(w) if c]
            counts['densities'] += 1
            counts['coefficients'] += len(terms)
            line = json.dumps([i,p,terms],separators=(',',':'))+'\n'
            digest.update(line.encode())
            if emit:
                emit.write(line)
    return dict(counts=dict(counts),sampled_relation_checks=check_values(details),
                input_sha256=receipt['output_sha256'],
                output_sha256=digest.hexdigest(),graphs=details)

if __name__=='__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('stream',type=Path)
    parser.add_argument('--emit',type=Path)
    parser.add_argument('--write',action='store_true')
    args = parser.parse_args()
    if args.emit:
        with args.emit.open('w') as out:
            result = analyze(args.stream,out)
    else:
        result = analyze(args.stream)
    text = json.dumps(result,sort_keys=True,indent=2)+'\n'
    path = HERE/'flags.json'
    if args.write:
        path.write_text(text)
    else:
        assert path.read_text()==text
    print(result['counts'])
